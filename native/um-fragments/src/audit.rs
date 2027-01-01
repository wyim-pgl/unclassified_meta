//! `classify_audit._audit_one_sample`: threshold-enforced per-read Centrifuge / Centrifuger audit.
//!
//! Writes one tab-separated line of 11 `u64` counts:
//! `total\tunfiltered_any\tno_hit\tclassified\tnamed_classified\tfallback_only\tbelow_threshold\thl_lt25\thl_25_29\thl_ge30\tunclassified\n`
//!
//! Separated-block duplicate detection runs in two tiers:
//! - Pass 1 uses a fixed Bloom bitset (`DEFAULT_LOG2_BITS = 29` -> 64 MiB = `536,870,912` bits). For bitsets
//!   with at least one 64-byte cache-line block (`log2_bits >= 9`), all 8 probes lie in a single 8-`u64`
//!   (512-bit) cache-line block (1 DRAM line per read, `<0.08%` collisions even at 35M reads). Smaller test
//!   bitsets (`6 <= log2_bits < 9`) probe 4 bits across the bitset so tiny 64-bit filters saturate on demand.
//! - Only when `suspects` is non-empty, Pass 2 re-scans read-block headers and checks `suspects` with an
//!   exact `IdSet`, reporting the first reopened read ID in file order (`centrifuge-blocks`).

use std::collections::HashSet;
use std::ffi::OsStr;
use std::io::{BufRead, Write};

use crate::lines::{self, for_each_line};
use crate::pytext::{float_trunc, is_blank, normalise_read_id, strip};
use crate::reads::{head, IdSet};
use crate::Fail;

/// Default Bloom filter size: `2^29` bits = `2^23` `u64` words = 64 MiB.
pub const DEFAULT_LOG2_BITS: u32 = 29;

const STOP_PASS2: &str = "_stop_pass2";

#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
pub struct AuditCounts {
    pub total: u64,
    pub unfiltered_any: u64,
    pub no_hit: u64,
    pub classified: u64,
    pub named_classified: u64,
    pub fallback_only: u64,
    pub below_threshold: u64,
    pub hl_lt25: u64,
    pub hl_25_29: u64,
    pub hl_ge30: u64,
    pub unclassified: u64,
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
fn fold_mul(a: u64, b: u64) -> u64 {
    let p = u128::from(a) * u128::from(b);
    (p as u64) ^ ((p >> 64) as u64)
}

#[inline]
fn hash_pair(id: &[u8]) -> (u64, u64) {
    let len = id.len() as u64;
    let mut h1 = 0x9e37_79b9_7f4a_7c15u64 ^ len.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let mut h2 = 0x94d0_49bb_1331_11ebu64 ^ len.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let mut rest = id;
    while rest.len() >= 8 {
        let w = u64::from_le_bytes(rest[..8].try_into().unwrap());
        h1 = fold_mul(h1 ^ w, 0xbf58_476d_1ce4_e5b9);
        h2 = fold_mul(h2 ^ w.rotate_left(32), 0x94d0_49bb_1331_11eb);
        rest = &rest[8..];
    }
    if !rest.is_empty() {
        let mut tail = [0u8; 8];
        tail[..rest.len()].copy_from_slice(rest);
        let w = u64::from_le_bytes(tail);
        h1 = fold_mul(h1 ^ w, 0x9e37_79b9_7f4a_7c15);
        h2 = fold_mul(h2 ^ w.rotate_left(29), 0xbf58_476d_1ce4_e5b9);
    }
    (splitmix64(h1), splitmix64(h2))
}

/// Pass 1 of the duplicate check: read IDs go into the Bloom bitset; an ID whose bits were all set already
/// (seen before, or a collision) becomes a suspect that `verify_suspects` checks exactly.
pub(crate) struct Bloom {
    bits: Vec<u64>,
    mask: usize,
    pub(crate) suspects: HashSet<(u64, u64)>,
}

impl Bloom {
    pub(crate) fn new(log2_bits: u32) -> Self {
        assert!((6..=32).contains(&log2_bits), "log2_bits must be in 6..=32");
        Bloom {
            bits: vec![0u64; 1usize << (log2_bits - 6)],
            mask: ((1u64 << log2_bits) - 1) as usize,
            suspects: HashSet::new(),
        }
    }

    pub(crate) fn add(&mut self, id: &[u8]) {
        let (h1, h2) = hash_pair(id);
        let hit = if self.bits.len() >= 8 {
            let base = ((h1 as usize) & ((self.bits.len() >> 3) - 1)) << 3;
            let m0 = 1u64 << (h2 & 63);
            let m1 = 1u64 << ((h2 >> 6) & 63);
            let m2 = 1u64 << ((h2 >> 12) & 63);
            let m3 = 1u64 << ((h2 >> 18) & 63);
            let m4 = 1u64 << ((h2 >> 24) & 63);
            let m5 = 1u64 << ((h2 >> 30) & 63);
            let m6 = 1u64 << ((h2 >> 36) & 63);
            let m7 = 1u64 << ((h2 >> 42) & 63);
            let blk = &mut self.bits[base..base + 8];
            let seen_all = ((blk[0] & m0) != 0)
                & ((blk[1] & m1) != 0)
                & ((blk[2] & m2) != 0)
                & ((blk[3] & m3) != 0)
                & ((blk[4] & m4) != 0)
                & ((blk[5] & m5) != 0)
                & ((blk[6] & m6) != 0)
                & ((blk[7] & m7) != 0);
            blk[0] |= m0;
            blk[1] |= m1;
            blk[2] |= m2;
            blk[3] |= m3;
            blk[4] |= m4;
            blk[5] |= m5;
            blk[6] |= m6;
            blk[7] |= m7;
            seen_all
        } else {
            let b0 = (h1 as usize) & self.mask;
            let b1 = ((h1 >> 32) as usize) & self.mask;
            let b2 = (h2 as usize) & self.mask;
            let b3 = ((h2 >> 32) as usize) & self.mask;
            let i0 = b0 >> 6;
            let i1 = b1 >> 6;
            let i2 = b2 >> 6;
            let i3 = b3 >> 6;
            let m0 = 1u64 << (b0 & 63);
            let m1 = 1u64 << (b1 & 63);
            let m2 = 1u64 << (b2 & 63);
            let m3 = 1u64 << (b3 & 63);
            let seen_all = ((self.bits[i0] & m0) != 0)
                & ((self.bits[i1] & m1) != 0)
                & ((self.bits[i2] & m2) != 0)
                & ((self.bits[i3] & m3) != 0);
            self.bits[i0] |= m0;
            self.bits[i1] |= m1;
            self.bits[i2] |= m2;
            self.bits[i3] |= m3;
            seen_all
        };
        if hit {
            self.suspects.insert((h1, h2));
        }
    }

    /// The suspects, with the bitset freed before the exact second pass.
    pub(crate) fn into_suspects(self) -> HashSet<(u64, u64)> {
        self.suspects
    }
}

pub(crate) fn verify_suspects<R: BufRead>(
    input: R,
    suspects: &HashSet<(u64, u64)>,
    max_blocks: u64,
) -> Result<(), Fail> {
    if max_blocks == 0 {
        return Ok(());
    }
    let mut exact = IdSet::default();
    let mut has_cur = false;
    let mut cur_raw: Vec<u8> = Vec::with_capacity(64);
    let mut cur_id: Vec<u8> = Vec::with_capacity(64);
    let mut seen_blocks = 0u64;
    let res = for_each_line(input, |line| {
        let line = line.as_bytes();
        if is_blank(line) {
            return Ok(());
        }
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let col0 = match body.iter().position(|&b| b == b'\t') {
            Some(tab) => &body[..tab],
            None => body,
        };
        if col0 == b"readID" {
            return Ok(());
        }
        if has_cur && cur_raw.as_slice() == col0 {
            return Ok(());
        }
        let id = normalise_read_id(col0)?;
        if has_cur && cur_id.as_slice() == id {
            cur_raw.clear();
            cur_raw.extend_from_slice(col0);
            return Ok(());
        }
        seen_blocks += 1;
        let pair = hash_pair(id);
        if suspects.contains(&pair) && !exact.insert(id)? {
            return Err(Fail::data("centrifuge-blocks", id));
        }
        if seen_blocks == max_blocks {
            return Err(Fail::Data { kind: STOP_PASS2, payload: Vec::new() });
        }
        has_cur = true;
        cur_raw.clear();
        cur_raw.extend_from_slice(col0);
        cur_id.clear();
        cur_id.extend_from_slice(id);
        Ok(())
    });
    match res {
        Err(Fail::Data { kind, .. }) if kind == STOP_PASS2 => Ok(()),
        other => other,
    }
}

pub fn centrifuge_audit_counts_with_bits<R: BufRead>(
    open_input: impl Fn() -> Result<R, Fail>,
    min_score: i64,
    min_hitlen: i64,
    fallback_taxids: &HashSet<Vec<u8>>,
    log2_bits: u32,
) -> Result<AuditCounts, Fail> {
    let mut bloom = Bloom::new(log2_bits);

    let min_score_128 = i128::from(min_score);
    let min_hitlen_128 = i128::from(min_hitlen);
    let fb_small: Vec<&[u8]> = if fallback_taxids.len() <= 4 {
        fallback_taxids.iter().map(Vec::as_slice).collect()
    } else {
        Vec::new()
    };
    let is_fallback = |taxid: &[u8]| -> bool {
        if fallback_taxids.is_empty() {
            false
        } else if !fb_small.is_empty() {
            fb_small.iter().any(|&fb| fb == taxid)
        } else {
            fallback_taxids.contains(taxid)
        }
    };

    let mut counts = AuditCounts::default();
    let mut has_cur = false;
    let mut cur_raw: Vec<u8> = Vec::with_capacity(64);
    let mut cur_id: Vec<u8> = Vec::with_capacity(64);
    let mut has_any_hit = false;
    let mut passes = false;
    let mut has_named = false;
    let mut max_hl_at_score: i128 = -1;
    let mut block_idx = 0u64;

    let flush = |c: &mut AuditCounts, any_hit: bool, pass: bool, named: bool, max_hl: i128| {
        c.total += 1;
        if any_hit {
            c.unfiltered_any += 1;
        } else {
            c.no_hit += 1;
        }
        if pass {
            c.classified += 1;
            if named {
                c.named_classified += 1;
            } else {
                c.fallback_only += 1;
            }
        } else if any_hit {
            c.below_threshold += 1;
        }
        if max_hl >= 0 {
            if max_hl < 25 {
                c.hl_lt25 += 1;
            } else if max_hl < 30 {
                c.hl_25_29 += 1;
            } else {
                c.hl_ge30 += 1;
            }
        }
    };

    let pass1 = for_each_line(open_input()?, |line| {
        let line = line.as_bytes();
        if is_blank(line) {
            return Ok(());
        }
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let mut columns: [&[u8]; 6] = [b""; 6];
        let mut n_columns = 0;
        let mut rest = body;
        let mut had_five_tabs = true;
        while n_columns < 5 {
            if let Some(tab) = rest.iter().position(|&b| b == b'\t') {
                columns[n_columns] = &rest[..tab];
                n_columns += 1;
                rest = &rest[tab + 1..];
            } else {
                columns[n_columns] = rest;
                n_columns += 1;
                had_five_tabs = false;
                break;
            }
        }
        if had_five_tabs {
            columns[5] = match rest.iter().position(|&b| b == b'\t') {
                Some(tab) => &rest[..tab],
                None => rest,
            };
            n_columns = 6;
        }
        if columns[0] == b"readID" {
            return Ok(());
        }
        if n_columns < 6 {
            return Err(Fail::data("centrifuge-audit-columns", head(line)));
        }
        if !(has_cur && cur_raw.as_slice() == columns[0]) {
            let id = normalise_read_id(columns[0])?;
            if has_cur && cur_id.as_slice() == id {
                cur_raw.clear();
                cur_raw.extend_from_slice(columns[0]);
            } else {
                block_idx += 1;
                bloom.add(id);
                if has_cur {
                    flush(&mut counts, has_any_hit, passes, has_named, max_hl_at_score);
                }
                has_cur = true;
                cur_raw.clear();
                cur_raw.extend_from_slice(columns[0]);
                cur_id.clear();
                cur_id.extend_from_slice(id);
                has_any_hit = false;
                passes = false;
                has_named = false;
                max_hl_at_score = -1;
            }
        }
        let taxid = strip(columns[2]);
        if columns[1] != b"unclassified" && taxid != b"0" && !taxid.is_empty() {
            has_any_hit = true;
            let sc = float_trunc(columns[3])? as i128;
            let hl = float_trunc(columns[5])? as i128;
            if sc >= min_score_128 {
                if hl > max_hl_at_score {
                    max_hl_at_score = hl;
                }
                if hl >= min_hitlen_128 {
                    passes = true;
                    if !has_named && !is_fallback(taxid) {
                        has_named = true;
                    }
                }
            }
        }
        Ok(())
    });

    let suspects = bloom.into_suspects();
    // A first-pass error comes first, as in Python, which raises it before the duplicate second pass.
    pass1?;

    if !suspects.is_empty() {
        verify_suspects(open_input()?, &suspects, block_idx)?;
    }

    if has_cur {
        flush(&mut counts, has_any_hit, passes, has_named, max_hl_at_score);
    }
    counts.unclassified = counts.no_hit + counts.below_threshold;
    if counts.classified + counts.unclassified != counts.total {
        return Err(Fail::Io(format!(
            "read accounting mismatch ({} + {} != {})",
            counts.classified, counts.unclassified, counts.total
        )));
    }
    Ok(counts)
}

pub fn centrifuge_audit_with_bits<R: BufRead, W: Write>(
    open_input: impl Fn() -> Result<R, Fail>,
    min_score: i64,
    min_hitlen: i64,
    fallback_taxids: &HashSet<Vec<u8>>,
    log2_bits: u32,
    out: &mut W,
) -> Result<(), Fail> {
    let c = centrifuge_audit_counts_with_bits(open_input, min_score, min_hitlen, fallback_taxids, log2_bits)?;
    writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        c.total,
        c.unfiltered_any,
        c.no_hit,
        c.classified,
        c.named_classified,
        c.fallback_only,
        c.below_threshold,
        c.hl_lt25,
        c.hl_25_29,
        c.hl_ge30,
        c.unclassified
    )?;
    Ok(())
}

pub fn centrifuge_audit<W: Write>(
    path: &OsStr,
    min_score: i64,
    min_hitlen: i64,
    fallback_taxids: &HashSet<Vec<u8>>,
    out: &mut W,
) -> Result<(), Fail> {
    centrifuge_audit_with_bits(|| lines::open(path), min_score, min_hitlen, fallback_taxids, DEFAULT_LOG2_BITS, out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fb_set(ids: &[&str]) -> HashSet<Vec<u8>> {
        ids.iter()
            .map(|s| strip(s.as_bytes()).to_vec())
            .filter(|v| !v.is_empty())
            .collect()
    }

    fn run_audit_bytes(
        input: &[u8],
        min_score: i64,
        min_hitlen: i64,
        fallbacks: &[&str],
        log2_bits: u32,
    ) -> Result<AuditCounts, Fail> {
        let fb = fb_set(fallbacks);
        centrifuge_audit_counts_with_bits(|| Ok(input), min_score, min_hitlen, &fb, log2_bits)
    }

    #[test]
    fn empty_and_header_only_inputs_return_eleven_zeros() {
        for text in [
            "",
            "\n  \r\n\t\n",
            "readID\n",
            "readID\tseqID\n",
            "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n",
        ] {
            let mut out = Vec::new();
            centrifuge_audit_with_bits(|| Ok(text.as_bytes()), 0, 25, &fb_set(&[]), 12, &mut out).unwrap();
            assert_eq!(
                String::from_utf8(out).unwrap(),
                "0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\n",
                "{text:?}"
            );
        }
    }

    #[test]
    fn accounts_every_read_category_fallback_and_hitlen_bucket_identically_to_python() {
        // r1: unclassified seqID -> no_hit
        // r2: taxID == 0 and blank taxID -> no_hit
        // r3: hit with score 40 < min_score (50), hl 80 -> has_any_hit, below_threshold, max_hl_at_score = -1 (no hl bucket!)
        // r4: hit with score 50 >= 50, hl 24.9 (< 25) -> below_threshold, hl_lt25
        // r5: multi-hit: fallback 12908 passes (hl 25), named 562 fails hitlen (hl 22) -> classified, fallback_only, hl_25_29
        // r6: multi-hit: fallback 12908 passes (hl 26), named 562 passes (hl 29.9) -> classified, named_classified, hl_25_29
        // r7 (@r7/1 + r7/2): named 9606 passes (hl 30.0) -> classified, named_classified, hl_ge30
        // r8: hit with score 60 >= 50, hl 0 -> below_threshold, hl_lt25
        // r9: hit with score 60 >= 50, hl -1 -> below_threshold, max_hl_at_score stays -1 (no hl bucket!)
        let data = "\
readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches
r1\tunclassified\t562\tbad_ignored\t0\tbad_ignored\t100\t1
r2\tNC_1\t0\tbad_ignored\t0\tbad_ignored\t100\t1
r2\tNC_2\t   \tbad_ignored\t0\tbad_ignored\t100\t1
r3\tNC_1\t562\t40\t0\t80\t100\t1
r4\tNC_1\t562\t50\t0\t24.9\t100\t1
r5\tNC_1\t 12908 \t60\t0\t25\t100\t2
r5\tNC_2\t562\t70\t0\t22\t100\t2
r6\tNC_1\t12908\t60\t0\t26\t100\t2
r6\tNC_2\t562\t60\t0\t29.9\t100\t2
@r7/1 comment\tNC_1\t12908\t10\t0\t90\t100\t2
r7/2\tNC_2\t9606\t55.8\t0\t30.0\t100\t2
r8\tNC_1\t562\t60\t0\t0\t100\t1
r9\tNC_1\t562\t60\t0\t-1\t100\t1
";
        let got = run_audit_bytes(data.as_bytes(), 50, 25, &["12908"], 12).unwrap();
        assert_eq!(
            got,
            AuditCounts {
                total: 9,
                unfiltered_any: 7,
                no_hit: 2,
                classified: 3,
                named_classified: 2,
                fallback_only: 1,
                below_threshold: 4,
                hl_lt25: 2,   // r4 (24) and r8 (0)
                hl_25_29: 2,  // r5 (25) and r6 (29)
                hl_ge30: 1,   // r7 (30)
                unclassified: 6,
            }
        );
    }

    #[test]
    fn enforces_column_count_and_eager_hitlen_float_parsing_like_classify_audit() {
        // Header with < 6 columns is skipped before column check, matching `if f[0] == "readID": continue`
        assert_eq!(run_audit_bytes(b"readID\tseqID\na\tunclassified\t0\t0\t0\t0\n", 0, 25, &[], 12).unwrap().total, 1);

        // Data line with < 6 columns is rejected even when min_score == 0 and min_hitlen == 0
        assert!(matches!(
            run_audit_bytes(b"a\tNC_1\t562\t100\t0\n", 0, 0, &[], 12),
            Err(Fail::Data { kind: "centrifuge-audit-columns", payload }) if payload == b"a\tNC_1\t562\t100\t0\n"
        ));

        // Unlike extract.parse_centrifuge, classify_audit._audit_one_sample parses BOTH f[3] and f[5]
        // unconditionally whenever seqID != "unclassified" and taxID not in ("0", ""), even if sc < min_score!
        assert!(matches!(
            run_audit_bytes(b"a\tNC_1\t562\t0\t0\tnot_a_float\n", 100, 25, &[], 12),
            Err(Fail::Data { kind: "float", payload }) if payload == b"not_a_float"
        ));
    }

    #[test]
    fn tiny_64_bit_bloom_filter_has_zero_false_positives_under_heavy_collisions() {
        // 300 distinct reads into both a 64-bit (`log2_bits = 6`) and a single-cache-line 512-bit
        // (`log2_bits = 9`) Bloom filter saturate the bitset, forcing suspects into Pass 2; Pass 2 must
        // resolve all of them with zero false positives.
        let mut lines = String::new();
        for i in 0..300u32 {
            lines.push_str(&format!("read_{i}\tNC_1\t562\t100\t0\t35\t150\t1\n"));
            lines.push_str(&format!("read_{i}/2\tNC_2\t562\t80\t0\t28\t150\t1\n"));
        }
        for bits in [6, 9] {
            let got = run_audit_bytes(lines.as_bytes(), 0, 25, &[], bits).unwrap();
            assert_eq!(got.total, 300);
            assert_eq!(got.classified, 300);
            assert_eq!(got.hl_ge30, 300);
        }
    }

    #[test]
    fn tiny_64_bit_bloom_filter_catches_first_reopened_block_in_exact_python_file_order() {
        // Read A appears at block 1 and block 55; Read B appears at block 2 and block 40.
        // Python fails on B at block 40 (before reaching A's second block at 55).
        let mut lines = String::new();
        lines.push_str("readA\tNC_1\t562\t100\t0\t30\n");
        lines.push_str("readB\tNC_1\t562\t100\t0\t30\n");
        for i in 0..37u32 {
            lines.push_str(&format!("unique_{i}\tNC_1\t562\t100\t0\t30\n"));
        }
        lines.push_str("@readB/2 extra\tNC_1\t562\t100\t0\t30\n"); // block 40: first duplicate!
        for i in 37..51u32 {
            lines.push_str(&format!("unique_{i}\tNC_1\t562\t100\t0\t30\n"));
        }
        lines.push_str("readA\tNC_1\t562\t100\t0\t30\n"); // block 55: second duplicate
        assert!(matches!(
            run_audit_bytes(lines.as_bytes(), 0, 25, &[], 6),
            Err(Fail::Data { kind: "centrifuge-blocks", payload }) if payload == b"readB"
        ));
    }

    #[test]
    fn preserves_python_error_order_when_duplicate_or_collision_precedes_other_errors() {
        // Case 1: True duplicate at block 3 precedes a float error at block 4 -> Python raises the float error in
        // its first pass, before the duplicate check, so the helper must report the float error too.
        let dup_then_bad_float = b"\
r1\tNC_1\t562\t100\t0\t30\n\
r2\tNC_1\t562\t100\t0\t30\n\
r1\tNC_1\t562\t100\t0\t30\n\
r3\tNC_1\t562\tbad_float\t0\t30\n";
        assert!(matches!(
            run_audit_bytes(dup_then_bad_float, 0, 25, &[], 6),
            Err(Fail::Data { kind: "float", payload }) if payload == b"bad_float"
        ));

        // Case 2: 80 distinct reads (heavy Bloom collisions in 64-bit filter, NO true duplicate), followed by
        // a float error on read 80, followed by invalid UTF-8 bytes on read 81 -> must report the float error!
        let mut buf = Vec::new();
        for i in 0..80u32 {
            buf.extend_from_slice(format!("u_{i}\tNC_1\t562\t100\t0\t30\n").as_bytes());
        }
        buf.extend_from_slice(b"u_80\tNC_1\t562\toops\t0\t30\n");
        buf.extend_from_slice(b"u_81\tNC_1\t562\t100\t0\t30\xff\n");
        assert!(matches!(
            run_audit_bytes(&buf, 0, 25, &[], 6),
            Err(Fail::Data { kind: "float", payload }) if payload == b"oops"
        ));
    }

    #[test]
    fn handles_empty_normalised_read_id_across_contiguous_and_separated_blocks() {
        let contiguous_blank_id = b"\tNC_1\t562\t100\t0\t30\n  \tNC_2\t562\t100\t0\t35\n";
        let got = run_audit_bytes(contiguous_blank_id, 0, 25, &[], 6).unwrap();
        assert_eq!(got.total, 1);

        let separated_blank_id = b"\tNC_1\t562\t100\t0\t30\nr1\tNC_1\t562\t100\t0\t30\n  \tNC_2\t562\t100\t0\t35\n";
        assert!(matches!(
            run_audit_bytes(separated_blank_id, 0, 25, &[], 6),
            Err(Fail::Data { kind: "centrifuge-blocks", payload }) if payload.is_empty()
        ));
    }
}
