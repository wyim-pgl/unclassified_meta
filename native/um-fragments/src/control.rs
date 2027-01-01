//! `control._file_grids` (Centrifuge / Centrifuger): the control-summary grid of one per-read file.
//!
//! For every read, the reads that stay classified at each (min_hitlen, min_score) cell, as `control._Grid.add`
//! counts them, kept apart for control reads (`--all-control`, or a read ID starting with `--prefix`) and real
//! reads. Output (`FORMAT` first, so that an older or newer build is refused by the Python caller):
//!
//! ```text
//! um-fragments control-grid 1
//! control <tab> reads <tab> cell[0][0] <tab> ... cell[H-1][S]
//! real <tab> reads <tab> ...
//! ```
//!
//! `cell[i][j]`: reads whose best score among hits with hit length >= hitlens[i] has exactly j score cutoffs at
//! or below it (row-major, H hit-length cutoffs times S + 1 score bins). The duplicate check is the one of
//! `centrifuge-audit`: a 64 MiB Bloom filter, then an exact pass over the suspects only.

use std::ffi::OsStr;
use std::io::{BufRead, Write};

use crate::audit::{verify_suspects, Bloom, DEFAULT_LOG2_BITS};
use crate::lines::{self, for_each_line};
use crate::pytext::{float_trunc, is_blank, normalise_read_id, strip};
use crate::reads::head;
use crate::Fail;

pub const FORMAT: &str = "um-fragments control-grid 1";

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Grid {
    pub n: u64,
    pub cell: Vec<u64>,
}

/// Which reads are control reads.
pub struct Split<'a> {
    pub prefix: Option<&'a [u8]>,
    pub all_control: bool,
}

struct Tally<'a> {
    scores: &'a [i128],
    hitlens: &'a [i128],
    top: Vec<Option<i128>>, // best score among the hits that pass exactly the first k hit-length cutoffs
}

impl Tally<'_> {
    fn hit(&mut self, score: i128, hitlen: i128) {
        let k = self.hitlens.partition_point(|&c| c <= hitlen);
        if self.top[k].is_none_or(|t| score > t) {
            self.top[k] = Some(score);
        }
    }

    /// Add the current read to `grid` and start the next one.
    fn flush(&mut self, grid: &mut Grid) {
        grid.n += 1;
        let width = self.scores.len() + 1;
        let mut best: Option<i128> = None;
        for i in (0..self.hitlens.len()).rev() {
            if let Some(t) = self.top[i + 1] {
                if best.is_none_or(|b| t > b) {
                    best = Some(t);
                }
            }
            if let Some(b) = best {
                grid.cell[i * width + self.scores.partition_point(|&s| s <= b)] += 1;
            }
        }
        self.top.iter_mut().for_each(|t| *t = None);
    }
}

/// `[control, real]` grids of one file. `scores` and `hitlens` must be strictly increasing.
pub fn control_grid_counts<R: BufRead>(
    open_input: impl Fn() -> Result<R, Fail>,
    scores: &[i128],
    hitlens: &[i128],
    split: &Split,
    log2_bits: u32,
) -> Result<[Grid; 2], Fail> {
    let empty = Grid { n: 0, cell: vec![0; hitlens.len() * (scores.len() + 1)] };
    let mut grids = [empty.clone(), empty];
    let mut tally = Tally { scores, hitlens, top: vec![None; hitlens.len() + 1] };
    let mut bloom = Bloom::new(log2_bits);
    let mut has_cur = false;
    let mut cur_ctrl = false;
    let mut cur_raw: Vec<u8> = Vec::with_capacity(64);
    let mut cur_id: Vec<u8> = Vec::with_capacity(64);
    let mut blocks = 0u64;

    let pass1 = for_each_line(open_input()?, |line| {
        let line = line.as_bytes();
        if is_blank(line) {
            return Ok(());
        }
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let mut columns: [&[u8]; 6] = [b""; 6];
        let mut n_columns = 0;
        for (slot, field) in columns.iter_mut().zip(body.split(|&b| b == b'\t')) {
            *slot = field;
            n_columns += 1;
        }
        if columns[0] == b"readID" {
            return Ok(());
        }
        if n_columns < 6 {
            return Err(Fail::data("control-columns", head(line)));
        }
        if !(has_cur && cur_raw.as_slice() == columns[0]) {
            let id = normalise_read_id(columns[0])?;
            if !(has_cur && cur_id.as_slice() == id) {
                blocks += 1;
                bloom.add(id);
                if has_cur {
                    tally.flush(&mut grids[usize::from(!cur_ctrl)]);
                }
                has_cur = true;
                cur_ctrl = split.all_control || split.prefix.is_some_and(|p| id.starts_with(p));
                cur_id.clear();
                cur_id.extend_from_slice(id);
            }
            cur_raw.clear();
            cur_raw.extend_from_slice(columns[0]);
        }
        let taxid = strip(columns[2]);
        if columns[1] != b"unclassified" && taxid != b"0" && !taxid.is_empty() {
            let score = float_trunc(columns[3])? as i128;
            let hitlen = float_trunc(columns[5])? as i128;
            tally.hit(score, hitlen);
        }
        Ok(())
    });
    let suspects = bloom.into_suspects();
    pass1?; // a first-pass error comes first, as in Python, which raises it before the duplicate second pass
    if !suspects.is_empty() {
        verify_suspects(open_input()?, &suspects, blocks)?;
    }
    if has_cur {
        tally.flush(&mut grids[usize::from(!cur_ctrl)]);
    }
    Ok(grids)
}

pub fn control_grid<W: Write>(
    path: &OsStr,
    scores: &[i128],
    hitlens: &[i128],
    split: &Split,
    out: &mut W,
) -> Result<(), Fail> {
    let grids = control_grid_counts(|| lines::open(path), scores, hitlens, split, DEFAULT_LOG2_BITS)?;
    writeln!(out, "{FORMAT}")?;
    for (name, grid) in ["control", "real"].iter().zip(&grids) {
        write!(out, "{name}\t{}", grid.n)?;
        for c in &grid.cell {
            write!(out, "\t{c}")?;
        }
        writeln!(out)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const SCORES: [i128; 3] = [0, 50, 100];
    const HITLENS: [i128; 3] = [0, 22, 30];

    fn grids(input: &str, prefix: Option<&str>, all_control: bool, bits: u32) -> Result<[Grid; 2], Fail> {
        let split = Split { prefix: prefix.map(str::as_bytes), all_control };
        control_grid_counts(|| Ok(input.as_bytes()), &SCORES, &HITLENS, &split, bits)
    }

    /// `control._Grid.add` written out naively: classified at (i, j) iff some hit has hitlen >= hitlens[i] and
    /// score >= scores[j]; the cell is the largest such j.
    fn oracle(reads: &[Vec<(i128, i128)>]) -> Grid {
        let mut g = Grid { n: 0, cell: vec![0; HITLENS.len() * (SCORES.len() + 1)] };
        for hits in reads {
            g.n += 1;
            for (i, &h) in HITLENS.iter().enumerate() {
                if let Some(best) = hits.iter().filter(|(_, hl)| *hl >= h).map(|(s, _)| *s).max() {
                    g.cell[i * (SCORES.len() + 1) + SCORES.iter().filter(|&&s| s <= best).count()] += 1;
                }
            }
        }
        g
    }

    #[test]
    fn splits_control_and_real_reads_and_bins_multi_hit_reads_at_the_boundaries() {
        let data = "\
readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches
CTRL_a\tNC_1\t562\t50\t0\t22\t100\t2
CTRL_a/2\tNC_2\t9606\t120.9\t0\t21.9\t100\t2
CTRL_b\tunclassified\t0\t0\t0\t0\t100\t1
r1\tNC_1\t 0 \t300\t0\t300\t100\t1
r2\tNC_1\t562\t-5\t0\t30\t100\t1
@r3/1 x\tNC_1\t562\t99.99\t0\t30.0\t100\t1
";
        let [c, r] = grids(data, Some("CTRL_"), false, 12).unwrap();
        assert_eq!(c, oracle(&[vec![(50, 22), (120, 21)], vec![]]));
        assert_eq!(r, oracle(&[vec![], vec![(-5, 30)], vec![(99, 30)]]));
        let [all, none] = grids(data, None, true, 12).unwrap();
        assert_eq!((all.n, none.n), (5, 0));
        let [none, all] = grids(data, None, false, 12).unwrap();
        assert_eq!((none.n, all.n), (0, 5));
    }

    #[test]
    fn matches_the_naive_grid_on_seeded_random_reads() {
        let mut state = 7u64;
        let mut next = |m: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % m
        };
        let (mut text, mut reads) = (String::new(), Vec::new());
        for r in 0..2000 {
            let mut hits = Vec::new();
            let lines = next(4);
            for _ in 0..lines {
                let (s, h) = (next(130) as i128 - 10, next(40) as i128);
                let taxid = if next(5) == 0 { "0" } else { "562" };
                text.push_str(&format!("q{r}\tNC_1\t{taxid}\t{s}\t0\t{h}\n"));
                if taxid != "0" {
                    hits.push((s, h));
                }
            }
            if lines == 0 {
                text.push_str(&format!("q{r}\tunclassified\t0\t0\t0\t0\n"));
            }
            reads.push(hits);
        }
        let [c, r] = grids(&text, Some("CTRL_"), false, 6).unwrap();
        assert_eq!(c.n, 0);
        assert_eq!(r, oracle(&reads));
    }

    #[test]
    fn refuses_separated_blocks_short_lines_and_bad_numbers_like_python() {
        let mut text = String::from("dup\tNC_1\t562\t1\t0\t1\n");
        for i in 0..100 {
            text.push_str(&format!("u{i}\tNC_1\t562\t1\t0\t1\n"));
        }
        text.push_str("dup/2\tNC_1\t562\t1\t0\t1\n");
        for bits in [6, 29] {
            assert!(matches!(grids(&text, None, false, bits),
                Err(Fail::Data { kind: "centrifuge-blocks", payload }) if payload == b"dup"));
        }
        assert!(matches!(grids("a\tNC_1\t562\t1\t0\n", None, false, 12),
            Err(Fail::Data { kind: "control-columns", payload }) if payload == b"a\tNC_1\t562\t1\t0\n"));
        // the float error comes first even after a duplicate, as in Python's first pass
        assert!(matches!(grids("a\tNC_1\t1\t1\t0\t1\nb\tNC_1\t1\t1\t0\t1\na\tNC_1\t1\tx\t0\t1\n", None, false, 6),
            Err(Fail::Data { kind: "float", payload }) if payload == b"x"));
    }
}
