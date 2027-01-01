//! `extract.parse_kraken2` and `extract.parse_centrifuge`: which reads a classifier left unclassified.
//!
//! Output of both: the IDs of the reads to extract (unclassified or low-score) in file order, a line holding
//! one tab, then `total <tab> classified <tab> low-score <tab> sum h <tab> sum h^2`: the checksum of every read ID
//! of `io_utils.IdChecksum` (h = adler32 << 32 | crc32 of the ID; sums mod 2^64).
//! A read ID never holds whitespace, so the separator line cannot be an ID.

use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
use std::io::{BufRead, Write};

use crate::lines::for_each_line;
use crate::pytext::{float_trunc, is_blank, normalise_read_id, strip};
use crate::Fail;

/// At most 80 characters of a line go into Python's message; 400 bytes hold them.
pub(crate) fn head(line: &[u8]) -> &[u8] {
    let mut end = line.len().min(400);
    while end < line.len() && (line[end] & 0xc0) == 0x80 {
        end -= 1;
    }
    &line[..end]
}

/// The read IDs seen so far: one byte buffer and an open-addressing table over it, so that tens of
/// millions of IDs cost no allocation each and the table grows without touching the IDs again.
#[derive(Default)]
pub(crate) struct IdSet {
    bytes: Vec<u8>,
    ids: Vec<(u64, usize, usize)>, // hash, start and end in `bytes`
    slots: Vec<u32>,               // index into `ids` plus one; 0 is free
}

impl IdSet {
    /// False when the ID was already there.
    pub(crate) fn insert(&mut self, id: &[u8]) -> Result<bool, Fail> {
        if self.ids.len() * 2 >= self.slots.len() {
            self.slots = vec![0; (self.slots.len() * 2).max(1 << 12)];
            for (i, (hash, _, _)) in self.ids.iter().enumerate() {
                let slot = Self::free_slot(&self.slots, *hash);
                self.slots[slot] = i as u32 + 1;
            }
        }
        let hash = BuildHasherDefault::<DefaultHasher>::default().hash_one(id);
        let mask = self.slots.len() - 1;
        let mut slot = hash as usize & mask;
        while self.slots[slot] != 0 {
            let (other, start, end) = self.ids[self.slots[slot] as usize - 1];
            if other == hash && &self.bytes[start..end] == id {
                return Ok(false);
            }
            slot = (slot + 1) & mask;
        }
        let number = u32::try_from(self.ids.len() + 1).map_err(|_| Fail::Io("more than 2^32 reads".into()))?;
        self.slots[slot] = number;
        self.ids.push((hash, self.bytes.len(), self.bytes.len() + id.len()));
        self.bytes.extend_from_slice(id);
        Ok(true)
    }

    fn free_slot(slots: &[u32], hash: u64) -> usize {
        let mask = slots.len() - 1;
        let mut slot = hash as usize & mask;
        while slots[slot] != 0 {
            slot = (slot + 1) & mask;
        }
        slot
    }
}

#[derive(Default)]
struct Report {
    seen: IdSet,
    total: u64,
    classified: u64,
    low: u64,
    sum_h: u64,
    sum_h2: u64,
}

/// zlib's Adler-32 (`zlib.adler32` in Python).
fn adler32(bytes: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for chunk in bytes.chunks(5552) {
        for &byte in chunk {
            a += u32::from(byte);
            b += a;
        }
        a %= 65521;
        b %= 65521;
    }
    (b << 16) | a
}

/// `io_utils.IdChecksum`'s h of one read ID.
fn id_hash(id: &[u8]) -> u64 {
    let mut crc = flate2::Crc::new();
    crc.update(id);
    (u64::from(adler32(id)) << 32) | u64::from(crc.sum())
}

impl Report {
    /// False when the read ID was already there.
    fn claim(&mut self, id: &[u8]) -> Result<bool, Fail> {
        self.seen.insert(id)
    }

    /// One finished read: 2 classified, 1 only low-score assignments, 0 no assignment.
    /// Only the IDs of reads to extract are written: the caller needs no ID of a classified read.
    fn read<W: Write>(&mut self, id: &[u8], status: u8, out: &mut W) -> Result<(), Fail> {
        if status != 2 {
            out.write_all(id)?;
            out.write_all(b"\n")?;
        }
        self.total += 1;
        let h = id_hash(id);
        self.sum_h = self.sum_h.wrapping_add(h);
        self.sum_h2 = self.sum_h2.wrapping_add(h.wrapping_mul(h));
        self.classified += u64::from(status == 2);
        self.low += u64::from(status == 1);
        Ok(())
    }

    fn finish<W: Write>(self, out: &mut W) -> Result<(), Fail> {
        out.write_all(b"\t\n")?;
        writeln!(out, "{}\t{}\t{}\t{}\t{}", self.total, self.classified, self.low, self.sum_h, self.sum_h2)?;
        Ok(())
    }
}

/// Kraken2 per-read output: `C|U <tab> read ID <tab> taxID ...`, one line per read.
pub fn kraken2<R: BufRead, W: Write>(input: R, out: &mut W) -> Result<(), Fail> {
    let mut report = Report::default();
    for_each_line(input, |line| {
        let line = line.as_bytes();
        if is_blank(line) {
            return Ok(());
        }
        let mut fields = line.splitn(3, |b| *b == b'\t');
        let (Some(status), Some(id), Some(_)) = (fields.next(), fields.next(), fields.next()) else {
            return Err(Fail::data("kraken2-format", head(line)));
        };
        if status != b"C" && status != b"U" {
            return Err(Fail::data("kraken2-format", head(line)));
        }
        let id = normalise_read_id(id)?;
        if !report.claim(id)? {
            return Err(Fail::data("kraken2-twice", id));
        }
        report.read(id, if status == b"U" { 0 } else { 2 }, out)
    })?;
    report.finish(out)
}

/// Centrifuge / Centrifuger per-read output (`extract.centrifuge_reads`): consecutive lines of one read
/// are one read; an assignment counts when score >= `min_score` and hit length >= `min_hitlen`.
pub fn centrifuge<R: BufRead, W: Write>(input: R, min_score: i64, min_hitlen: i64, out: &mut W) -> Result<(), Fail> {
    let thresholds = min_score != 0 || min_hitlen != 0;
    let need = if thresholds { 6 } else { 3 };
    let below = |field: &[u8], minimum: i64| -> Result<bool, Fail> {
        // `as` saturates, which keeps the order against any 64-bit threshold
        Ok((float_trunc(field)? as i128) < i128::from(minimum))
    };
    let mut report = Report::default();
    let mut current: Option<Vec<u8>> = None;
    let mut status = 0u8;
    for_each_line(input, |line| {
        let line = line.as_bytes();
        if is_blank(line) {
            return Ok(());
        }
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let mut columns: [&[u8]; 6] = [b""; 6];
        let mut n_columns = 0;
        for column in body.split(|b| *b == b'\t').take(6) {
            columns[n_columns] = column;
            n_columns += 1;
        }
        if columns[0] == b"readID" {
            return Ok(());
        }
        if n_columns < need {
            return Err(Fail::data("centrifuge-columns", head(line)));
        }
        let id = normalise_read_id(columns[0])?;
        if current.as_deref() != Some(id) {
            if !report.claim(id)? {
                return Err(Fail::data("centrifuge-blocks", id));
            }
            if let Some(previous) = current.as_deref() {
                report.read(previous, status, out)?;
            }
            current = Some(id.to_vec());
            status = 0;
        }
        let taxid = strip(columns[2]);
        if columns[1] != b"unclassified" && taxid != b"0" && !taxid.is_empty() {
            if thresholds && (below(columns[3], min_score)? || below(columns[5], min_hitlen)?) {
                status = status.max(1);
            } else {
                status = 2;
            }
        }
        Ok(())
    })?;
    if let Some(last) = current.as_deref() {
        report.read(last, status, out)?;
    }
    report.finish(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn text(result: Result<Vec<u8>, Fail>) -> Result<String, Fail> {
        result.map(|bytes| String::from_utf8(bytes).unwrap())
    }

    fn run_kraken2(input: &str) -> Result<String, Fail> {
        let mut out = Vec::new();
        text(kraken2(input.as_bytes(), &mut out).map(|()| out))
    }

    fn run_centrifuge(input: &str, min_score: i64, min_hitlen: i64) -> Result<String, Fail> {
        let mut out = Vec::new();
        text(centrifuge(input.as_bytes(), min_score, min_hitlen, &mut out).map(|()| out))
    }

    #[test]
    fn id_set_knows_what_it_holds_while_it_grows() {
        let mut set = IdSet::default();
        for i in 0..20000u32 {
            assert!(set.insert(format!("read{i}").as_bytes()).unwrap());
        }
        assert!(set.insert(b"").unwrap() && !set.insert(b"").unwrap());
        for i in (0..20000u32).step_by(7) {
            assert!(!set.insert(format!("read{i}").as_bytes()).unwrap());
        }
        assert!(set.insert(b"read20000").unwrap());
    }

    #[test]
    fn kraken2_lists_only_the_unclassified_reads() {
        let got = run_kraken2("C\tr1\t2\t100\t2:66\n\nU\t@r2 comment\t0\nU\tr3/1\t0\n").unwrap();
        assert_eq!(got, "r2\nr3\n\t\n3\t1\t0\t236441112956750425\t8075017750161616163\n");
        assert_eq!(run_kraken2("").unwrap(), "\t\n0\t0\t0\t0\t0\n");
    }

    #[test]
    fn kraken2_rejects_reports_and_repeated_reads() {
        assert!(matches!(run_kraken2(" 50.00\t10\t10\tU\t0\tunclassified\n"), Err(Fail::Data { kind: "kraken2-format", .. })));
        assert!(matches!(run_kraken2("C\tr1\n"), Err(Fail::Data { kind: "kraken2-format", .. })));
        assert!(matches!(run_kraken2("C\tr1\t1\nU\tr1/2\t0\n"), Err(Fail::Data { kind: "kraken2-twice", payload }) if payload == b"r1"));
        assert!(matches!(run_kraken2("C\t@\t1\n"), Err(Fail::Data { kind: "read-id", .. })));
    }

    const CENTRIFUGE: &str = "readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n\
                              a\tunclassified\t0\t0\t0\t0\t100\t1\n\
                              b\tNC_1\t562\t900\t0\t60\t100\t1\n\
                              c\tNC_2\t10239\t49\t0\t22\t100\t2\n\
                              c\tNC_3\t9606\t30\t0\t20\t100\t2\n\
                              d\tNC_4\t1\t10.9\t0\t21\t100\t1\n";

    #[test]
    fn centrifuge_groups_consecutive_lines_and_applies_inclusive_thresholds() {
        assert_eq!(run_centrifuge(CENTRIFUGE, 0, 0).unwrap(), "a\n\t\n4\t3\t0\t112028758618003575\t4705498662430804587\n");
        assert_eq!(run_centrifuge(CENTRIFUGE, 49, 22).unwrap(), "a\nd\n\t\n4\t2\t1\t112028758618003575\t4705498662430804587\n");
        assert_eq!(run_centrifuge(CENTRIFUGE, 0, 30).unwrap(), "a\nc\nd\n\t\n4\t1\t2\t112028758618003575\t4705498662430804587\n");
        assert_eq!(run_centrifuge("", 5, 5).unwrap(), "\t\n0\t0\t0\t0\t0\n");
    }

    #[test]
    fn centrifuge_rejects_short_lines_reopened_reads_and_bad_numbers() {
        let short = "a\tNC_1\t562\n";
        assert_eq!(run_centrifuge(short, 0, 0).unwrap(), "\t\n1\t1\t0\t27584972528795203\t12359909305077564809\n");
        assert!(matches!(run_centrifuge(short, 10, 0), Err(Fail::Data { kind: "centrifuge-columns", .. })));
        assert!(matches!(run_centrifuge("a\tx\t1\nb\tx\t1\na\tx\t1\n", 0, 0), Err(Fail::Data { kind: "centrifuge-blocks", payload }) if payload == b"a"));
        assert!(matches!(run_centrifuge("a\tx\t1\tnan\t0\t5\n", 1, 0), Err(Fail::Data { kind: "float", payload }) if payload == b"nan"));
        // the hit length is read only when the score passes
        assert_eq!(run_centrifuge("a\tx\t1\t0\t0\tbad\n", 1, 0).unwrap(), "a\n\t\n1\t0\t1\t27584972528795203\t12359909305077564809\n");
        assert!(matches!(run_centrifuge("a\tx\t1\t5\t0\tbad\n", 1, 0), Err(Fail::Data { kind: "float", .. })));
    }
}
