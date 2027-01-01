//! `fragments.count_primary` and `fragments.count_classes`: Bowtie 2 SAM records grouped by read name.

use std::collections::HashMap;
use std::hash::Hash;
use std::io::{BufRead, Write};

use crate::lines::for_each_line;
use crate::pytext::{flag_bits, int_value};
use crate::Fail;

/// Counts per key, kept in the order the keys first appeared (a Python `Counter`).
struct Tally<T> {
    index: HashMap<Vec<T>, usize>,
    rows: Vec<(Vec<T>, u64)>,
}

impl<T: Hash + Eq + Clone> Tally<T> {
    fn new() -> Self {
        Tally { index: HashMap::new(), rows: Vec::new() }
    }

    fn add(&mut self, key: &[T]) {
        match self.index.get(key) {
            Some(&i) => self.rows[i].1 += 1,
            None => {
                self.index.insert(key.to_vec(), self.rows.len());
                self.rows.push((key.to_vec(), 1));
            }
        }
    }
}

/// The read name of the fragment being collected (`name` in `sam_fragments`; None before the first record).
#[derive(Default)]
struct Group {
    name: Vec<u8>,
    open: bool,
}

impl Group {
    /// True when `qname` starts a new fragment and one was open before it.
    fn starts_after_another(&mut self, qname: &[u8]) -> Option<bool> {
        if self.open && self.name == qname {
            return None;
        }
        let closes = self.open;
        self.name.clear();
        self.name.extend_from_slice(qname);
        self.open = true;
        Some(closes)
    }
}

/// `x = x or ref` on a reference name: the first non-empty one stays; before that the latest is kept.
#[derive(Default)]
struct Slot {
    name: Vec<u8>,
    seen: bool,
}

impl Slot {
    fn offer(&mut self, name: &[u8]) {
        if self.name.is_empty() {
            self.name.extend_from_slice(name);
            self.seen = true;
        }
    }

    fn clear(&mut self) {
        self.name.clear();
        self.seen = false;
    }
}

#[derive(Default)]
struct Primary {
    first: Slot,
    second: Slot,
}

impl Primary {
    /// `primary_target`: mate 1's sequence, else mate 2's, else nothing.
    fn close(&mut self, counts: &mut Tally<u8>) {
        if !self.first.name.is_empty() {
            counts.add(&self.first.name);
        } else if self.second.seen {
            counts.add(&self.second.name);
        }
        self.first.clear();
        self.second.clear();
    }
}

/// Fragments per reference sequence under the 'primary' policy.
/// Output: `count <tab> 1 when the name ends in a newline, else 0 <tab> name`, then `n <tab> fragments`.
pub fn primary<R: BufRead, W: Write>(input: R, out: &mut W) -> Result<(), Fail> {
    let mut counts = Tally::new();
    let mut fragments = 0u64;
    let mut group = Group::default();
    let mut state = Primary::default();
    for_each_line(input, |line| {
        if line.starts_with('@') {
            return Ok(());
        }
        let mut fields = line.splitn(4, '\t').map(str::as_bytes);
        let (Some(qname), Some(flag), Some(rname)) = (fields.next(), fields.next(), fields.next()) else {
            return Ok(());
        };
        if let Some(closes) = group.starts_after_another(qname) {
            if closes {
                state.close(&mut counts);
            }
            fragments += 1;
        }
        let flag = flag_bits(flag)?;
        if flag & 0x904 == 0 && rname != b"*" {
            if flag & 0x80 != 0 { &mut state.second } else { &mut state.first }.offer(rname);
        }
        Ok(())
    })?;
    if group.open {
        state.close(&mut counts);
    }
    for (name, count) in &counts.rows {
        let (newline, name) = match name.split_last() {
            Some((b'\n', rest)) => (1, rest),
            _ => (0, name.as_slice()),
        };
        write!(out, "{count}\t{newline}\t")?;
        out.write_all(name)?;
        out.write_all(b"\n")?;
    }
    writeln!(out, "n\t{fragments}")?;
    Ok(())
}

/// The sequence -> feature map the Python side writes: `u32 length, name, u32 feature rank` (little endian)
/// per sequence, the rank being the position of the feature among the sorted distinct features.
pub fn read_map(bytes: &[u8]) -> Result<HashMap<Vec<u8>, u32>, Fail> {
    let bad = || Fail::Io("the --map file is truncated".into());
    let word = |at: usize| -> Result<u32, Fail> {
        let four = bytes.get(at..at + 4).ok_or_else(bad)?;
        Ok(u32::from_le_bytes(four.try_into().expect("four bytes")))
    };
    let mut map = HashMap::new();
    let mut at = 0;
    while at < bytes.len() {
        let len = word(at)? as usize;
        let name = bytes.get(at + 4..at + 4 + len).ok_or_else(bad)?;
        map.insert(name.to_vec(), word(at + 4 + len)?);
        at += len + 8;
    }
    Ok(map)
}

/// One aligned record of the open fragment; the reference name is `names[start..end]`.
struct Aligned {
    mate: usize,
    score: i128,
    start: usize,
    end: usize,
}

#[derive(Default)]
struct Scored {
    aligned: Vec<Aligned>,
    names: Vec<u8>,
    ranks: Vec<u32>,
}

impl Scored {
    /// `fragment_class`: the features of the best-scoring alignments of each mate, sorted and distinct.
    fn close(&mut self, map: &HashMap<Vec<u8>, u32>, classes: &mut Tally<u32>) -> Result<(), Fail> {
        let mut best: [Option<i128>; 2] = [None, None];
        for a in &self.aligned {
            if best[a.mate].is_none_or(|b| a.score > b) {
                best[a.mate] = Some(a.score);
            }
        }
        self.ranks.clear();
        for a in &self.aligned {
            if Some(a.score) == best[a.mate] {
                let name = &self.names[a.start..a.end];
                self.ranks.push(*map.get(name).ok_or_else(|| Fail::data("missing-ref", name))?);
            }
        }
        self.ranks.sort_unstable();
        self.ranks.dedup();
        classes.add(&self.ranks);
        self.aligned.clear();
        self.names.clear();
        Ok(())
    }
}

/// Fragments per class under the 'feature' policy.
/// Output: `count <tab> comma-separated feature ranks (empty: unmapped)`, then `n <tab> fragments`.
pub fn classes<R: BufRead, W: Write>(input: R, map: &HashMap<Vec<u8>, u32>, out: &mut W) -> Result<(), Fail> {
    let mut classes = Tally::new();
    let mut fragments = 0u64;
    let mut group = Group::default();
    let mut state = Scored::default();
    for_each_line(input, |line| {
        if line.starts_with('@') {
            return Ok(());
        }
        let mut fields = line.split('\t').map(str::as_bytes);
        let (Some(qname), Some(flag), Some(rname)) = (fields.next(), fields.next(), fields.next()) else {
            return Ok(());
        };
        if let Some(closes) = group.starts_after_another(qname) {
            if closes {
                state.close(map, &mut classes)?;
            }
            fragments += 1;
        }
        // Python reads the AS:i tag before the flag, so a line with both wrong reports the tag.
        let score = match fields.skip(8).find(|tag| tag.starts_with(b"AS:i:")) {
            Some(tag) => int_value(&tag[5..])?,
            None => 0,
        };
        let flag = flag_bits(flag)?;
        if flag & 0x4 == 0 && rname != b"*" {
            let start = state.names.len();
            state.names.extend_from_slice(rname);
            let mate = usize::from(flag & 0x80 != 0);
            state.aligned.push(Aligned { mate, score, start, end: state.names.len() });
        }
        Ok(())
    })?;
    if group.open {
        state.close(map, &mut classes)?;
    }
    for (ranks, count) in &classes.rows {
        write!(out, "{count}\t")?;
        for (i, rank) in ranks.iter().enumerate() {
            if i > 0 {
                out.write_all(b",")?;
            }
            write!(out, "{rank}")?;
        }
        out.write_all(b"\n")?;
    }
    writeln!(out, "n\t{fragments}")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run_primary(sam: &str) -> Result<String, Fail> {
        let mut out = Vec::new();
        primary(sam.as_bytes(), &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    fn run_classes(sam: &str) -> Result<String, Fail> {
        let map: HashMap<Vec<u8>, u32> =
            [("a1", 1), ("a2", 1), ("b", 2), ("host", 0)].into_iter().map(|(k, v)| (k.as_bytes().to_vec(), v)).collect();
        let mut out = Vec::new();
        classes(sam.as_bytes(), &map, &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    #[test]
    fn primary_prefers_mate_one_and_skips_secondary() {
        let sam = "@HD\tVN:1.0\n\
                   p\t99\tA\t1\n p\n\
                   p\t147\tB\t1\n\
                   q\t77\t*\t0\nq\t137\tB\t1\nq\t393\tC\t1\n\
                   s\t0\tA\t1\ns\t256\tC\t1\n\
                   u\t4\t*\t0\n";
        assert_eq!(run_primary(sam).unwrap(), "2\t0\tA\n1\t0\tB\nn\t4\n");
    }

    #[test]
    fn primary_keeps_python_edge_cases() {
        assert_eq!(run_primary("").unwrap(), "n\t0\n");
        // three fields: the reference keeps the line end; an empty reference counts only through mate 2
        assert_eq!(run_primary("a\t0\tX\nb\t0\tX").unwrap(), "1\t1\tX\n1\t0\tX\nn\t2\n");
        assert_eq!(run_primary("a\t128\t\t1\nb\t0\t\t1\n").unwrap(), "1\t0\t\nn\t2\n");
        assert_eq!(run_primary("a\t0\tX\t1\n\nshort\tline\na\t0\tY\t1\n").unwrap(), "1\t0\tX\nn\t1\n");
        assert!(matches!(run_primary("a\tx\tX\t1\n"), Err(Fail::Data { kind: "int", .. })));
    }

    #[test]
    fn classes_use_the_best_score_of_each_mate() {
        let tags = |score: &str| format!("1\t42\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\tAS:i:{score}");
        let sam = format!(
            "f\t99\ta1\t{}\nf\t355\tb\t{}\nf\t147\ta2\t{}\n\
             g\t0\tb\t{}\ng\t256\thost\t{}\n\
             h\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n\
             i\t0\ta1\t1\t42\t4M\t*\t0\t0\tACGT\tIIII\ni\t256\tb\t{}\n",
            tags("-2"), tags("-9"), tags("-5"), tags("-3"), tags("-3"), tags("-1"),
        );
        assert_eq!(run_classes(&sam).unwrap(), "2\t1\n1\t0,2\n1\t\nn\t4\n");
    }

    #[test]
    fn classes_report_unknown_sequences_and_bad_numbers_in_python_order() {
        let known_first = "f\t0\ta1\t1\nf\t256\tzz\t1\n";
        assert!(matches!(run_classes(known_first), Err(Fail::Data { kind: "missing-ref", payload }) if payload == b"zz"));
        // the lower-scoring alignment is never looked up
        let tail = "1\t42\t4M\t*\t0\t0\tA\tI";
        assert_eq!(run_classes(&format!("f\t0\ta1\t{tail}\tAS:i:0\nf\t256\tzz\t{tail}\tAS:i:-1\n")).unwrap(), "1\t1\nn\t1\n");
        // the unknown sequence of the closed fragment comes before the next line's bad flag
        assert!(matches!(run_classes("f\t0\tzz\t1\ng\tbad\ta1\t1\n"), Err(Fail::Data { kind: "missing-ref", .. })));
        let both = format!("f\tbad\ta1\t{tail}\tAS:i:\n");
        assert!(matches!(run_classes(&both), Err(Fail::Data { kind: "int", payload }) if payload == b"\n"));
    }

    #[test]
    fn map_file_round_trips() {
        let mut bytes = Vec::new();
        for (name, rank) in [("x", 7u32), ("", 0), ("long name\n", 3)] {
            bytes.extend((name.len() as u32).to_le_bytes());
            bytes.extend(name.as_bytes());
            bytes.extend(rank.to_le_bytes());
        }
        let map = read_map(&bytes).unwrap();
        assert_eq!(map.len(), 3);
        assert_eq!(map[b"long name\n".as_slice()], 3);
        assert!(read_map(&bytes[..bytes.len() - 1]).is_err());
    }
}
