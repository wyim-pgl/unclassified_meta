//! `um-paf cover`: the per-query table behind `classify.parse_paf_cover`.
//!
//! One output line per query, in order of first appearance:
//! `query  target  matches  block  qlen  covered_bp`. target/matches/block/qlen come from the
//! alignment with the most matches (the first one on a tie); covered_bp is the merged length of all
//! query intervals of that query. The identity and cover ratios are divided and rounded in Python
//! from these integers, so the floats are Python's own.

use std::collections::HashMap;
use std::io::Write;

use crate::text::{int, lines, split_tabs, Defer};

struct Best<'a> {
    query: &'a [u8],
    target: &'a [u8],
    matches: i64,
    block: i64,
    qlen: i64,
    intervals: Vec<(i64, i64)>,
}

/// Total length covered by 1-based inclusive intervals of any orientation, overlaps merged
/// (`classify.merged_cover`).
pub fn merged_cover(intervals: &mut [(i64, i64)]) -> i128 {
    for iv in intervals.iter_mut() {
        *iv = (iv.0.min(iv.1), iv.0.max(iv.1));
    }
    intervals.sort_unstable();
    let mut total: i128 = 0;
    let mut current: Option<(i128, i128)> = None;
    for &(s, e) in intervals.iter() {
        let (s, e) = (i128::from(s), i128::from(e));
        match current {
            Some((_, cur_e)) if s <= cur_e + 1 => {
                if let Some(c) = current.as_mut() {
                    c.1 = cur_e.max(e);
                }
            }
            _ => {
                if let Some((cur_s, cur_e)) = current {
                    total += cur_e - cur_s + 1;
                }
                current = Some((s, e));
            }
        }
    }
    if let Some((cur_s, cur_e)) = current {
        total += cur_e - cur_s + 1;
    }
    total
}

pub fn run(data: &[u8], out: &mut Vec<u8>) -> Result<usize, Defer> {
    let mut index: HashMap<&[u8], usize> = HashMap::new();
    let mut table: Vec<Best> = Vec::new();
    let mut f: Vec<&[u8]> = Vec::with_capacity(32);
    for line in lines(data) {
        split_tabs(line, &mut f);
        if f.len() < 12 {
            continue;
        }
        let (qlen, qs, qe) = (int(f[1])?, int(f[2])?, int(f[3])?);
        let (matches, block) = (int(f[9])?, int(f[10])?);
        let start = qs.checked_add(1).ok_or(Defer("query start overflows 64 bits"))?;
        let slot = *index.entry(f[0]).or_insert_with(|| {
            table.push(Best {
                query: f[0],
                target: f[5],
                matches,
                block,
                qlen,
                intervals: Vec::new(),
            });
            table.len() - 1
        });
        let best = &mut table[slot];
        best.intervals.push((start, qe));
        if matches > best.matches {
            (best.target, best.matches, best.block, best.qlen) = (f[5], matches, block, qlen);
        }
    }
    for best in &mut table {
        let covered = merged_cover(&mut best.intervals);
        out.extend_from_slice(best.query);
        out.push(b'\t');
        out.extend_from_slice(best.target);
        // Writing to a Vec cannot fail.
        let _ = writeln!(out, "\t{}\t{}\t{}\t{}", best.matches, best.block, best.qlen, covered);
    }
    Ok(table.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(paf: &str) -> String {
        let mut out = Vec::new();
        run(paf.as_bytes(), &mut out).unwrap();
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn merged_cover_merges_overlaps_and_reverse_intervals() {
        assert_eq!(merged_cover(&mut [(1, 100), (50, 150), (300, 201)]), 250);
        assert_eq!(merged_cover(&mut []), 0);
        // adjacent intervals join; a gap of one base does not
        assert_eq!(merged_cover(&mut [(1, 10), (11, 20)]), 20);
        assert_eq!(merged_cover(&mut [(1, 10), (12, 20)]), 19);
        assert_eq!(merged_cover(&mut [(5, 5), (5, 5)]), 1);
    }

    #[test]
    fn best_target_is_the_first_with_most_matches_and_queries_keep_first_seen_order() {
        let paf = "q2\t1000\t0\t100\t+\tA\t5\t0\t0\t90\t100\t60\n\
                   q1\t500\t0\t50\t+\tB\t5\t0\t0\t40\t50\t60\n\
                   q2\t1000\t50\t200\t+\tC\t5\t0\t0\t90\t150\t60\n\
                   q2\t999\t400\t500\t-\tD\t5\t0\t0\t95\t0\t60\n";
        assert_eq!(table(paf), "q2\tD\t95\t0\t999\t300\nq1\tB\t40\t50\t500\t50\n");
    }

    #[test]
    fn short_lines_are_skipped_and_the_last_line_needs_no_newline() {
        let paf = "q1\t500\t0\t50\t+\tB\t5\t0\t0\t40\t50\n\nq1\t500\t0\t50\t+\tB\t5\t0\t0\t40\t50\t60";
        assert_eq!(table(paf), "q1\tB\t40\t50\t500\t50\n");
        assert_eq!(table(""), "");
    }

    #[test]
    fn unusual_integers_are_deferred() {
        let mut out = Vec::new();
        assert!(run(b"q1\t5_0\t0\t50\t+\tB\t5\t0\t0\t40\t50\t60\n", &mut out).is_err());
        assert!(run(b"q1\t50\t0\t50\t+\tB\t5\t0\t0\t40\tx\t60\n", &mut out).is_err());
    }
}
