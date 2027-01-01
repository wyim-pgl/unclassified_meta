//! `um-paf segments`: the alignments behind `strains.parse_paf` / `strains.parse_cs`.
//!
//! One output line per kept alignment, in file order:
//! `contig qlen qstart qend strand ref rlen rstart rend mapq pos kind ref alt` (tab-separated). The
//! last four columns describe the differences as parallel comma-separated lists, one item per
//! difference in cs order: pos 0-based on the reference, kind snv | ins | del, the reference bases
//! and the query bases in upper case (empty for an insertion's ref and a deletion's alt). All four
//! are empty for an alignment without differences. Python builds its Segment and Diff records from
//! these columns without reading the cs string again.

use std::io::Write;

use crate::text::{int, lines, split_tabs, Defer};

/// What stops the table: a file Python must read itself, or malformed input with the message of the
/// ValueError Python raises for it.
#[derive(Debug, PartialEq, Eq)]
pub enum Stop {
    Defer(Defer),
    Invalid(String),
}

impl From<Defer> for Stop {
    fn from(d: Defer) -> Self {
        Stop::Defer(d)
    }
}

/// One token of a minimap2 short cs string, as matched by the Python pattern
/// `:\d+|\*[a-z][a-z]|[+\-][a-z]+|=[A-Za-z]+|~[a-z]{2}\d+[a-z]{2}`.
#[derive(Debug, PartialEq, Eq)]
enum Token<'a> {
    Match(&'a [u8]),
    Same(usize),
    Substitution(u8, u8),
    Insertion(&'a [u8]),
    Deletion(&'a [u8]),
    Intron(&'a [u8]),
}

fn run_of(bytes: &[u8], from: usize, keep: impl Fn(&u8) -> bool) -> usize {
    bytes[from..].iter().take_while(|b| keep(b)).count()
}

/// The tokens of `cs`, or None when some part of it is not a token.
fn tokens(cs: &[u8]) -> Option<Vec<Token<'_>>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < cs.len() {
        let next = match cs[i] {
            b':' => {
                let n = run_of(cs, i + 1, u8::is_ascii_digit);
                out.push(Token::Match(&cs[i + 1..i + 1 + n]));
                (n > 0).then_some(i + 1 + n)
            }
            b'*' => {
                let n = run_of(cs, i + 1, u8::is_ascii_lowercase);
                if n >= 2 {
                    out.push(Token::Substitution(cs[i + 1], cs[i + 2]));
                }
                (n >= 2).then_some(i + 3)
            }
            b'+' | b'-' => {
                let n = run_of(cs, i + 1, u8::is_ascii_lowercase);
                let bases = &cs[i + 1..i + 1 + n];
                out.push(if cs[i] == b'+' { Token::Insertion(bases) } else { Token::Deletion(bases) });
                (n > 0).then_some(i + 1 + n)
            }
            b'=' => {
                let n = run_of(cs, i + 1, u8::is_ascii_alphabetic);
                out.push(Token::Same(n));
                (n > 0).then_some(i + 1 + n)
            }
            b'~' => {
                let donor = run_of(cs, i + 1, u8::is_ascii_lowercase);
                let digits = if donor >= 2 { run_of(cs, i + 3, u8::is_ascii_digit) } else { 0 };
                let acceptor = if digits > 0 { run_of(cs, i + 3 + digits, u8::is_ascii_lowercase) } else { 0 };
                let end = i + 5 + digits;
                // exactly two donor letters must precede the digits, and two acceptor letters follow
                if donor == 2 && digits > 0 && acceptor >= 2 {
                    out.push(Token::Intron(&cs[i..end]));
                    Some(end)
                } else {
                    None
                }
            }
            _ => None,
        };
        i = next?;
    }
    Some(out)
}

fn step(pos: i64, by: i64) -> Result<i64, Defer> {
    pos.checked_add(by).ok_or(Defer("a reference position overflows 64 bits"))
}

fn length(n: usize) -> Result<i64, Defer> {
    i64::try_from(n).map_err(|_| Defer("a cs token is longer than 64 bits can count"))
}

/// The differences of one alignment as four parallel comma-separated lists.
#[derive(Default)]
struct Diffs {
    pos: Vec<u8>,
    kind: Vec<u8>,
    reference: Vec<u8>,
    query: Vec<u8>,
}

impl Diffs {
    fn clear(&mut self) {
        for column in [&mut self.pos, &mut self.kind, &mut self.reference, &mut self.query] {
            column.clear();
        }
    }

    fn push(&mut self, pos: i64, kind: &str, reference: &[u8], query: &[u8]) {
        if !self.kind.is_empty() {
            for column in [&mut self.pos, &mut self.kind, &mut self.reference, &mut self.query] {
                column.push(b',');
            }
        }
        // Writing to a Vec cannot fail.
        let _ = write!(self.pos, "{pos}");
        self.kind.extend_from_slice(kind.as_bytes());
        self.reference.extend(reference.iter().map(u8::to_ascii_uppercase));
        self.query.extend(query.iter().map(u8::to_ascii_uppercase));
    }

    fn write(&self, out: &mut Vec<u8>) {
        for column in [&self.pos, &self.kind, &self.reference, &self.query] {
            out.push(b'\t');
            out.extend_from_slice(column);
        }
    }
}

/// `strains.parse_cs`: appends the differences of `cs` to `diffs` and returns the reference end.
fn parse_cs(cs: &[u8], tstart: i64, diffs: &mut Diffs) -> Result<i64, Stop> {
    let Some(toks) = tokens(cs) else {
        // Python reports the first 60 characters; the input is ASCII, so characters are bytes.
        let shown = String::from_utf8_lossy(&cs[..cs.len().min(60)]);
        return Err(Stop::Invalid(format!(
            "unreadable cs string (not minimap2 --cs short form): {shown}"
        )));
    };
    let mut pos = tstart;
    for tok in toks {
        match tok {
            Token::Match(digits) => pos = step(pos, int(digits)?)?,
            Token::Same(n) => pos = step(pos, length(n)?)?,
            Token::Substitution(r, a) => {
                diffs.push(pos, "snv", &[r], &[a]);
                pos = step(pos, 1)?;
            }
            Token::Insertion(bases) => {
                diffs.push(pos, "ins", b"", bases);
            }
            Token::Deletion(bases) => {
                diffs.push(pos, "del", bases, b"");
                pos = step(pos, length(bases.len())?)?;
            }
            Token::Intron(t) => {
                return Err(Stop::Invalid(format!(
                    "spliced alignment in a cs string ({}); contigs are aligned with -x asm20",
                    String::from_utf8_lossy(t)
                )));
            }
        }
    }
    Ok(pos)
}

/// Python's `{t[:2]: t[5:] for t in fields}`: the value of the last field whose first two
/// characters are `key` (a field shorter than five characters has an empty value).
fn tag<'a>(fields: &[&'a [u8]], key: &[u8]) -> Option<&'a [u8]> {
    fields
        .iter()
        .rev()
        .find(|t| &t[..t.len().min(2)] == key)
        .map(|t| &t[t.len().min(5)..])
}

pub fn run(data: &[u8], out: &mut Vec<u8>) -> Result<usize, Stop> {
    let mut f: Vec<&[u8]> = Vec::with_capacity(32);
    let mut diffs = Diffs::default();
    let mut kept = 0;
    for line in lines(data) {
        split_tabs(line, &mut f);
        if f.len() < 12 {
            continue;
        }
        let tags = &f[12..];
        if tag(tags, b"tp") == Some(b"S") {
            continue;
        }
        let Some(cs) = tag(tags, b"cs") else {
            return Err(Stop::Invalid(
                "PAF line without a cs tag: align with minimap2 -c --cs".to_string(),
            ));
        };
        let rstart = int(f[7])?;
        diffs.clear();
        let rend = parse_cs(cs, rstart, &mut diffs)?;
        if rend != int(f[8])? {
            return Err(Stop::Invalid(format!(
                "cs string of {} on {} ends at {}, PAF says {}",
                String::from_utf8_lossy(f[0]),
                String::from_utf8_lossy(f[5]),
                rend,
                String::from_utf8_lossy(f[8])
            )));
        }
        let (qlen, qstart, qend) = (int(f[1])?, int(f[2])?, int(f[3])?);
        let (rlen, mapq) = (int(f[6])?, int(f[11])?);
        out.extend_from_slice(f[0]);
        // Writing to a Vec cannot fail.
        let _ = write!(out, "\t{qlen}\t{qstart}\t{qend}\t");
        out.extend_from_slice(f[4]);
        out.push(b'\t');
        out.extend_from_slice(f[5]);
        let _ = write!(out, "\t{rlen}\t{rstart}\t{rend}\t{mapq}");
        diffs.write(out);
        out.push(b'\n');
        kept += 1;
    }
    Ok(kept)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cs(text: &str, tstart: i64) -> Result<(String, i64), Stop> {
        let mut diffs = Diffs::default();
        let end = parse_cs(text.as_bytes(), tstart, &mut diffs)?;
        let mut columns = Vec::new();
        diffs.write(&mut columns);
        Ok((String::from_utf8(columns).unwrap(), end))
    }

    fn invalid(message: &str) -> Stop {
        Stop::Invalid(message.to_string())
    }

    #[test]
    fn cs_string_gives_reference_positions_of_snvs_and_indels() {
        let (diffs, end) = cs(":10*ag:5+tt:3-ccc:2", 100).unwrap();
        assert_eq!(end, 100 + 10 + 1 + 5 + 3 + 3 + 2);
        assert_eq!(diffs, "\t110,116,119\tsnv,ins,del\tA,,CCC\tG,TT,");
    }

    #[test]
    fn long_form_match_runs_advance_the_reference() {
        assert_eq!(cs("=ACGTn*ag=TT", 0).unwrap(), ("\t5\tsnv\tA\tG".to_string(), 8));
        assert_eq!(cs("", 7).unwrap(), ("\t\t\t\t".to_string(), 7));
    }

    #[test]
    fn unreadable_cs_string_is_refused_with_its_first_60_characters() {
        assert_eq!(
            cs(":10?x", 0),
            Err(invalid("unreadable cs string (not minimap2 --cs short form): :10?x"))
        );
        let long = format!("{}!", ":1".repeat(40));
        assert_eq!(
            cs(&long, 0),
            Err(invalid(&format!(
                "unreadable cs string (not minimap2 --cs short form): {}",
                ":1".repeat(30)
            )))
        );
        for bad in [":", "*a", "*aG", "+", "-A", "=", "=1", "~gt12a", "~g12ag", "~gta12ag", "~gtag", "x"] {
            assert!(matches!(cs(bad, 0), Err(Stop::Invalid(m)) if m.starts_with("unreadable")), "{bad}");
        }
    }

    #[test]
    fn spliced_alignment_is_refused_after_the_whole_string_is_read() {
        assert_eq!(
            cs(":5~gt120ag:5", 0),
            Err(invalid("spliced alignment in a cs string (~gt120ag); contigs are aligned with -x asm20"))
        );
        // an unreadable part anywhere wins over the intron, as in Python
        assert!(matches!(cs(":5~gt120ag:5?", 0), Err(Stop::Invalid(m)) if m.starts_with("unreadable")));
        // letters after the acceptor are not part of the intron token
        assert!(matches!(cs("~gt120agc", 0), Err(Stop::Invalid(m)) if m.starts_with("unreadable")));
    }

    #[test]
    fn substitution_takes_two_letters_and_leaves_the_rest_unreadable() {
        assert!(matches!(cs("*agc", 0), Err(Stop::Invalid(m)) if m.starts_with("unreadable")));
        assert_eq!(cs("*ag*ct", 3).unwrap(), ("\t3,4\tsnv,snv\tA,C\tG,T".to_string(), 5));
    }

    #[test]
    fn huge_match_runs_are_deferred() {
        assert!(matches!(cs(":99999999999999999999", 0), Err(Stop::Defer(_))));
        assert!(matches!(cs(":9223372036854775807", 1), Err(Stop::Defer(_))));
    }

    fn table(paf: &str) -> Result<String, Stop> {
        let mut out = Vec::new();
        run(paf.as_bytes(), &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    #[test]
    fn secondary_alignments_are_skipped_and_cs_end_is_checked() {
        let paf = "c1\t500\t0\t100\t+\tR\t1000\t200\t300\t99\t100\t60\ttp:A:P\tcs:Z::50*ac:49\n\
                   c1\t500\t0\t100\t+\tR2\t1000\t200\t300\t99\t100\t0\ttp:A:S\n";
        assert_eq!(table(paf).unwrap(), "c1\t500\t0\t100\t+\tR\t1000\t200\t300\t60\t250\tsnv\tA\tC\n");
        assert_eq!(
            table("c1\t500\t0\t100\t+\tR\t1000\t200\t301\t99\t100\t60\ttp:A:P\tcs:Z::100\n"),
            Err(invalid("cs string of c1 on R ends at 300, PAF says 301"))
        );
    }

    #[test]
    fn missing_cs_tag_is_refused_and_the_last_duplicate_tag_wins() {
        assert_eq!(
            table("c1\t500\t0\t100\t+\tR\t1000\t200\t300\t99\t100\t60\ttp:A:P\n"),
            Err(invalid("PAF line without a cs tag: align with minimap2 -c --cs"))
        );
        let paf = "c1\t5\t0\t1\t+\tR\t9\t2\t4\t1\t1\t60\tcs:Z::9\ttp:A:S\ttp:A:P\tcs:Z::2\n";
        assert_eq!(table(paf).unwrap(), "c1\t5\t0\t1\t+\tR\t9\t2\t4\t60\t\t\t\t\n");
        // a field of only "cs" is a cs tag with an empty value
        assert_eq!(table("c1\t5\t0\t1\t+\tR\t9\t2\t2\t1\t1\t60\tcs\n").unwrap(), "c1\t5\t0\t1\t+\tR\t9\t2\t2\t60\t\t\t\t\n");
    }

    #[test]
    fn short_lines_are_skipped() {
        assert_eq!(table("c1\t500\t0\t100\t+\tR\t1000\t200\t300\t99\t100\n\n").unwrap(), "");
    }
}
