//! The text exchanged with the Python caller (`em.py`, "native engine"). Everything going in is whole numbers
//! except the tolerances; floats going out are written with Rust's shortest round-trip formatting, which
//! Python's float() reads back to the same double.
//!
//! Input (one job = one sample):
//!   um-em 1
//!   params <gap_tol> <dual_tol|none> <max_iter> <prior> <sweeps> <expand> <sir_candidates>
//!   key <u64> ...                                  seed words of the random stream (may be empty)
//!   draws <bootstraps> <realizations>
//!   block <targets> <classes> <fit 0|1> <realize 0|1>     then one line per class:
//!   <reads> <target> <target> ...                         targets are 0-based numbers below <targets>
//!   universe <other reads> <block> <block> ...     the reads one bootstrap multinomial is drawn over
//!   end
//! Output:
//!   um-em 1
//!   point <block> <iterations> <converged 0|1> <target>:<reads> ...
//!   boot <replicate> <block> <iterations> <converged 0|1> <target>:<reads> ...      (fit = 1)
//!   boot <replicate> <block> 0 1 <class>:<reads> ...                                (fit = 0: resampled classes)
//!   real <realization> <block> <target>:<reads> ...
//!   end
//! Blocks, replicates, realizations, targets and classes are numbered from 0; entries with no reads are left out
//! of `real` lines and of resampled classes, and `point`/`boot` list every target of a class with reads.

use crate::kernel::{Classes, Params};

pub struct Block {
    pub classes: Classes,
    pub counts: Vec<u64>,
    pub fit: bool,
    pub realize: bool,
}

pub struct Universe {
    pub other: u64,
    pub blocks: Vec<usize>,
}

pub struct Job {
    pub params: Params,
    pub key: Vec<u64>,
    pub bootstraps: usize,
    pub realizations: usize,
    pub blocks: Vec<Block>,
    pub universes: Vec<Universe>,
}

fn num<T: std::str::FromStr>(field: Option<&str>, what: &str, line: usize) -> Result<T, String> {
    let text = field.ok_or_else(|| format!("line {line}: missing {what}"))?;
    text.parse().map_err(|_| format!("line {line}: {what} is not a valid number: {text:?}"))
}

pub fn parse(text: &str) -> Result<Job, String> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l));
    if lines.next().map(|x| x.1.trim()) != Some("um-em 1") {
        return Err("the input does not start with the line 'um-em 1'".into());
    }
    let mut job = Job { params: Params { gap_tol: 0.0, dual_tol: None, max_iter: 0, prior: 0.0, sweeps: 0, expand: 0, sir: 0 },
                        key: Vec::new(), bootstraps: 0, realizations: 0, blocks: Vec::new(), universes: Vec::new() };
    let (mut have_params, mut ended) = (false, false);
    while let Some((at, line)) = lines.next() {
        let mut f = line.split_ascii_whitespace();
        match f.next() {
            None => continue,
            Some("params") => {
                job.params.gap_tol = num(f.next(), "gap_tol", at)?;
                job.params.dual_tol = match f.next() {
                    Some("none") => None,
                    other => Some(num(other, "dual_tol", at)?),
                };
                job.params.max_iter = num(f.next(), "max_iter", at)?;
                job.params.prior = num(f.next(), "prior", at)?;
                job.params.sweeps = num(f.next(), "sweeps", at)?;
                job.params.expand = num(f.next(), "expand", at)?;
                job.params.sir = num(f.next(), "sir_candidates", at)?;
                let p = &job.params;
                if !(p.gap_tol.is_finite() && p.prior > 0.0 && p.prior.is_finite() && p.sir > 0)
                    || p.dual_tol.is_some_and(|d| !d.is_finite()) {
                    return Err(format!("line {at}: tolerances must be finite, the prior positive and sir_candidates at least 1"));
                }
                have_params = true;
            }
            Some("key") => {
                job.key = f.map(|x| num(Some(x), "key word", at)).collect::<Result<_, _>>()?;
            }
            Some("draws") => {
                job.bootstraps = num(f.next(), "bootstraps", at)?;
                job.realizations = num(f.next(), "realizations", at)?;
            }
            Some("block") => {
                let targets: usize = num(f.next(), "targets", at)?;
                let count: usize = num(f.next(), "classes", at)?;
                let fit = num::<u8>(f.next(), "fit flag", at)? != 0;
                let realize = num::<u8>(f.next(), "realize flag", at)? != 0;
                let mut b = Block { classes: Classes { targets, start: vec![0], tgt: Vec::new() }, counts: Vec::new(), fit, realize };
                for _ in 0..count {
                    let (at, line) = lines.next().ok_or_else(|| format!("line {at}: the block ends before its {count} classes"))?;
                    let mut f = line.split_ascii_whitespace();
                    b.counts.push(num(f.next(), "reads", at)?);
                    let from = b.classes.tgt.len();
                    for x in f {
                        let t: u32 = num(Some(x), "target", at)?;
                        if t as usize >= targets {
                            return Err(format!("line {at}: target {t} is not below {targets}"));
                        }
                        if b.classes.tgt[from..].contains(&t) {
                            return Err(format!("line {at}: target {t} is listed twice in one class"));
                        }
                        b.classes.tgt.push(t);
                    }
                    if b.classes.tgt.len() == from {
                        return Err(format!("line {at}: a class needs at least one target"));
                    }
                    b.classes.start.push(b.classes.tgt.len());
                }
                job.blocks.push(b);
            }
            Some("universe") => {
                let other = num(f.next(), "other reads", at)?;
                let blocks: Vec<usize> = f.map(|x| num(Some(x), "block", at)).collect::<Result<_, _>>()?;
                if let Some(b) = blocks.iter().find(|&&b| b >= job.blocks.len()) {
                    return Err(format!("line {at}: block {b} is not defined above"));
                }
                job.universes.push(Universe { other, blocks });
            }
            Some("end") => {
                ended = true;
                break;
            }
            Some(other) => return Err(format!("line {at}: unknown record {other:?}")),
        }
    }
    if !ended {
        return Err("the input has no 'end' line (truncated?)".into());
    }
    if !have_params {
        return Err("the input has no 'params' line".into());
    }
    let mut used = vec![0usize; job.blocks.len()];
    job.universes.iter().flat_map(|u| &u.blocks).for_each(|&b| used[b] += 1);
    if used.iter().any(|&n| n > 1) {
        return Err("a block is listed in more than one universe".into());
    }
    let mut totals = Vec::with_capacity(job.blocks.len());
    for (i, b) in job.blocks.iter().enumerate() {
        match b.counts.iter().try_fold(0u64, |a, &c| a.checked_add(c)) {
            Some(t) if t < 1 << 53 => totals.push(t),
            _ => return Err(format!("block {i}: more than 2^53 reads")),
        }
    }
    for (i, u) in job.universes.iter().enumerate() {
        let total = u.blocks.iter().try_fold(u.other, |a, &b| a.checked_add(totals[b]));
        if total.is_none_or(|t| t >= 1 << 53) {
            return Err(format!("universe {i}: more than 2^53 reads"));
        }
    }
    Ok(job)
}

pub fn pairs<V: std::fmt::Display>(line: &mut String, items: impl Iterator<Item = (u32, V)>) {
    use std::fmt::Write;
    for (i, v) in items {
        write!(line, " {i}:{v}").unwrap();
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_universe_over_2_pow_53_reads_is_refused() {
        let job = |other: u64| format!("um-em 1\nparams 0.5 none 10 0.5 1 16 4\nkey\ndraws 1 0\n\
                                        block 1 1 1 0\n{} 0\nuniverse {other} 0\nend\n", 1u64 << 52);
        assert!(super::parse(&job(1 << 51)).is_ok());
        let err = super::parse(&job(1 << 52)).err().expect("2^53 reads must be refused");
        assert!(err.contains("universe 0"), "{err}");
        assert!(super::parse(&job(u64::MAX)).is_err());
    }
}
