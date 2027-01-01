//! `um-fragments`: the per-read text parsers of unclassified_meta.
//!
//! Every subcommand repeats one Python function line for line (see README.md); the Python code stays the
//! reference. Exit status: 0 success, 1 I/O failure, 2 usage, 3 a data error the Python side re-raises.

mod audit;
mod control;
mod lines;
mod pytext;
mod reads;
mod sam;

use std::collections::HashSet;
use std::ffi::OsString;
use std::fmt::Write as _;
use std::io::{self, BufWriter, Write};
use std::process::ExitCode;

const USAGE: &str = "usage:
  um-fragments sam-primary                 < SAM   fragments per reference (mate 1 first, then mate 2)
  um-fragments sam-classes --map FILE      < SAM   fragments per class of best-scoring features
  um-fragments kraken2 [--] FILE[.gz]              unclassified read IDs of Kraken2 per-read output
  um-fragments centrifuge [--min-score N] [--min-hitlen N] [--] FILE[.gz]
  um-fragments centrifuge-audit [--min-score N] [--min-hitlen N] [--fallback-taxid ID]... [--] FILE[.gz]
  um-fragments control-grid --scores N,N.. --hitlens N,N.. [--prefix P] [--all-control] [--] FILE[.gz]
  um-fragments --version";

/// Why a run stopped.
#[derive(Debug)]
pub enum Fail {
    /// The input is not acceptable: a kind the Python caller knows and the text it needs for the message.
    Data { kind: &'static str, payload: Vec<u8> },
    /// Reading or writing failed.
    Io(String),
    /// The command line is wrong.
    Usage(String),
}

impl Fail {
    pub fn data(kind: &'static str, payload: &[u8]) -> Self {
        Fail::Data { kind, payload: payload.to_vec() }
    }
}

impl From<io::Error> for Fail {
    fn from(e: io::Error) -> Self {
        Fail::Io(e.to_string())
    }
}

fn value(args: &mut impl Iterator<Item = OsString>, flag: &str) -> Result<OsString, Fail> {
    args.next().ok_or_else(|| Fail::Usage(format!("{flag} needs a value")))
}

fn integer(text: OsString, flag: &str) -> Result<i64, Fail> {
    text.to_str()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| Fail::Usage(format!("{flag} needs an integer, not {text:?}")))
}

/// A strictly increasing comma-separated list of integers (the Python caller sends sorted distinct values).
fn grid(text: OsString, flag: &str) -> Result<Vec<i128>, Fail> {
    let values = text
        .to_str()
        .and_then(|s| s.split(',').map(|v| v.parse::<i64>().ok().map(i128::from)).collect::<Option<Vec<_>>>())
        .ok_or_else(|| Fail::Usage(format!("{flag} needs comma-separated integers, not {text:?}")))?;
    if values.windows(2).any(|w| w[0] >= w[1]) {
        return Err(Fail::Usage(format!("{flag} must be strictly increasing")));
    }
    Ok(values)
}

fn run(mut args: impl Iterator<Item = OsString>) -> Result<(), Fail> {
    let command = args.next().ok_or_else(|| Fail::Usage("no command".into()))?;
    let command = command.to_string_lossy().into_owned();
    if command == "--version" || command == "-V" {
        println!("um-fragments {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if command == "--help" || command == "-h" {
        println!("{USAGE}");
        return Ok(());
    }
    let (mut map, mut path, mut min_score, mut min_hitlen) = (None, None, 0i64, 0i64);
    let mut fallback_taxids: HashSet<Vec<u8>> = HashSet::new();
    let (mut scores, mut hitlens, mut prefix, mut all_control) = (None, None, None, false);
    let mut options = true;
    while let Some(arg) = args.next() {
        match arg.to_str() {
            Some("--") if options => options = false,
            Some("--map") if options => map = Some(value(&mut args, "--map")?),
            Some("--min-score") if options => min_score = integer(value(&mut args, "--min-score")?, "--min-score")?,
            Some("--min-hitlen") if options => {
                min_hitlen = integer(value(&mut args, "--min-hitlen")?, "--min-hitlen")?
            }
            Some("--scores") if options => scores = Some(grid(value(&mut args, "--scores")?, "--scores")?),
            Some("--hitlens") if options => hitlens = Some(grid(value(&mut args, "--hitlens")?, "--hitlens")?),
            Some("--prefix") if options => {
                let raw = value(&mut args, "--prefix")?;
                prefix = Some(raw.into_string().map_err(|r| Fail::Usage(format!("--prefix needs UTF-8, not {r:?}")))?)
            }
            Some("--all-control") if options => all_control = true,
            Some("--fallback-taxid") if options => {
                let raw = value(&mut args, "--fallback-taxid")?;
                let text = raw
                    .to_str()
                    .ok_or_else(|| Fail::Usage(format!("--fallback-taxid needs UTF-8, not {raw:?}")))?;
                let trimmed = pytext::strip(text.as_bytes());
                if !trimmed.is_empty() {
                    fallback_taxids.insert(trimmed.to_vec());
                }
            }
            Some(s) if options && s.starts_with("--") => return Err(Fail::Usage(format!("unknown option {s}"))),
            _ if path.is_none() => path = Some(arg),
            _ => return Err(Fail::Usage(format!("unexpected argument {arg:?}"))),
        }
    }
    let stdout = io::stdout();
    let mut out = BufWriter::with_capacity(1 << 20, stdout.lock());
    let need_path = || path.clone().ok_or_else(|| Fail::Usage(format!("{command} needs an input file")));
    match command.as_str() {
        "sam-primary" | "sam-classes" if path.is_some() => {
            return Err(Fail::Usage(format!("{command} reads SAM from standard input")));
        }
        "sam-primary" => sam::primary(io::BufReader::with_capacity(1 << 20, io::stdin().lock()), &mut out)?,
        "sam-classes" => {
            let map = map.ok_or_else(|| Fail::Usage("sam-classes needs --map FILE".into()))?;
            let map = sam::read_map(&std::fs::read(&map).map_err(|e| Fail::Io(format!("{map:?}: {e}")))?)?;
            sam::classes(io::BufReader::with_capacity(1 << 20, io::stdin().lock()), &map, &mut out)?
        }
        "kraken2" => reads::kraken2(lines::open(&need_path()?)?, &mut out)?,
        "centrifuge" => reads::centrifuge(lines::open(&need_path()?)?, min_score, min_hitlen, &mut out)?,
        "centrifuge-audit" => {
            audit::centrifuge_audit(&need_path()?, min_score, min_hitlen, &fallback_taxids, &mut out)?
        }
        "control-grid" => {
            let (Some(scores), Some(hitlens)) = (scores, hitlens) else {
                return Err(Fail::Usage("control-grid needs --scores and --hitlens".into()));
            };
            let split = control::Split { prefix: prefix.as_deref().map(str::as_bytes), all_control };
            control::control_grid(&need_path()?, &scores, &hitlens, &split, &mut out)?
        }
        other => return Err(Fail::Usage(format!("unknown command {other}"))),
    }
    out.flush()?;
    Ok(())
}

fn main() -> ExitCode {
    match run(std::env::args_os().skip(1)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(Fail::Usage(message)) => {
            eprintln!("um-fragments: {message}\n{USAGE}");
            ExitCode::from(2)
        }
        Err(Fail::Io(message)) => {
            eprintln!("um-fragments: {message}");
            ExitCode::from(1)
        }
        Err(Fail::Data { kind, payload }) => {
            // The last line is for the Python caller, which builds the same exception as its own parser.
            let mut hex = String::with_capacity(payload.len() * 2);
            for byte in &payload {
                let _ = write!(hex, "{byte:02x}");
            }
            eprintln!("um-fragments: input rejected ({kind}): {:?}", String::from_utf8_lossy(&payload));
            eprintln!("UMERR\t{kind}\t{hex}");
            ExitCode::from(3)
        }
    }
}
