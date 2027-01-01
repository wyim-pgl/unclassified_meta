//! um-paf: minimap2 PAF tables for unclassified_meta.
//!
//! The Python code in `classify.py` and `strains.py` is the reference; this program answers the
//! same questions on inputs where a byte-level reading provably matches Python's, and says `defer`
//! for anything else (non-ASCII bytes, unusual integer spellings, an unreadable file), so Python
//! reads those files itself and its own values and errors stand.
//!
//! Output: the table, then one trailer line `#um-paf<TAB>ok<TAB><rows>`; or only
//! `#um-paf<TAB>defer<TAB><reason>`. Exit status: 0 for both; 65 for malformed input, with exactly
//! the message of Python's ValueError on stderr; 2 for a usage error; 1 for anything else.

mod cover;
mod segments;
mod text;

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use segments::Stop;

const USAGE: &str = "\
usage: um-paf cover <alignments.paf>      per query: target, matches, block, qlen, covered bp
       um-paf segments <alignments.paf>   per alignment of a `minimap2 -c --cs` PAF: its differences
       um-paf --version";

/// sysexits.h EX_DATAERR: the input is malformed.
const DATA_ERROR: u8 = 65;

fn table(mode: &str, path: &Path, out: &mut Vec<u8>) -> Result<usize, Stop> {
    let Ok(data) = std::fs::read(path) else {
        return Err(Stop::Defer(text::Defer("the file cannot be read")));
    };
    if !data.is_ascii() {
        return Err(Stop::Defer(text::Defer("the file has non-ASCII bytes")));
    }
    match mode {
        "cover" => Ok(cover::run(&data, out)?),
        _ => segments::run(&data, out),
    }
}

fn emit(bytes: &[u8]) -> ExitCode {
    let mut stdout = std::io::stdout().lock();
    match stdout.write_all(bytes).and_then(|()| stdout.flush()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("um-paf: cannot write the table: {e}");
            ExitCode::FAILURE
        }
    }
}

fn main() -> ExitCode {
    // The path is taken as the operating system gives it: a path need not be UTF-8.
    let raw: Vec<std::ffi::OsString> = std::env::args_os().skip(1).collect();
    let path = if raw.len() == 2 { Some(Path::new(&raw[1])) } else { None };
    let words: Vec<&str> = raw.iter().take(1).filter_map(|a| a.to_str()).collect();
    match (words.first().copied(), path) {
        (Some("--version" | "-V"), None) if raw.len() == 1 => {
            println!("um-paf {}", env!("CARGO_PKG_VERSION"));
            ExitCode::SUCCESS
        }
        (Some("--help" | "-h"), None) if raw.len() == 1 => {
            println!("{USAGE}");
            ExitCode::SUCCESS
        }
        (Some(mode @ ("cover" | "segments")), Some(path)) => {
            let mut out = Vec::new();
            match table(mode, path, &mut out) {
                Ok(rows) => {
                    out.extend_from_slice(format!("#um-paf\tok\t{rows}\n").as_bytes());
                    emit(&out)
                }
                Err(Stop::Defer(why)) => emit(format!("#um-paf\tdefer\t{}\n", why.0).as_bytes()),
                Err(Stop::Invalid(message)) => {
                    eprintln!("{message}");
                    ExitCode::from(DATA_ERROR)
                }
            }
        }
        _ => {
            eprintln!("{USAGE}");
            ExitCode::from(2)
        }
    }
}
