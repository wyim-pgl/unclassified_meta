//! um-em: the read-assignment EM of unclassified_meta as a command line helper.
//!
//!   um-em fit      [--threads N] [--input FILE]   expected reads of every block marked fit
//!   um-em impute   [--threads N] [--input FILE]   posterior realizations of every block marked realize
//!   um-em resample [--threads N] [--input FILE]   fit + read bootstrap refits + realizations
//!   um-em --version
//!
//! The job is read from FILE or standard input and the result written to standard output (format in job.rs).
//! The result does not depend on --threads.

mod draw;
mod job;
mod kernel;
mod pool;
mod rng;

use job::{pairs, Job};
use std::io::{Read, Write};

const USAGE: &str = "usage: um-em <fit|impute|resample> [--threads N] [--input FILE]\n       um-em --version";

enum Unit {
    Point(usize),
    Boot(usize),
    Real(usize, usize),
}

fn point(job: &Job, b: usize, workers: usize) -> String {
    let block = &job.blocks[b];
    let fit = kernel::fit_with(&block.classes, &block.counts, &job.params, workers);
    let mut line = format!("point {b} {} {}", fit.iterations, u8::from(fit.converged));
    pairs(&mut line, fit.counts.into_iter());
    line + "\n"
}

/// One bootstrap replicate: one multinomial per universe over the classes of its blocks and its other reads,
/// then the refit (or the resampled classes) of every block.
fn boot(job: &Job, rep: usize) -> String {
    let mut out = String::new();
    for (u, universe) in job.universes.iter().enumerate() {
        let mut items: Vec<u64> = universe.blocks.iter().flat_map(|&b| job.blocks[b].counts.iter().copied()).collect();
        items.push(universe.other);
        let drawn = rng::resample(&mut rng::stream(&job.key, rng::BOOTSTRAP, u as u64, rep as u64), &items);
        let mut from = 0;
        for &b in &universe.blocks {
            let block = &job.blocks[b];
            let counts = &drawn[from..from + block.counts.len()];
            from += block.counts.len();
            if block.fit {
                let fit = kernel::fit(&block.classes, counts, &job.params);
                let mut line = format!("boot {rep} {b} {} {}", fit.iterations, u8::from(fit.converged));
                pairs(&mut line, fit.counts.into_iter());
                out += &line;
            } else {
                let mut line = format!("boot {rep} {b} 0 1");
                pairs(&mut line, counts.iter().enumerate().filter(|x| *x.1 > 0).map(|(k, &c)| (k as u32, c)));
                out += &line;
            }
            out.push('\n');
        }
    }
    out
}

fn run(command: &str, job: &Job, threads: usize) -> String {
    let (fits, boots, reals) = match command {
        "fit" => (true, false, false),
        "impute" => (false, false, true),
        _ => (true, true, true),
    };
    let mut units = Vec::new();
    let mut plans: Vec<Option<draw::Plan>> = job.blocks.iter().map(|_| None).collect();
    for (b, block) in job.blocks.iter().enumerate() {
        if fits && block.fit {
            units.push(Unit::Point(b));
        }
    }
    if boots {
        units.extend((0..job.bootstraps).map(Unit::Boot));
    }
    for (b, block) in job.blocks.iter().enumerate() {
        if reals && block.realize && job.realizations > 0 {
            plans[b] = Some(draw::Plan::new(&block.classes, &block.counts));
            units.extend((0..job.realizations).map(|r| Unit::Real(b, r)));
        }
    }
    // `fit` has one unit per block, so its threads go to the independent groups inside the fit instead
    let (outer, inner) = if command == "fit" { (1, threads) } else { (threads, 1) };
    let lines = pool::run(outer, units.len(), |i| match units[i] {
        Unit::Point(b) => point(job, b, inner),
        Unit::Boot(rep) => boot(job, rep),
        Unit::Real(b, r) => {
            let mut stream = rng::stream(&job.key, rng::REALIZATION, b as u64, r as u64);
            let mut line = format!("real {r} {b}");
            pairs(&mut line, plans[b].as_ref().unwrap().draw(&mut stream, &job.params).into_iter());
            line + "\n"
        }
    });
    let mut out = String::from("um-em 1\n");
    lines.iter().for_each(|l| out += l);
    out + "end\n"
}

fn main_inner() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--version" || a == "-V") {
        println!("um-em {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    let command = args.first().map(String::as_str).unwrap_or("");
    if !["fit", "impute", "resample"].contains(&command) {
        return Err(USAGE.into());
    }
    let (mut threads, mut input) = (1usize, None);
    let mut rest = args[1..].iter();
    while let Some(a) = rest.next() {
        match a.as_str() {
            "--threads" | "-t" => {
                threads = rest.next().and_then(|x| x.parse().ok()).filter(|&n| n >= 1)
                    .ok_or("--threads needs a whole number of at least 1")?;
            }
            "--input" | "-i" => input = Some(rest.next().ok_or("--input needs a file")?.clone()),
            other => return Err(format!("unknown argument {other:?}\n{USAGE}")),
        }
    }
    let mut text = String::new();
    match &input {
        Some(path) => text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?,
        None => {
            std::io::stdin().read_to_string(&mut text).map_err(|e| format!("standard input: {e}"))?;
        }
    }
    let job = job::parse(&text)?;
    let out = run(command, &job, threads);
    let mut stdout = std::io::stdout().lock();
    stdout.write_all(out.as_bytes()).and_then(|_| stdout.flush()).map_err(|e| format!("standard output: {e}"))
}

fn main() {
    if let Err(message) = main_inner() {
        eprintln!("um-em: {message}");
        std::process::exit(2);
    }
}
