//! The command line contract the Python caller relies on: exit status, `--version`, the error line.

use std::io::Write;
use std::process::{Command, Output, Stdio};

const EXE: &str = env!("CARGO_BIN_EXE_um-fragments");

fn run(args: &[&str], stdin: &[u8]) -> Output {
    let mut child = Command::new(EXE)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(stdin).unwrap();
    child.wait_with_output().unwrap()
}

#[test]
fn prints_its_version() {
    let out = run(&["--version"], b"");
    assert!(out.status.success());
    assert_eq!(String::from_utf8(out.stdout).unwrap(), format!("um-fragments {}\n", env!("CARGO_PKG_VERSION")));
}

#[test]
fn counts_primary_fragments_from_standard_input() {
    let out = run(&["sam-primary"], b"r1\t0\tA\t1\r\nr1\t256\tB\t1\r\nr2\t16\tA\t1\n");
    assert!(out.status.success());
    assert_eq!(out.stdout, b"2\t0\tA\nn\t2\n");
}

#[test]
fn reports_a_data_error_with_exit_3_and_a_hex_payload() {
    let out = run(&["sam-primary"], b"r1\tzz\tA\t1\n");
    assert_eq!(out.status.code(), Some(3));
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert_eq!(stderr.lines().last().unwrap(), "UMERR\tint\t7a7a");
    let out = run(&["sam-primary"], b"r1\t0\tA\xff\t1\n");
    assert_eq!(out.status.code(), Some(3));
    assert!(String::from_utf8(out.stderr).unwrap().ends_with("UMERR\tdecode\tff09310a\n"));
}

#[test]
fn reads_plain_and_gzip_classifier_output() {
    let dir = std::env::temp_dir().join(format!("um-fragments-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let plain = dir.join("k.out");
    std::fs::write(&plain, "C\tr1\t2\nU\tr2\t0\n").unwrap();
    let packed = dir.join("k.out.gz");
    let mut gz = flate2::write::GzEncoder::new(std::fs::File::create(&packed).unwrap(), flate2::Compression::fast());
    gz.write_all(b"C\tr1\t2\n").unwrap();
    gz.finish().unwrap();
    // a second member after zero padding, and trailing zeros: Python's gzip module reads through both
    let mut file = std::fs::OpenOptions::new().append(true).open(&packed).unwrap();
    file.write_all(&[0; 5]).unwrap();
    let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
    gz.write_all(b"U\tr2\t0\n").unwrap();
    gz.finish().unwrap().write_all(&[0; 3]).unwrap();
    let empty = dir.join("empty.gz");
    std::fs::write(&empty, "").unwrap();
    for (path, want) in [(&plain, "r2\n\t\n2\t1\t0\t157345927728030140\t11066704078353169626\n"), (&packed, "r2\n\t\n2\t1\t0\t157345927728030140\t11066704078353169626\n"), (&empty, "\t\n0\t0\t0\t0\t0\n")] {
        let out = run(&["kraken2", "--", path.to_str().unwrap()], b"");
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert_eq!(String::from_utf8(out.stdout).unwrap(), want);
    }
    let out = run(&["centrifuge", "--min-score", "5", "--min-hitlen", "2", plain.to_str().unwrap()], b"");
    assert_eq!(out.status.code(), Some(3));
    let missing = run(&["kraken2", dir.join("absent").to_str().unwrap()], b"");
    assert_eq!(missing.status.code(), Some(1));
    assert_eq!(run(&["nonsense"], b"").status.code(), Some(2));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn centrifuge_audit_cli_handles_plain_gzip_fallbacks_and_errors() {
    let dir = std::env::temp_dir().join(format!("um-fragments-audit-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();

    let sample = "\
readID\tseqID\ttaxID\tscore\t2ndBestScore\thitLength\tqueryLength\tnumMatches\n\
r1\tunclassified\t0\t0\t0\t0\t150\t1\n\
r2\tNC_1\t12908\t120\t0\t28\t150\t1\n\
r3\tNC_2\t562\t150\t0\t45\t150\t1\n\
r4\tNC_3\t9606\t90\t0\t22\t150\t1\n\
r5\tNC_4\t10239\t10\t0\t60\t150\t1\n";

    let plain = dir.join("sample.cfr.tsv");
    std::fs::write(&plain, sample).unwrap();

    let packed = dir.join("sample.cfr.tsv.gz");
    let split_at = sample.find("r3\t").unwrap();
    let mut f = std::fs::File::create(&packed).unwrap();
    let mut gz1 = flate2::write::GzEncoder::new(&mut f, flate2::Compression::fast());
    gz1.write_all(&sample.as_bytes()[..split_at]).unwrap();
    gz1.finish().unwrap();
    f.write_all(&[0; 4]).unwrap();
    let mut gz2 = flate2::write::GzEncoder::new(&mut f, flate2::Compression::fast());
    gz2.write_all(&sample.as_bytes()[split_at..]).unwrap();
    gz2.finish().unwrap();

    // total=5, unfiltered_any=4, no_hit=1, classified=2 (r2 fallback, r3 named),
    // named_classified=1, fallback_only=1, below_threshold=2 (r4 hl<25, r5 sc<50),
    // hl_lt25=1 (r4=22), hl_25_29=1 (r2=28), hl_ge30=1 (r3=45; r5 excluded by sc<50), unclassified=3
    let expected = "5\t4\t1\t2\t1\t1\t2\t1\t1\t1\t3\n";
    for path in [&plain, &packed] {
        let out = run(
            &[
                "centrifuge-audit",
                "--min-score",
                "50",
                "--min-hitlen",
                "25",
                "--fallback-taxid",
                " 12908 ",
                "--fallback-taxid",
                "  ",
                "--",
                path.to_str().unwrap(),
            ],
            b"",
        );
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
    }

    let short = dir.join("short.cfr.tsv");
    std::fs::write(&short, "r1\tNC_1\t562\t100\t0\n").unwrap();
    let out = run(&["centrifuge-audit", "--", short.to_str().unwrap()], b"");
    assert_eq!(out.status.code(), Some(3));
    assert!(String::from_utf8(out.stderr).unwrap().contains("UMERR\tcentrifuge-audit-columns\t"));

    let reopened = dir.join("reopened.cfr.tsv");
    std::fs::write(&reopened, "r1\tNC_1\t562\t100\t0\t30\nr2\tNC_1\t562\t100\t0\t30\nr1/2\tNC_2\t562\t100\t0\t30\n")
        .unwrap();
    let out = run(&["centrifuge-audit", "--", reopened.to_str().unwrap()], b"");
    assert_eq!(out.status.code(), Some(3));
    assert_eq!(String::from_utf8(out.stderr).unwrap().lines().last().unwrap(), "UMERR\tcentrifuge-blocks\t7231");

    std::fs::remove_dir_all(&dir).unwrap();
}
