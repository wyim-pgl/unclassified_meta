//! The command line contract the Python callers rely on: trailer, exit status, stderr.

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_um-paf")).args(args).output().expect("um-paf runs")
}

fn paf(name: &str, content: &[u8]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    fs::write(&path, content).unwrap();
    path
}

fn stdout(o: &Output) -> String {
    String::from_utf8(o.stdout.clone()).unwrap()
}

#[test]
fn version_names_the_tool_and_the_package_version() {
    let o = run(&["--version"]);
    assert!(o.status.success());
    assert_eq!(stdout(&o), format!("um-paf {}\n", env!("CARGO_PKG_VERSION")));
}

#[test]
fn usage_errors_exit_2() {
    for args in [&[][..], &["cover"], &["tracks", "x.paf"], &["cover", "a", "b"]] {
        let o = run(args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(o.stdout.is_empty());
        assert!(String::from_utf8_lossy(&o.stderr).starts_with("usage: um-paf"));
    }
}

#[test]
fn cover_table_ends_with_an_ok_trailer_counting_its_rows() {
    let p = paf(
        "cover.paf",
        b"q1\t100\t0\t50\t+\tT\t9\t0\t0\t40\t50\t60\r\nq1\t100\t40\t80\t+\tU\t9\t0\t0\t41\t50\t60\rshort\n",
    );
    let o = run(&["cover", p.to_str().unwrap()]);
    assert!(o.status.success());
    assert_eq!(stdout(&o), "q1\tU\t41\t50\t100\t80\n#um-paf\tok\t1\n");
}

#[test]
fn segments_table_ends_with_an_ok_trailer() {
    let p = paf("seg.paf", b"c\t9\t0\t5\t-\tR\t50\t10\t15\t4\t5\t60\ttp:A:P\tcs:Z::2-ac:1\n");
    let o = run(&["segments", p.to_str().unwrap()]);
    assert!(o.status.success());
    assert_eq!(stdout(&o), "c\t9\t0\t5\t-\tR\t50\t10\t15\t60\t12\tdel\tAC\t\n#um-paf\tok\t1\n");
}

#[test]
fn malformed_cs_exits_65_with_only_the_python_message_on_stderr() {
    let p = paf("bad.paf", b"c\t9\t0\t5\t-\tR\t50\t10\t16\t4\t5\t60\tcs:Z::5\n");
    let o = run(&["segments", p.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(65));
    assert!(o.stdout.is_empty());
    assert_eq!(String::from_utf8_lossy(&o.stderr), "cs string of c on R ends at 15, PAF says 16\n");
}

#[test]
fn inputs_python_must_read_itself_are_deferred_without_a_partial_table() {
    let cases: [(&str, &[u8]); 3] = [
        ("utf8.paf", "q\u{e9}\t100\t0\t50\t+\tT\t9\t0\t0\t40\t50\t60\n".as_bytes()),
        ("int.paf", b"q1\t100\t0\t50\t+\tT\t9\t0\t0\t40\t50\t60\nq2\t1e2\t0\t50\t+\tT\t9\t0\t0\t40\t50\t60\n"),
        ("space.paf", b"q1\t100\t 0\t50\t+\tT\t9\t0\t0\t40\t50\t60\n"),
    ];
    for (name, content) in cases {
        let p = paf(name, content);
        let o = run(&["cover", p.to_str().unwrap()]);
        assert!(o.status.success(), "{name}");
        assert!(stdout(&o).starts_with("#um-paf\tdefer\t"), "{name}: {}", stdout(&o));
        assert_eq!(stdout(&o).lines().count(), 1, "{name}");
    }
    let missing = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("no-such.paf");
    let o = run(&["segments", missing.to_str().unwrap()]);
    assert_eq!(stdout(&o), "#um-paf\tdefer\tthe file cannot be read\n");
}
