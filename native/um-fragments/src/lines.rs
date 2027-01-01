//! Text input as Python reads it: UTF-8 (strict) with universal newlines, optionally gzip.

use std::ffi::OsStr;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::os::unix::ffi::OsStrExt;

use flate2::bufread::GzDecoder;

use crate::Fail;

const BUFFER: usize = 1 << 20;

/// gzip members one after the other, with zero padding between and after them allowed, as Python's
/// `gzip` module reads them. An empty file is empty text; a non-empty file must start with a valid
/// gzip member (leading NUL bytes are rejected).
struct Gzip {
    member: Option<GzDecoder<BufReader<File>>>,
    source: Option<BufReader<File>>,
    seen_member: bool,
}

impl Read for Gzip {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            if let Some(member) = self.member.as_mut() {
                let n = member.read(buf)?;
                if n > 0 || buf.is_empty() {
                    return Ok(n);
                }
                self.seen_member = true;
                self.source = self.member.take().map(GzDecoder::into_inner);
            }
            let Some(mut source) = self.source.take() else { return Ok(0) };
            if self.seen_member {
                loop {
                    let chunk = source.fill_buf()?;
                    if chunk.is_empty() {
                        return Ok(0);
                    }
                    let zeros = chunk.iter().take_while(|b| **b == 0).count();
                    let done = zeros < chunk.len();
                    source.consume(zeros);
                    if done {
                        break;
                    }
                }
            } else if source.fill_buf()?.is_empty() {
                return Ok(0);
            }
            self.member = Some(GzDecoder::new(source));
        }
    }
}

/// Open a classifier output the way `io_utils.open_text` does: gzip when the name ends in `.gz`.
pub fn open(path: &OsStr) -> Result<Box<dyn BufRead>, Fail> {
    let file = File::open(path).map_err(|e| Fail::Io(format!("{path:?}: {e}")))?;
    let source = BufReader::with_capacity(BUFFER, file);
    if path.as_bytes().ends_with(b".gz") {
        let gzip = Gzip { member: None, source: Some(source), seen_member: false };
        Ok(Box::new(BufReader::with_capacity(BUFFER, gzip)))
    } else {
        Ok(Box::new(source))
    }
}

fn checked(line: &[u8]) -> Result<&str, Fail> {
    match std::str::from_utf8(line) {
        Ok(text) => Ok(text),
        Err(e) => {
            let bad = &line[e.valid_up_to()..];
            Err(Fail::data("decode", &bad[..bad.len().min(8)]))
        }
    }
}

/// Call `each` with every line as Python's text mode yields it (never empty): `\r\n` and a lone `\r` both end a line and
/// become `\n`, the last line may have no terminator, and bytes that are not UTF-8 are an error.
pub fn for_each_line<R: BufRead>(
    mut reader: R,
    mut each: impl FnMut(&str) -> Result<(), Fail>,
) -> Result<(), Fail> {
    let mut buf = Vec::with_capacity(1 << 16);
    let mut piece = String::new();
    loop {
        let fast_consumed = {
            let chunk = reader.fill_buf()?;
            if chunk.is_empty() {
                return Ok(());
            }
            if let Some(last_nl) = chunk.iter().rposition(|&b| b == b'\n') {
                let whole = &chunk[..=last_nl];
                if !whole.contains(&b'\r') {
                    if let Ok(valid) = std::str::from_utf8(whole) {
                        let bytes = valid.as_bytes();
                        let mut start = 0;
                        while let Some(rel) = bytes[start..].iter().position(|&b| b == b'\n') {
                            let end = start + rel + 1;
                            each(&valid[start..end])?;
                            start = end;
                        }
                        Some(whole.len())
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            }
        };
        if let Some(n) = fast_consumed {
            reader.consume(n);
            continue;
        }
        buf.clear();
        if reader.read_until(b'\n', &mut buf)? == 0 {
            return Ok(());
        }
        if !buf.contains(&b'\r') {
            each(checked(&buf)?)?;
            continue;
        }
        let mut rest = checked(&buf)?;
        while !rest.is_empty() {
            let Some(cr) = rest.find('\r') else {
                each(rest)?;
                break;
            };
            piece.clear();
            piece.push_str(&rest[..cr]);
            piece.push('\n');
            each(&piece)?;
            rest = &rest[cr + 1..];
            rest = rest.strip_prefix('\n').unwrap_or(rest);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lines(text: &[u8]) -> Result<Vec<Vec<u8>>, Fail> {
        let mut out = Vec::new();
        for_each_line(text, |line| {
            out.push(line.as_bytes().to_vec());
            Ok(())
        })?;
        Ok(out)
    }

    #[test]
    fn splits_like_python_universal_newlines() {
        let got = lines(b"a\nb\r\nc\rd\r\r\ne").unwrap();
        let want: Vec<&[u8]> = vec![b"a\n", b"b\n", b"c\n", b"d\n", b"\n", b"e"];
        assert_eq!(got, want);
        assert!(lines(b"").unwrap().is_empty());
        assert_eq!(lines(b"x\r").unwrap(), vec![b"x\n".to_vec()]);
    }

    #[test]
    fn rejects_bytes_that_are_not_utf8() {
        match lines(b"ok\nbad\xff\n") {
            Err(Fail::Data { kind: "decode", payload }) => assert_eq!(payload, b"\xff\n"),
            other => panic!("unexpected {other:?}"),
        }
    }

    #[test]
    fn gzip_rejects_leading_nul_bytes_and_allows_inter_or_trailing_zero_padding() {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;
        use std::time::{SystemTime, UNIX_EPOCH};

        let gz = |plain: &[u8]| -> Vec<u8> {
            let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
            enc.write_all(plain).unwrap();
            enc.finish().unwrap()
        };
        let stamp = SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos();
        let dir = std::env::temp_dir().join(format!("um_lines_test_{}_{}", std::process::id(), stamp));
        std::fs::create_dir_all(&dir).unwrap();
        let read_gz = |name: &str, data: &[u8]| -> Result<Vec<String>, Fail> {
            let p = dir.join(name);
            std::fs::write(&p, data).unwrap();
            let r = open(p.as_os_str())?;
            let mut out = Vec::new();
            for_each_line(r, |line| {
                out.push(line.to_owned());
                Ok(())
            })?;
            Ok(out)
        };

        // 0-byte .gz is empty text (matches Python gzip.open)
        assert!(read_gz("empty.gz", b"").unwrap().is_empty());

        // Multi-member gzip with zero padding between and after members is accepted
        let mut padded = gz(b"a\n");
        padded.extend_from_slice(b"\x00\x00");
        padded.extend_from_slice(&gz(b"b\n"));
        padded.extend_from_slice(b"\x00\x00\x00");
        assert_eq!(read_gz("padded.gz", &padded).unwrap(), vec!["a\n", "b\n"]);

        // Empty gzip member followed by trailing zero padding is accepted
        let mut empty_member = gz(b"");
        empty_member.extend_from_slice(b"\x00\x00");
        assert!(read_gz("empty_member.gz", &empty_member).unwrap().is_empty());

        // Corrupt NUL-only or leading-NUL .gz files MUST fail (never return 0 reads!)
        assert!(read_gz("nul1.gz", b"\x00").is_err());
        assert!(read_gz("nul2.gz", b"\x00\x00").is_err());
        let mut leading_nul = vec![0u8];
        leading_nul.extend_from_slice(&gz(b"a\n"));
        assert!(read_gz("leading_nul.gz", &leading_nul).is_err());
        let mut trailing_garbage = gz(b"a\n");
        trailing_garbage.push(1);
        assert!(read_gz("trailing_garbage.gz", &trailing_garbage).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
