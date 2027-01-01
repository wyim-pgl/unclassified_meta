//! Line and integer reading that accepts exactly the inputs on which Python's text-mode file
//! iteration and `int()` agree with a plain byte-level reading. Everything else is deferred.

/// Why the helper hands a file back to the Python implementation instead of answering.
#[derive(Debug, PartialEq, Eq)]
pub struct Defer(pub &'static str);

/// Lines as Python's universal-newline text mode yields them (`\n`, `\r\n` and a lone `\r` all end a
/// line), without the line terminator.
pub struct Lines<'a> {
    rest: &'a [u8],
    plain: bool,
}

pub fn lines(data: &[u8]) -> Lines<'_> {
    Lines {
        rest: data,
        plain: !data.contains(&b'\r'),
    }
}

impl<'a> Iterator for Lines<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<&'a [u8]> {
        if self.rest.is_empty() {
            return None;
        }
        let rest = self.rest;
        let end = if self.plain {
            rest.iter().position(|&b| b == b'\n')
        } else {
            rest.iter().position(|&b| b == b'\n' || b == b'\r')
        };
        match end {
            None => {
                self.rest = &[];
                Some(rest)
            }
            Some(i) => {
                let crlf = rest[i] == b'\r' && rest.get(i + 1) == Some(&b'\n');
                self.rest = &rest[i + 1 + usize::from(crlf)..];
                Some(&rest[..i])
            }
        }
    }
}

/// The tab-separated fields of a line, appended to `out` (cleared first).
pub fn split_tabs<'a>(line: &'a [u8], out: &mut Vec<&'a [u8]>) {
    out.clear();
    out.extend(line.split(|&b| b == b'\t'));
}

/// A decimal integer written the plain way: an optional sign and ASCII digits, within i64.
/// Python's `int()` also takes surrounding whitespace, underscores and any size, and raises a
/// ValueError quoting the text otherwise; those cases are deferred so Python decides them.
pub fn int(field: &[u8]) -> Result<i64, Defer> {
    const WHY: Defer = Defer("an integer field is not a plain 64-bit decimal");
    let (negative, digits) = match field.first() {
        Some(b'-') => (true, &field[1..]),
        Some(b'+') => (false, &field[1..]),
        _ => (false, field),
    };
    if digits.is_empty() {
        return Err(WHY);
    }
    let mut value: i64 = 0;
    for &b in digits {
        if !b.is_ascii_digit() {
            return Err(WHY);
        }
        value = value
            .checked_mul(10)
            .and_then(|v| v.checked_add(i64::from(b - b'0')))
            .ok_or(WHY)?;
    }
    Ok(if negative { -value } else { value })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all(data: &[u8]) -> Vec<&[u8]> {
        lines(data).collect()
    }

    #[test]
    fn lines_end_at_every_universal_newline() {
        assert_eq!(all(b"a\nb\r\nc\rd"), [&b"a"[..], b"b", b"c", b"d"]);
        assert_eq!(all(b"a\n\nb\n"), [&b"a"[..], b"", b"b"]);
        assert_eq!(all(b"a\r\r\nb\r"), [&b"a"[..], b"", b"b"]);
        assert!(all(b"").is_empty());
    }

    #[test]
    fn plain_integers_are_read() {
        assert_eq!(int(b"0"), Ok(0));
        assert_eq!(int(b"007"), Ok(7));
        assert_eq!(int(b"+12"), Ok(12));
        assert_eq!(int(b"-12"), Ok(-12));
        assert_eq!(int(b"9223372036854775807"), Ok(i64::MAX));
    }

    #[test]
    fn integers_python_reads_differently_or_refuses_are_deferred() {
        for bad in [&b""[..], b"-", b"+", b" 5", b"5 ", b"1_0", b"1.0", b"x", b"9223372036854775808", b"5\n"] {
            assert!(int(bad).is_err(), "{:?}", String::from_utf8_lossy(bad));
        }
    }
}
