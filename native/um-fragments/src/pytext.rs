//! The pieces of Python's `str` and number parsing that the parsers rely on.

use crate::Fail;

/// `str.isspace()` for one character (`char::is_whitespace` plus the four ASCII separators 0x1C-0x1F).
pub fn is_space(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

fn is_ascii_space(b: u8) -> bool {
    matches!(b, 9..=13 | 28..=32)
}

fn is_ascii_number_space(b: u8) -> bool {
    matches!(b, 9..=13 | 32)
}

fn text(bytes: &[u8]) -> &str {
    // Every line is checked by `lines::for_each_line`, and fields are cut at ASCII bytes only.
    std::str::from_utf8(bytes).expect("input lines are validated UTF-8")
}

/// `s.strip()`.
pub fn strip(bytes: &[u8]) -> &[u8] {
    if let (Some(&first), Some(&last)) = (bytes.first(), bytes.last()) {
        if first.is_ascii() && !is_ascii_space(first) && last.is_ascii() && !is_ascii_space(last) {
            return bytes;
        }
    }
    if bytes.is_ascii() {
        let start = bytes.iter().position(|b| !is_ascii_space(*b)).unwrap_or(bytes.len());
        let end = bytes.iter().rposition(|b| !is_ascii_space(*b)).map_or(start, |i| i + 1);
        &bytes[start..end]
    } else {
        text(bytes).trim_matches(is_space).as_bytes()
    }
}

/// Trim only the whitespace Python's `int()` and `float()` ignore (`char::is_whitespace`, excluding 0x1C-0x1F).
fn strip_number_space(bytes: &[u8]) -> &[u8] {
    if bytes.is_ascii() {
        let start = bytes.iter().position(|b| !is_ascii_number_space(*b)).unwrap_or(bytes.len());
        let end = bytes.iter().rposition(|b| !is_ascii_number_space(*b)).map_or(start, |i| i + 1);
        &bytes[start..end]
    } else {
        text(bytes).trim_matches(char::is_whitespace).as_bytes()
    }
}

/// `not s.strip()`.
pub fn is_blank(bytes: &[u8]) -> bool {
    if bytes.first().is_some_and(|b| b.is_ascii() && !is_ascii_space(*b)) {
        return false;
    }
    strip(bytes).is_empty()
}

/// `io_utils.normalise_read_id`: no leading '@', the first whitespace-separated word, no /1 or /2 suffix.
/// Python raises IndexError when only '@' characters precede the first whitespace or the end.
pub fn normalise_read_id(field: &[u8]) -> Result<&[u8], Fail> {
    if field.first().is_some_and(|&b| b != b'@' && (0x21..=0x7e).contains(&b))
        && field.iter().all(|&b| (0x21..=0x7e).contains(&b))
    {
        if field.len() > 2 && (field.ends_with(b"/1") || field.ends_with(b"/2")) {
            return Ok(&field[..field.len() - 2]);
        }
        return Ok(field);
    }
    if is_blank(field) {
        return Ok(b"");
    }
    let start = field.iter().position(|b| *b != b'@').unwrap_or(field.len());
    let rest = &field[start..];
    let word = if rest.is_ascii() {
        let from = rest.iter().position(|b| !is_ascii_space(*b)).unwrap_or(rest.len());
        let len = rest[from..].iter().position(|b| is_ascii_space(*b)).unwrap_or(rest.len() - from);
        &rest[from..from + len]
    } else {
        text(rest).split(is_space).find(|w| !w.is_empty()).unwrap_or("").as_bytes()
    };
    if word.is_empty() {
        return Err(Fail::data("read-id", field));
    }
    if word.len() > 2 && (word.ends_with(b"/1") || word.ends_with(b"/2")) {
        return Ok(&word[..word.len() - 2]);
    }
    Ok(word)
}

/// Longest decimal literal Python 3.11+ converts by default (`sys.int_info.default_max_str_digits`).
const MAX_INT_DIGITS: usize = 4300;

/// The sign and the digits (underscores still inside) of a Python `int()` literal, or None when Python
/// would refuse it. Non-ASCII text is refused here although Python accepts other scripts' digits; the
/// caller reports it and the Python side decides.
fn int_literal(field: &[u8]) -> Option<(bool, &[u8])> {
    let body = strip_number_space(field);
    if !body.is_ascii() {
        return None;
    }
    let (negative, digits) = match body.first()? {
        b'-' => (true, &body[1..]),
        b'+' => (false, &body[1..]),
        _ => (false, body),
    };
    if !grouped_digits(digits) || digits.iter().filter(|b| **b != b'_').count() > MAX_INT_DIGITS {
        return None;
    }
    Some((negative, digits))
}

/// One or more digits, with single underscores only between two digits.
fn grouped_digits(digits: &[u8]) -> bool {
    let mut previous = b'_';
    for &b in digits {
        if !(b.is_ascii_digit() || (b == b'_' && previous != b'_')) {
            return false;
        }
        previous = b;
    }
    previous != b'_'
}

/// The low 12 bits of `int(field)`: all that the SAM FLAG tests (`flag & 0x904`, `& 0x80`, `& 0x4`) look
/// at, so a flag of any size gives the answer Python's unbounded integers give.
pub fn flag_bits(field: &[u8]) -> Result<u32, Fail> {
    let (negative, digits) = int_literal(field).ok_or_else(|| Fail::data("int", field))?;
    let mut low = 0u32;
    for &b in digits {
        if b != b'_' {
            low = (low * 10 + u32::from(b - b'0')) & 0xfff;
        }
    }
    Ok(if negative { 0x1000u32.wrapping_sub(low) & 0xfff } else { low })
}

/// `int(field)` for an alignment score. Scores are compared with each other, so the value is kept whole;
/// one that does not fit 128 bits is reported like a refused literal.
pub fn int_value(field: &[u8]) -> Result<i128, Fail> {
    let (negative, digits) = int_literal(field).ok_or_else(|| Fail::data("int", field))?;
    let mut value = 0i128;
    for &b in digits {
        if b != b'_' {
            value = value
                .checked_mul(10)
                .and_then(|v| v.checked_add(i128::from(b - b'0')))
                .ok_or_else(|| Fail::data("int", field))?;
        }
    }
    Ok(if negative { -value } else { value })
}

/// `int(float(field))`: the value truncated towards zero. Infinity, NaN and anything `float()` refuses
/// are errors in Python too (OverflowError / ValueError).
pub fn float_trunc(field: &[u8]) -> Result<f64, Fail> {
    if !field.is_empty() && field.len() <= 15 && field.iter().all(u8::is_ascii_digit) {
        let mut value = 0u64;
        for &b in field {
            value = value * 10 + u64::from(b - b'0');
        }
        return Ok(value as f64);
    }
    float_literal(field)
        .and_then(|literal| literal.parse::<f64>().ok())
        .filter(|v| v.is_finite())
        .map(f64::trunc)
        .ok_or_else(|| Fail::data("float", field))
}

/// A finite Python `float()` literal without its whitespace and underscores, or None.
fn float_literal(field: &[u8]) -> Option<String> {
    let body = strip_number_space(field);
    if !body.is_ascii() {
        return None;
    }
    let mut literal = String::with_capacity(body.len());
    for (i, &b) in body.iter().enumerate() {
        if b == b'_' {
            let digit_at = |j: Option<usize>| j.and_then(|j| body.get(j)).is_some_and(u8::is_ascii_digit);
            if !(digit_at(i.checked_sub(1)) && digit_at(Some(i + 1))) {
                return None;
            }
        } else {
            literal.push(char::from(b));
        }
    }
    let b = literal.as_bytes();
    let digits = |mut i: usize| {
        let start = i;
        while b.get(i).is_some_and(u8::is_ascii_digit) {
            i += 1;
        }
        (i, i - start)
    };
    let mut i = usize::from(matches!(b.first(), Some(b'+' | b'-')));
    let (after_int, n_int) = digits(i);
    i = after_int;
    let mut n_frac = 0;
    if b.get(i) == Some(&b'.') {
        (i, n_frac) = digits(i + 1);
    }
    if n_int + n_frac == 0 {
        return None; // also 'inf' and 'nan', which int() refuses
    }
    if matches!(b.get(i), Some(b'e' | b'E')) {
        i += 1;
        i += usize::from(matches!(b.get(i), Some(b'+' | b'-')));
        let (after_exp, n_exp) = digits(i);
        if n_exp == 0 {
            return None;
        }
        i = after_exp;
    }
    (i == b.len()).then_some(literal)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strips_python_whitespace() {
        assert_eq!(strip(b" \t a b\x1c\n"), b"a b");
        assert_eq!(strip("\u{a0}x\u{2003}".as_bytes()), b"x");
        assert!(is_blank(b"\x1f \r\n") && is_blank("\u{3000}".as_bytes()) && !is_blank(b"\x00"));
    }

    #[test]
    fn normalises_read_ids_like_python() {
        let id = |s: &'static str| normalise_read_id(s.as_bytes()).map(|b| String::from_utf8(b.to_vec()).unwrap());
        assert_eq!(id("@read1/1 extra").unwrap(), "read1");
        assert_eq!(id("read1/2").unwrap(), "read1");
        assert_eq!(id("@r/3").unwrap(), "r/3");
        assert_eq!(id("/1").unwrap(), "/1");
        assert_eq!(id("@@ x/2\ty").unwrap(), "x");
        assert_eq!(id("é\u{a0}z").unwrap(), "é");
        assert_eq!(id("  ").unwrap(), "");
        assert!(matches!(id("@"), Err(Fail::Data { kind: "read-id", .. })));
        assert!(matches!(id("@@ "), Err(Fail::Data { kind: "read-id", .. })));
    }

    #[test]
    fn reads_flags_of_any_size() {
        assert_eq!(flag_bits(b"99").unwrap(), 99);
        assert_eq!(flag_bits(b" +1_47\n").unwrap(), 147);
        assert_eq!(flag_bits(b"4096").unwrap(), 0);
        assert_eq!(flag_bits(b"340282366920938463463374607431768211460").unwrap(), 4); // 2**128 + 4
        assert_eq!(flag_bits(b"-1").unwrap(), 0xfff);
        assert_eq!(flag_bits(b"-4096").unwrap(), 0);
        for bad in ["", " ", "1__0", "_1", "1_", "0x10", "1.0", "+", "1 2", "٣"] {
            assert!(flag_bits(bad.as_bytes()).is_err(), "{bad:?}");
        }
        assert!(flag_bits("1".repeat(4300).as_bytes()).is_ok());
        assert!(flag_bits("1".repeat(4301).as_bytes()).is_err());
    }

    #[test]
    fn reads_scores() {
        assert_eq!(int_value(b"-12\n").unwrap(), -12);
        assert_eq!(int_value(b"007").unwrap(), 7);
        assert!(int_value(b"").is_err());
        assert!(int_value("9".repeat(60).as_bytes()).is_err());
    }

    #[test]
    fn truncates_floats_like_int_of_float() {
        for (text, want) in [
            ("0", 0.0), ("007", 7.0), ("999999999999999", 999_999_999_999_999.0),
            ("1000000000000000", 1_000_000_000_000_000.0), ("9007199254740993", 9_007_199_254_740_992.0),
            ("49", 49.0), ("49.9", 49.0), ("-0.5", -0.0), ("-3.7", -3.0), (" 1e2 ", 100.0), ("1.", 1.0),
            (".5", 0.0), ("1.e1", 10.0), ("1_0.2_5", 10.0), ("+2E+1", 20.0), ("1e1_0", 1e10),
        ] {
            assert_eq!(float_trunc(text.as_bytes()).unwrap(), want, "{text:?}");
        }
        for bad in ["", ".", "e5", "1e", "1e+", "inf", "-Infinity", "nan", "1e999", "0x1p3", "1_.5", "_1", "1__0", "1 2", "x"] {
            assert!(float_trunc(bad.as_bytes()).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn numeric_fields_reject_ascii_file_group_record_unit_separators() {
        // Python str.strip() trims 0x1C..=0x1F, whereas Python int() and float() reject them
        // and only accept ASCII ' ', '\t', '\n', '\x0b', '\x0c', '\r' (plus Unicode White_Space).
        assert_eq!(float_trunc(b" \t\x0b\x0c12\r\n").unwrap(), 12.0);
        assert_eq!(int_value(b" \t\x0b\x0c-12\r\n").unwrap(), -12);
        assert_eq!(flag_bits(b" \t\x0b\x0c99\r\n").unwrap(), 99);
        assert_eq!(float_trunc("\u{a0}12\u{2003}".as_bytes()).unwrap(), 12.0);
        assert_eq!(int_value("\u{a0}12\u{2003}".as_bytes()).unwrap(), 12);
        for sep in [b'\x1c', b'\x1d', b'\x1e', b'\x1f'] {
            let leading = [sep, b'1', b'2'];
            let trailing = [b'1', b'2', sep];
            assert!(float_trunc(&leading).is_err(), "float leading {sep:#x}");
            assert!(float_trunc(&trailing).is_err(), "float trailing {sep:#x}");
            assert!(int_value(&leading).is_err(), "int leading {sep:#x}");
            assert!(int_value(&trailing).is_err(), "int trailing {sep:#x}");
            assert!(flag_bits(&leading).is_err(), "flag leading {sep:#x}");
            assert!(flag_bits(&trailing).is_err(), "flag trailing {sep:#x}");
        }
    }
}
