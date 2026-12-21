//! A minimal CSV writer (RFC 4180 quoting) so the bundle needs no CSV dependency.

use std::io::Write;

/// Write one field, quoting it when it holds a comma, quote, CR or LF.
pub(crate) fn field<W: Write>(w: &mut W, s: &str) -> std::io::Result<()> {
    if s.contains([',', '"', '\n', '\r']) {
        w.write_all(b"\"")?;
        w.write_all(s.replace('"', "\"\"").as_bytes())?;
        w.write_all(b"\"")
    } else {
        w.write_all(s.as_bytes())
    }
}

/// Write one row (fields separated by commas, ended by `\n`).
pub(crate) fn row<W: Write>(w: &mut W, fields: &[&str]) -> std::io::Result<()> {
    for (i, f) in fields.iter().enumerate() {
        if i > 0 {
            w.write_all(b",")?;
        }
        field(w, f)?;
    }
    w.write_all(b"\n")
}

#[cfg(test)]
mod tests {
    use super::row;

    #[test]
    fn quotes_only_when_needed() {
        let mut v = Vec::new();
        row(&mut v, &["a", "b,c", "d\"e", "", "f\ng"]).unwrap();
        assert_eq!(
            String::from_utf8(v).unwrap(),
            "a,\"b,c\",\"d\"\"e\",,\"f\ng\"\n"
        );
    }
}
