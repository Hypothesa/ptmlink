//! `ptmlink check <dir>`: validate a bundle.

use crate::util::Fail;
use ptmlink::io::{CheckReport, Severity, check_bundle_against};
use std::path::Path;

/// The findings as text, one per line, then a verdict line.
pub fn render(dir: &Path, report: &CheckReport) -> String {
    let mut s = String::new();
    for f in &report.findings {
        let tag = match f.severity {
            Severity::Error => "error",
            Severity::Warning => "warning",
            _ => "finding",
        };
        s.push_str(&format!("{tag}: [{}] {}\n", f.code, f.message));
    }
    let errors = report
        .findings
        .iter()
        .filter(|f| f.severity == Severity::Error)
        .count();
    let warnings = report.findings.len() - errors;
    if report.ok {
        s.push_str(&format!("{}: ok ({warnings} warning(s))\n", dir.display()));
    } else {
        s.push_str(&format!(
            "{}: NOT ok ({errors} error(s), {warnings} warning(s))\n",
            dir.display()
        ));
    }
    s
}

/// Returns `Ok(true)` when the bundle is ok. Findings go to stdout (they are the answer, not diagnostics).
pub fn run(dir: &Path, calibration: Option<&Path>) -> Result<bool, Fail> {
    let report = check_bundle_against(dir, calibration);
    // A closed reader does not change the verdict: the exit code stays that of the check.
    crate::util::out(&render(dir, &report))?;
    Ok(report.ok)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ptmlink::io::{Finding, check_bundle};

    #[test]
    fn the_verdict_follows_the_findings() {
        let d = Path::new("b");
        let ok = CheckReport {
            ok: true,
            findings: vec![Finding {
                severity: Severity::Warning,
                code: "bundle.extra_file",
                message: "x".into(),
            }],
        };
        let t = render(d, &ok);
        assert!(t.contains("warning: [bundle.extra_file] x") && t.contains("b: ok (1 warning(s))"));
        let bad = CheckReport {
            ok: false,
            findings: vec![Finding {
                severity: Severity::Error,
                code: "file.sha256",
                message: "y".into(),
            }],
        };
        assert!(render(d, &bad).contains("NOT ok (1 error(s), 0 warning(s))"));
    }

    #[test]
    fn a_missing_folder_is_not_ok_and_does_not_panic() {
        let d = tempfile::tempdir().unwrap();
        let r = check_bundle(&d.path().join("nope"));
        assert!(!r.ok);
    }
}
