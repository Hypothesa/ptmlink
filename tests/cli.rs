//! Integration tests of the `ptmlink` binary (feature `cli`): the real command line, run on the INVENTED fake library
//! (`tests/fixtures/fake_kl`) and the invented sites and sequences under `tests/fixtures/`. No network, no Kinase
//! Library data: `fetch` is only run with `--from-installed`.
//!
//! The help snapshots live in `tests/cli_snapshots/`. To regenerate them after an intended change to the help text:
//!
//!     UPDATE_SNAPSHOTS=1 cargo test --all-features --test cli
//!
//! then review the diff of `tests/cli_snapshots/` before committing it.

use assert_cmd::Command;
use predicates::prelude::*;
use std::fs;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn fixture(rel: &str) -> PathBuf {
    root().join("tests/fixtures").join(rel)
}

fn fake_library() -> PathBuf {
    fixture("fake_kl")
}

fn ptmlink() -> Command {
    let mut c =
        Command::cargo_bin("ptmlink").expect("the ptmlink binary is built with --features cli");
    // Keep help wrapping and colour independent of the machine running the tests.
    c.env("COLUMNS", "100")
        .env("NO_COLOR", "1")
        .env_remove("RUST_LOG");
    c
}

/// `score` on the invented messy sites file against the invented sequences and fake library, into `out`.
fn score_into(cache: &Path, out: &Path) -> Command {
    let mut c = ptmlink();
    c.args(["score", "--sites"])
        .arg(fixture("sites/shape1.csv"))
        .arg("--sequences")
        .arg(fixture("seq/invented.fasta"))
        .arg("--library")
        .arg(fake_library())
        .arg("--cache")
        .arg(cache)
        .arg("--out")
        .arg(out);
    c
}

fn read(p: &Path) -> Vec<u8> {
    fs::read(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

// (1) score end to end, then check exits 0.

#[test]
fn score_then_check_exits_zero() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    score_into(&dir.path().join("cache"), &out)
        .assert()
        .success()
        .stdout(predicate::str::contains(
            "sites: 14 rows, 5 scored, 9 not scored",
        ))
        .stdout(predicate::str::contains("licence:"));
    ptmlink()
        .arg("check")
        .arg(&out)
        .assert()
        .success()
        .stdout(predicate::str::contains(": ok"));
}

// (2) --top-k, --min-percentile and --csv; two runs give the same bytes.

#[test]
fn filtered_runs_are_deterministic_and_respect_the_options() {
    let dir = tempfile::tempdir().unwrap();
    let cache = dir.path().join("cache");
    let (a, b) = (dir.path().join("a"), dir.path().join("b"));
    for out in [&a, &b] {
        let mut c = score_into(&cache, out);
        // The summary names what each filter removed; it must not read as the option values.
        c.args(["--top-k", "2", "--min-percentile", "50", "--csv"])
            .assert()
            .success()
            .stdout(predicate::str::contains(" removed: by min-percentile "))
            .stdout(predicate::str::contains(", by top-k "))
            .stdout(predicate::str::contains("(min-percentile 50").not());
    }
    for name in ["links.parquet", "links.csv", "edges.parquet", "sites.csv"] {
        assert_eq!(
            read(&a.join(name)),
            read(&b.join(name)),
            "{name} differs between runs"
        );
    }
    // The manifest differs only in its timings and its creation time.
    let strip = |p: &Path| {
        let mut m: serde_json::Value = serde_json::from_slice(&read(p)).unwrap();
        for k in ["created", "timings", "timings_recorded"] {
            m.as_object_mut().unwrap().remove(k);
        }
        m
    };
    assert_eq!(
        strip(&a.join("manifest.json")),
        strip(&b.join("manifest.json"))
    );

    // --top-k 2: at most two links per site; --min-percentile 50: every kept percentile is at least 50.
    let csv = String::from_utf8(read(&a.join("links.csv"))).unwrap();
    let mut per_site = std::collections::BTreeMap::<String, usize>::new();
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let site_col = header.iter().position(|h| *h == "site_id").unwrap();
    let pct_col = header.iter().position(|h| *h == "percentile").unwrap();
    let mut kept = 0;
    for line in lines {
        let cells: Vec<&str> = line.split(',').collect();
        *per_site.entry(cells[site_col].to_string()).or_default() += 1;
        let pct: f64 = cells[pct_col].parse().unwrap();
        assert!(pct >= 50.0, "percentile {pct} below --min-percentile 50");
        kept += 1;
    }
    assert!(kept > 0, "the filters removed every link");
    assert!(
        per_site.values().all(|&n| n <= 2),
        "--top-k 2 exceeded: {per_site:?}"
    );
    assert!(dir.path().join("a/manifest.json").is_file());
    ptmlink().arg("check").arg(&a).assert().success();
}

// (3) inspect lists every reason with its count, and exits 0.

#[test]
fn inspect_lists_each_reason_with_its_count() {
    let assert = ptmlink()
        .arg("inspect")
        .arg(fixture("sites/shape1.csv"))
        .arg("--sequences")
        .arg(fixture("seq/invented.fasta"))
        .assert()
        .success()
        .stdout(predicate::str::contains("rows: 14 read"))
        .stdout(predicate::str::contains("would be scored:"))
        .stdout(predicate::str::contains("would not be scored:"))
        .stdout(predicate::str::contains("Nothing is dropped silently"));
    let text = String::from_utf8(assert.get_output().stdout.clone()).unwrap();
    for reason in [
        "duplicate_site_id",
        "isoform_not_canonical",
        "not_phospho",
        "position_beyond_sequence",
        "position_not_integer",
        "ptm_unknown",
        "residue_mismatch",
        "residue_not_STY",
        "unknown_protein",
    ] {
        assert!(
            text.contains(reason),
            "reason {reason} is not listed:\n{text}"
        );
    }
    // Each reason of the messy file occurs once: one line per reason with its count of 1, and a first example row.
    let count_lines = text
        .lines()
        .filter(|l| l.trim_start().starts_with("1  "))
        .count();
    assert_eq!(
        count_lines, 9,
        "expected one counted line per reason:\n{text}"
    );
    assert!(text.contains("first: row"), "no example row:\n{text}");
}

// (4) a non-empty output folder is refused unless --overwrite.

#[test]
fn a_non_empty_out_dir_needs_overwrite() {
    let dir = tempfile::tempdir().unwrap();
    let cache = dir.path().join("cache");
    let out = dir.path().join("bundle");
    score_into(&cache, &out).assert().success();
    score_into(&cache, &out)
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("is not empty"))
        .stderr(predicate::str::contains("--overwrite"));
    score_into(&cache, &out)
        .arg("--overwrite")
        .assert()
        .success();
    ptmlink().arg("check").arg(&out).assert().success();
}

// (5) a missing library exits 1 and says how to get it.

#[test]
fn a_missing_library_says_to_run_fetch() {
    let dir = tempfile::tempdir().unwrap();
    ptmlink()
        .args(["score", "--sites"])
        .arg(fixture("sites/shape1.csv"))
        .arg("--sequences")
        .arg(fixture("seq/invented.fasta"))
        .arg("--cache")
        .arg(dir.path().join("empty-cache"))
        .arg("--out")
        .arg(dir.path().join("bundle"))
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("no Kinase Library found"))
        .stderr(predicate::str::contains("ptmlink fetch kinase-library"));
}

// (6) check on a tampered bundle exits 1 and names the finding code.

#[test]
fn check_fails_on_a_flipped_byte_and_names_the_code() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    score_into(&dir.path().join("cache"), &out)
        .assert()
        .success();
    let parquet = out.join("links.parquet");
    let mut bytes = read(&parquet);
    let mid = bytes.len() / 2;
    bytes[mid] ^= 0x01;
    fs::write(&parquet, bytes).unwrap();
    ptmlink()
        .arg("check")
        .arg(&out)
        .assert()
        .failure()
        .code(1)
        .stdout(predicate::str::contains("[file.sha256]"))
        .stdout(predicate::str::contains("NOT ok"));
}

#[test]
fn check_fails_on_a_manifest_count_and_names_the_code() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    score_into(&dir.path().join("cache"), &out)
        .assert()
        .success();
    let manifest = out.join("manifest.json");
    let mut m: serde_json::Value = serde_json::from_slice(&read(&manifest)).unwrap();
    let written = m["counts"]["links"]["written"].as_u64().unwrap();
    m["counts"]["links"]["written"] = serde_json::json!(written + 1);
    fs::write(&manifest, serde_json::to_vec_pretty(&m).unwrap()).unwrap();
    ptmlink()
        .arg("check")
        .arg(&out)
        .assert()
        .failure()
        .code(1)
        .stdout(predicate::str::contains("[counts.rows]"));
}

#[test]
fn overwrite_with_the_sites_file_inside_out_fails_and_keeps_the_file() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    fs::create_dir_all(&out).unwrap();
    let sites = out.join("sites.csv");
    fs::copy(fixture("sites/shape1.csv"), &sites).unwrap();
    let before = read(&sites);
    ptmlink()
        .args(["score", "--sites"])
        .arg(&sites)
        .arg("--library")
        .arg(fake_library())
        .arg("--cache")
        .arg(dir.path().join("cache"))
        .arg("--out")
        .arg(&out)
        .arg("--overwrite")
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("inside the output folder"));
    assert_eq!(read(&sites), before, "the user's file was not replaced");
}

// (7) progress: JSON lines on stderr, nothing that breaks stdout; --quiet prints nothing; no bars when not a tty.

#[test]
fn progress_json_is_parseable_lines_on_stderr() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    let assert = score_into(&dir.path().join("cache"), &out)
        .args(["--progress", "json"])
        .assert()
        .success();
    let output = assert.get_output().clone();
    let stderr = String::from_utf8(output.stderr).unwrap();
    let all: Vec<&str> = stderr.lines().filter(|l| !l.trim().is_empty()).collect();
    // Progress lines are JSON objects; the other lines of stderr are log lines (the fixture library has no readable
    // version, so the run warns that parity is not claimed; review phase 4+5 I3).
    let (lines, logs): (Vec<&str>, Vec<&str>) = all.iter().partition(|l| l.starts_with('{'));
    assert!(!lines.is_empty(), "no progress lines on stderr");
    assert!(
        logs.iter()
            .all(|l| l.contains(" WARN ") || l.contains(" INFO ")),
        "stderr has a line that is neither JSON nor a log line: {logs:?}"
    );
    for line in &lines {
        let v: serde_json::Value =
            serde_json::from_str(line).unwrap_or_else(|e| panic!("not JSON ({e}): {line}"));
        assert!(
            v.get("stage").and_then(|s| s.as_str()).is_some(),
            "no stage: {line}"
        );
    }
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(
        stdout.contains("sites: 14 rows"),
        "the summary is missing from stdout"
    );
    assert!(
        !stdout.lines().any(|l| l.starts_with('{')),
        "a progress line reached stdout:\n{stdout}"
    );
}

#[test]
fn quiet_prints_no_summary_and_no_progress() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    let assert = score_into(&dir.path().join("cache"), &out)
        .arg("--quiet")
        .assert()
        .success();
    let output = assert.get_output();
    assert!(
        output.stdout.is_empty(),
        "stdout is not empty: {:?}",
        output.stdout
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !stderr.contains("\"stage\""),
        "progress printed with --quiet:\n{stderr}"
    );
    // A warning still prints under --quiet (review M2): the fixture library has no readable version.
    assert!(
        stderr.contains("does not claim parity"),
        "the warning was dropped by --quiet:\n{stderr}"
    );
    ptmlink().arg("check").arg(&out).assert().success();
}

#[test]
fn no_progress_is_drawn_when_stderr_is_not_a_terminal() {
    // assert_cmd pipes stderr, so the terminal renderer must draw nothing: no escape codes, no bar.
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    let mut c = score_into(&dir.path().join("cache"), &out);
    c.args(["--progress", "terminal"]);
    let assert = c.assert().success();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).to_string();
    assert!(
        !stderr.contains('\u{1b}'),
        "escape codes on a non-terminal stderr: {stderr:?}"
    );
    assert!(
        !stderr.contains('█'),
        "a bar was drawn on a non-terminal stderr"
    );
    assert!(
        !stderr.contains("\"stage\""),
        "JSON progress without --progress json"
    );
}

// (8) fetch --from-installed works offline; a bad path fails clearly.

#[test]
fn fetch_from_installed_works_offline() {
    ptmlink()
        .args(["fetch", "kinase-library", "--from-installed"])
        .arg(fake_library())
        .assert()
        .success()
        .stdout(predicate::str::contains("using the installed package"))
        .stdout(predicate::str::contains("CC BY-NC-SA 3.0"));
}

#[test]
fn fetch_from_installed_with_a_bad_path_fails_clearly() {
    let dir = tempfile::tempdir().unwrap();
    ptmlink()
        .args(["fetch", "kinase-library", "--from-installed"])
        .arg(dir.path().join("no-such-package"))
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("error:"))
        .stderr(predicate::str::contains("--from-installed takes"));
}

// (8b) fetch calibration: offline paths only (nothing is published, so there is nothing to download). The calibration
// here is INVENTED and minimal: it passes the loader, it is not a fit of anything.

fn invented_calibration(licence: &str) -> String {
    serde_json::json!({
        "format": "ptmlink-calibration/1",
        "generator": {"name": "ptmlink", "version": "9.9.9", "git_commit": null},
        "created": "2026-12-22T00:00:00Z",
        "requires": {
            "links_format": "ptmlink-links/1",
            "matrix": {"package": "kinase-library", "version": "9.9.9", "sdist_sha256": null},
            "scoring": {"parity": false, "score_decimals": 6, "percentile_decimals": 6, "include_noncanonical": false},
            "networks": {}, "rwr": null, "gate": false
        },
        "settings": {}, "parameters": {}, "context_selection": {}, "folds": {}, "metrics": {}, "data": {}, "inputs": {},
        "model": {
            "kind": "logistic", "intercept": -1.0, "percentile_clip": 0.001, "context": [], "gate": false,
            "features": [
                {"name": "logit_percentile", "mean": 0.0, "sd": 1.0, "coefficient": 0.5, "constant_in_training": false},
                {"name": "log2_score", "mean": 0.0, "sd": 1.0, "coefficient": 0.25, "constant_in_training": false}
            ],
            "isotonic": {"used": false}
        },
        "licence": {"licence": licence}
    })
    .to_string()
}

#[test]
fn fetch_calibration_without_a_pin_says_so_and_prints_the_licence() {
    let dir = tempfile::tempdir().unwrap();
    ptmlink()
        .args(["fetch", "calibration", "--version", "9.9.9", "--cache"])
        .arg(dir.path())
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("CC BY-NC-SA 3.0"))
        .stderr(predicate::str::contains("non-commercial"))
        .stderr(predicate::str::contains(
            "no calibration is published for this ptmlink version",
        ))
        .stderr(predicate::str::contains("--sha256 <hex>"));
    assert!(!dir.path().join("calibration").exists());
}

#[test]
fn fetch_calibration_from_file_installs_and_score_can_name_the_path() {
    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("mine.json");
    fs::write(&file, invented_calibration("CC BY-NC-SA 3.0")).unwrap();
    let cache = dir.path().join("cache");
    ptmlink()
        .args(["fetch", "calibration", "--from-file"])
        .arg(&file)
        .arg("--cache")
        .arg(&cache)
        .assert()
        .success()
        .stderr(predicate::str::contains("non-commercial"))
        .stdout(predicate::str::contains("installed from a local file"))
        .stdout(predicate::str::contains(
            std::path::Path::new("calibration")
                .join("9.9.9")
                .join("calibration.json")
                .to_string_lossy()
                .as_ref(),
        ))
        .stdout(predicate::str::contains("computed here"))
        .stdout(predicate::str::contains("--calibration"));
    assert!(cache.join("calibration/9.9.9/calibration.json").is_file());
    assert!(cache.join("calibration/9.9.9/provenance.json").is_file());
    // Again: reused, nothing written.
    ptmlink()
        .args(["fetch", "calibration", "--from-file"])
        .arg(&file)
        .arg("--cache")
        .arg(&cache)
        .assert()
        .success()
        .stdout(predicate::str::contains("already installed"));
}

#[test]
fn fetch_calibration_from_file_refuses_a_wrong_licence_and_a_wrong_sha() {
    let dir = tempfile::tempdir().unwrap();
    let cache = dir.path().join("cache");
    let file = dir.path().join("mit.json");
    fs::write(&file, invented_calibration("MIT")).unwrap();
    ptmlink()
        .args(["fetch", "calibration", "--from-file"])
        .arg(&file)
        .arg("--cache")
        .arg(&cache)
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("does not name CC BY-NC-SA 3.0"));
    let good = dir.path().join("good.json");
    fs::write(&good, invented_calibration("CC BY-NC-SA 3.0")).unwrap();
    ptmlink()
        .args(["fetch", "calibration", "--sha256"])
        .arg("0".repeat(64))
        .arg("--from-file")
        .arg(&good)
        .arg("--cache")
        .arg(&cache)
        .assert()
        .failure()
        .code(1)
        .stderr(predicate::str::contains("sha256 mismatch"));
    assert!(!cache.join("calibration/9.9.9").exists());
}

// (9) help snapshots: plain text goldens, one per command, with no machine-specific paths.

const HELP_CASES: &[(&str, &[&str])] = &[
    ("top", &["--help"]),
    ("fetch", &["fetch", "--help"]),
    (
        "fetch_kinase_library",
        &["fetch", "kinase-library", "--help"],
    ),
    ("fetch_calibration", &["fetch", "calibration", "--help"]),
    ("inspect", &["inspect", "--help"]),
    ("score", &["score", "--help"]),
    ("context", &["context", "--help"]),
    ("calibrate", &["calibrate", "--help"]),
    ("check", &["check", "--help"]),
];

fn snapshot_path(name: &str) -> PathBuf {
    root()
        .join("tests/cli_snapshots")
        .join(format!("{name}.txt"))
}

fn help_text(args: &[&str]) -> String {
    let out = ptmlink()
        .args(args)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    // Normalise the two OS-specific artefacts: CRLF, and the `.exe` suffix clap puts in the usage line on Windows.
    String::from_utf8(out)
        .unwrap()
        .replace("\r\n", "\n")
        .replace("ptmlink.exe", "ptmlink")
}

#[test]
fn help_matches_the_snapshots() {
    let update = std::env::var_os("UPDATE_SNAPSHOTS").is_some();
    let root_str = root().display().to_string();
    for (name, args) in HELP_CASES {
        let text = help_text(args);
        assert!(
            !text.contains(&root_str)
                && !text.contains("/home/")
                && !text.contains("/Users/")
                && !text.contains("/tmp/"),
            "{name}: the help text holds a machine-specific path"
        );
        let path = snapshot_path(name);
        if update {
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(&path, &text).unwrap();
            continue;
        }
        // A Windows checkout may convert the snapshot's line endings (core.autocrlf).
        let golden = fs::read_to_string(&path).map(|g| g.replace("\r\n", "\n")).unwrap_or_else(|_| {
            panic!(
                "no snapshot {}; create it with UPDATE_SNAPSHOTS=1 cargo test --all-features --test cli",
                path.display()
            )
        });
        assert_eq!(
            golden,
            text,
            "help for `{name}` differs from {}; if the change is intended, regenerate with \
             UPDATE_SNAPSHOTS=1 cargo test --all-features --test cli and review the diff",
            path.display()
        );
    }
}

// (10) a usage error exits 2 (clap's code), with a message on stderr.

#[test]
fn a_usage_error_exits_2() {
    ptmlink()
        .args(["score", "--sites", "x.csv", "--out", "y", "--top-k", "0"])
        .assert()
        .failure()
        .code(2)
        .stderr(predicate::str::contains("error:"));
    ptmlink()
        .arg("no-such-command")
        .assert()
        .failure()
        .code(2)
        .stderr(predicate::str::contains("unrecognized subcommand"));
    ptmlink()
        .arg("score")
        .assert()
        .failure()
        .code(2)
        .stderr(predicate::str::contains("--sites"));
}

// (8) a closed or full standard output is not a panic (phase 4+5 review I5).

/// Run `ptmlink` with arguments and the given stdout; return the exit code and stderr.
#[cfg(unix)]
fn run_with_stdout(
    args: &[&std::ffi::OsStr],
    stdout: std::process::Stdio,
) -> (Option<i32>, String) {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_ptmlink"))
        .args(args)
        .env("NO_COLOR", "1")
        .env_remove("RUST_LOG")
        .stdout(stdout)
        .stderr(std::process::Stdio::piped())
        .output()
        .unwrap();
    (
        out.status.code(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// A stdout whose reader is gone: writing to it gives `EPIPE`.
#[cfg(unix)]
fn closed_pipe() -> std::process::Stdio {
    let (writer, reader) = std::os::unix::net::UnixStream::pair().unwrap();
    drop(reader);
    std::process::Stdio::from(std::os::fd::OwnedFd::from(writer))
}

#[cfg(unix)]
#[test]
fn a_closed_stdout_is_a_clean_exit_for_inspect_and_check() {
    let sites = fixture("sites/shape1.csv");
    let (code, err) = run_with_stdout(&["inspect".as_ref(), sites.as_os_str()], closed_pipe());
    assert_eq!(code, Some(0), "inspect: {err}");
    assert!(!err.contains("panicked") && err.is_empty(), "{err}");

    // `check` keeps its verdict: a bundle that fails still exits 1 when the reader is gone.
    let dir = tempfile::tempdir().unwrap();
    let (code, err) = run_with_stdout(&["check".as_ref(), dir.path().as_os_str()], closed_pipe());
    assert_eq!(code, Some(1), "check: {err}");
    assert!(!err.contains("panicked"), "{err}");
}

#[cfg(unix)]
#[test]
fn a_closed_stdout_does_not_fail_a_finished_score_run() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("bundle");
    let args: Vec<std::ffi::OsString> = [
        "score".as_ref(),
        "--sites".as_ref(),
        fixture("sites/shape1.csv").as_os_str(),
        "--sequences".as_ref(),
        fixture("seq/invented.fasta").as_os_str(),
        "--library".as_ref(),
        fake_library().as_os_str(),
        "--cache".as_ref(),
        dir.path().join("cache").as_os_str(),
        "--out".as_ref(),
        out.as_os_str(),
    ]
    .iter()
    .map(|s: &&std::ffi::OsStr| (*s).to_owned())
    .collect();
    let refs: Vec<&std::ffi::OsStr> = args.iter().map(|s| s.as_os_str()).collect();
    let (code, err) = run_with_stdout(&refs, closed_pipe());
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("panicked"), "{err}");
    ptmlink().arg("check").arg(&out).assert().success();
}

#[cfg(target_os = "linux")]
#[test]
fn a_full_stdout_is_exit_1_with_a_message_not_a_panic() {
    let full = std::fs::OpenOptions::new()
        .write(true)
        .open("/dev/full")
        .unwrap();
    let sites = fixture("sites/shape1.csv");
    let (code, err) = run_with_stdout(&["inspect".as_ref(), sites.as_os_str()], full.into());
    assert_eq!(code, Some(1), "{err}");
    assert!(
        err.contains("error: cannot write to standard output") && !err.contains("panicked"),
        "{err}"
    );
}
