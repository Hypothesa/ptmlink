//! `ptmlink::pipeline::run_score` on the INVENTED fake library and sites (no Kinase Library data, no network).

use ptmlink::io::check_bundle;
use ptmlink::pipeline::{ErrorKind, ScoreRequest, run_score};
use ptmlink::progress::{Progress, ProgressUpdate, Stage};
use std::path::PathBuf;
use std::sync::Mutex;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(rel)
}

struct Seen(Mutex<Vec<Stage>>);
impl Progress for Seen {
    fn update(&self, u: &ProgressUpdate) {
        self.0.lock().unwrap().push(u.stage);
    }
}

fn request(cache: &std::path::Path, out: &std::path::Path) -> ScoreRequest {
    ScoreRequest {
        sites: fixture("sites/shape1.csv"),
        sites_label: Some("in-memory table".into()),
        sequences: Some(fixture("seq/invented.fasta")),
        sequences_label: None,
        library: Some(fixture("fake_kl")),
        library_version: "1.8.0".into(),
        cache: Some(cache.to_path_buf()),
        out: out.to_path_buf(),
        options: Default::default(),
        csv: false,
        overwrite: false,
        verify: false,
    }
}

#[test]
fn a_run_writes_a_checked_bundle_and_reports_progress() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let seen = Seen(Mutex::new(Vec::new()));
    let done = run_score(&request(&d.path().join("cache"), &out), &seen).unwrap();
    assert!(check_bundle(&out).ok);
    assert!(done.summary.links > 0 && done.table.report.input_rows > 0);
    let stages = seen.0.lock().unwrap();
    assert!(stages.contains(&Stage::Read) && stages.contains(&Stage::Score));
    let manifest = std::fs::read_to_string(out.join("manifest.json")).unwrap();
    assert!(manifest.contains("in-memory table"), "label recorded");
}

#[test]
fn a_bad_library_and_a_bad_sites_file_have_their_kind() {
    let d = tempfile::tempdir().unwrap();
    let mut req = request(&d.path().join("cache"), &d.path().join("out"));
    req.library = Some(d.path().join("missing"));
    assert_eq!(
        run_score(&req, &ptmlink::progress::NoProgress)
            .unwrap_err()
            .kind,
        ErrorKind::Data
    );
    let mut req = request(&d.path().join("cache"), &d.path().join("out2"));
    req.sites = d.path().join("nope.csv");
    assert_eq!(
        run_score(&req, &ptmlink::progress::NoProgress)
            .unwrap_err()
            .kind,
        ErrorKind::Input
    );
}

struct Cancel;
impl Progress for Cancel {
    fn update(&self, _: &ProgressUpdate) {}
    fn cancelled(&self) -> bool {
        true
    }
}

#[test]
fn a_cancelled_run_stops_and_writes_no_manifest() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let e = run_score(&request(&d.path().join("cache"), &out), &Cancel).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Cancelled);
    assert!(!out.join("manifest.json").exists());
}

#[test]
fn a_bad_option_is_an_input_error() {
    let d = tempfile::tempdir().unwrap();
    let mut req = request(&d.path().join("cache"), &d.path().join("out"));
    req.options.top_k = Some(0);
    let e = run_score(&req, &ptmlink::progress::NoProgress).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Input);
    assert!(e.message.contains("top_k"));
}
