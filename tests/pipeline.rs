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
        context: Default::default(),
        expressed: None,
        expressed_label: None,
        calibration: None,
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

// ---- --overwrite never deletes an input (phase 4+5 review I4) ----

/// A request whose inputs are copies placed in the folder that `--out` names, with `--overwrite` on.
fn request_with_inputs_in(out: &std::path::Path, d: &std::path::Path) -> ScoreRequest {
    std::fs::create_dir_all(out).unwrap();
    let mut req = request(&d.join("cache"), out);
    req.overwrite = true;
    req
}

#[test]
fn overwrite_refuses_a_sites_file_inside_the_output_folder() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let mut req = request_with_inputs_in(&out, d.path());
    // The user's sites file has the name of a bundle file.
    std::fs::copy(fixture("sites/shape1.csv"), out.join("sites.csv")).unwrap();
    req.sites = out.join("sites.csv");
    let before = std::fs::read(out.join("sites.csv")).unwrap();
    let e = run_score(&req, &ptmlink::progress::NoProgress).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Bundle);
    assert!(
        e.message.contains("inside the output folder"),
        "{}",
        e.message
    );
    assert_eq!(
        std::fs::read(out.join("sites.csv")).unwrap(),
        before,
        "the input is untouched"
    );
}

#[test]
fn overwrite_refuses_sequences_and_a_library_inside_the_output_folder_and_through_dot_dot() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let mut req = request_with_inputs_in(&out, d.path());
    std::fs::copy(fixture("seq/invented.fasta"), out.join("links.csv")).unwrap();
    req.sequences = Some(out.join("links.csv"));
    let e = run_score(&req, &ptmlink::progress::NoProgress).unwrap_err();
    assert!(
        e.message.contains("inside the output folder"),
        "{}",
        e.message
    );
    assert!(out.join("links.csv").exists());

    // A path that reaches the same file with `..` is the same file.
    let mut req = request_with_inputs_in(&out, d.path());
    std::fs::create_dir_all(out.join("sub")).unwrap();
    std::fs::copy(fixture("sites/shape1.csv"), out.join("manifest.json")).unwrap();
    req.sites = out.join("sub/../manifest.json");
    let e = run_score(&req, &ptmlink::progress::NoProgress).unwrap_err();
    assert!(
        e.message.contains("inside the output folder"),
        "{}",
        e.message
    );
    assert!(out.join("manifest.json").exists());

    // The library folder inside the output folder.
    let lib = out.join("lib");
    std::fs::create_dir_all(&lib).unwrap();
    let mut req = request_with_inputs_in(&out, d.path());
    req.library = Some(lib);
    let e = run_score(&req, &ptmlink::progress::NoProgress).unwrap_err();
    assert!(
        e.message.contains("inside the output folder"),
        "{}",
        e.message
    );
}

#[test]
fn overwrite_replaces_only_a_ptmlink_bundle() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    run_score(
        &request(&d.path().join("cache"), &out),
        &ptmlink::progress::NoProgress,
    )
    .unwrap();
    std::fs::write(out.join("notes.txt"), "mine").unwrap();
    let mut req = request(&d.path().join("cache"), &out);
    req.overwrite = true;
    run_score(&req, &ptmlink::progress::NoProgress).unwrap();
    assert_eq!(
        std::fs::read_to_string(out.join("notes.txt")).unwrap(),
        "mine"
    );

    // A folder with someone else's manifest.json is not a ptmlink bundle: nothing is deleted.
    let other = d.path().join("other");
    std::fs::create_dir_all(&other).unwrap();
    std::fs::write(other.join("manifest.json"), "{\"name\": \"not ptmlink\"}").unwrap();
    let mut req = request(&d.path().join("cache"), &other);
    req.overwrite = true;
    let e = run_score(&req, &ptmlink::progress::NoProgress).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Bundle);
    assert!(e.message.contains("not a ptmlink bundle"), "{}", e.message);
    assert_eq!(
        std::fs::read_to_string(other.join("manifest.json")).unwrap(),
        "{\"name\": \"not ptmlink\"}"
    );
}

#[test]
fn isoform_one_sites_are_counted_as_isoform_not_canonical_in_sites_csv_and_the_manifest() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    let sites = d.path().join("sites.csv");
    std::fs::write(
        &sites,
        "uniprot,residue,position,ptm\nQ0SEQ1,T,3,phospho\nQ0SEQ1-1,T,3,phospho\nQ0SEQ1-1,S,13,phospho\nQ0SEQ1-2,S,13,phospho\n",
    )
    .unwrap();
    let mut req = request(&d.path().join("cache"), &out);
    req.sites = sites;
    let done = run_score(&req, &Seen(Mutex::new(Vec::new()))).unwrap();
    assert!(check_bundle(&out).ok);
    assert_eq!(done.table.report.used, 1);
    let csv = std::fs::read_to_string(out.join("sites.csv")).unwrap();
    let refused = csv
        .lines()
        .filter(|l| l.contains("isoform_not_canonical"))
        .count();
    assert_eq!(refused, 3, "{csv}");
    assert!(csv.contains("-1 is not assumed canonical"), "{csv}");
    let manifest = std::fs::read_to_string(out.join("manifest.json")).unwrap();
    assert!(manifest.contains("isoform_not_canonical"), "{manifest}");
}
