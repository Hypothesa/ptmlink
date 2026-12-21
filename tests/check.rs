//! `ptmlink::io::check_bundle` (task 4.2): a bundle written from the INVENTED fixtures passes; each kind of damage gives
//! a finding with its code, and no damage makes the check panic. The library is `tests/fixtures/fake_kl`; no Kinase
//! Library value is involved.

use arrow_array::{Array, Int64Array, RecordBatch, UInt32Array};
use arrow_schema::{DataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use ptmlink::data::KinaseLibrary;
use ptmlink::data::cache::Cache;
use ptmlink::io::check::{CheckReport, Severity, check_bundle};
use ptmlink::io::{BundleSpec, InputLicence, LibraryInfo, SequenceInfo, write_bundle};
use ptmlink::links::{ScoreControl, score};
use ptmlink::score::Options;
use ptmlink::seq::SequenceStore;
use ptmlink::sites::{self, SiteOptions};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::sync::Arc;

const FIXED: &str = "2026-12-21T12:00:00Z";

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// Write a bundle from the invented fixtures into `dir` (csv on, deterministic).
fn write_fixture_bundle(dir: &Path) {
    let lib = KinaseLibrary::open(root().join("tests/fixtures/fake_kl")).unwrap();
    let cache = Cache::compile(&lib).unwrap();
    let (store, report) =
        SequenceStore::read_fasta(&root().join("tests/fixtures/seq/invented.fasta")).unwrap();
    let sites = sites::read(
        &root().join("tests/fixtures/sites/shape1.csv"),
        Some(&store),
        &SiteOptions::default(),
    )
    .unwrap();
    let options = Options::default();
    let (links, stats) = score(&cache, &sites, &options, &ScoreControl::default()).unwrap();
    let spec = BundleSpec {
        sites: &sites,
        sites_file: Some("shape1.csv".into()),
        sequences: Some(SequenceInfo::from_read(
            "tests/fixtures/seq/invented.fasta",
            &store,
            &report,
        )),
        cache: &cache,
        library: LibraryInfo {
            source: Some("pypi-sdist".into()),
            version: Some("0.0.0-invented".into()),
            url: Some("https://example.invalid/invented".into()),
            sdist_sha256: Some("0".repeat(64)),
            retrieved: Some("2026-12-21".into()),
            ..LibraryInfo::default()
        },
        options,
        input_licences: vec![InputLicence {
            name: "invented network".into(),
            licence: "CC BY 4.0".into(),
            note: None,
        }],
        csv: true,
        overwrite: false,
        created: FIXED.into(),
        deterministic: true,
    };
    write_bundle(dir, spec, &links, &stats, &[]).unwrap();
}

/// A fresh bundle in a temporary folder that the test owns.
fn bundle() -> tempfile::TempDir {
    let d = tempfile::tempdir().unwrap();
    write_fixture_bundle(d.path());
    d
}

fn manifest_value(dir: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join("manifest.json")).unwrap()).unwrap()
}

fn save_manifest(dir: &Path, m: &Value) {
    std::fs::write(
        dir.join("manifest.json"),
        serde_json::to_string_pretty(m).unwrap(),
    )
    .unwrap();
}

/// Make the manifest's entry for `file` match the file on disk (bytes and sha256), so that a test changes only what
/// it means to change.
fn refresh_output(dir: &Path, file: &str) {
    let bytes = std::fs::read(dir.join(file)).unwrap();
    let sha = sha256_hex(&bytes);
    let mut m = manifest_value(dir);
    for o in m["outputs"].as_array_mut().unwrap() {
        if o["file"] == file {
            o["bytes"] = json!(bytes.len());
            o["sha256"] = json!(sha);
        }
    }
    save_manifest(dir, &m);
}

fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    let mut h = Sha256::new();
    h.update(bytes);
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

fn codes(r: &CheckReport, severity: Severity) -> Vec<&'static str> {
    r.findings
        .iter()
        .filter(|f| f.severity == severity)
        .map(|f| f.code)
        .collect()
}

/// The report has an error with this code.
fn has_error(r: &CheckReport, code: &str) -> bool {
    r.findings
        .iter()
        .any(|f| f.severity == Severity::Error && f.code == code)
}

fn assert_refused(r: &CheckReport, code: &str) {
    assert!(!r.ok, "must not pass: {:?}", r.findings);
    assert!(
        has_error(r, code),
        "expected an error `{code}`, got {:?}",
        r.findings
    );
}

#[test]
fn a_bundle_written_by_the_writer_passes() {
    let d = bundle();
    let r = check_bundle(d.path());
    assert!(r.ok, "{:?}", r.findings);
    assert!(r.findings.is_empty(), "{:?}", r.findings);
}

#[test]
fn a_missing_folder_or_manifest_is_a_finding() {
    let r = check_bundle(Path::new("/nonexistent/ptmlink-check-test"));
    assert_refused(&r, "bundle.missing");

    let d = bundle();
    std::fs::remove_file(d.path().join("manifest.json")).unwrap();
    assert_refused(&check_bundle(d.path()), "manifest.missing");
}

#[test]
fn invalid_json_in_the_manifest_is_a_finding() {
    let d = bundle();
    std::fs::write(d.path().join("manifest.json"), "{\"format\": ").unwrap();
    assert_refused(&check_bundle(d.path()), "manifest.unreadable");
}

#[test]
fn a_wrong_format_string_fails_the_schema() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    m["format"] = json!("ptmlink-links/2");
    save_manifest(d.path(), &m);
    let r = check_bundle(d.path());
    assert_refused(&r, "manifest.schema");
    assert!(
        r.findings.iter().any(|f| f.message.contains("/format")),
        "{:?}",
        r.findings
    );
}

#[test]
fn a_manifest_field_of_the_wrong_type_fails_the_schema() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    m["counts"]["links"]["kept"] = json!("many");
    save_manifest(d.path(), &m);
    assert_refused(&check_bundle(d.path()), "manifest.schema");
}

#[test]
fn a_flipped_byte_in_links_parquet_is_a_sha256_mismatch() {
    let d = bundle();
    let p = d.path().join("links.parquet");
    let mut bytes = std::fs::read(&p).unwrap();
    let i = bytes.len() / 2;
    bytes[i] ^= 0x01;
    std::fs::write(&p, bytes).unwrap();
    assert_refused(&check_bundle(d.path()), "file.sha256");
}

#[test]
fn a_deleted_edges_parquet_is_a_missing_file() {
    let d = bundle();
    std::fs::remove_file(d.path().join("edges.parquet")).unwrap();
    assert_refused(&check_bundle(d.path()), "file.missing");
}

#[test]
fn an_output_missing_from_the_manifest_is_a_finding() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    m["outputs"]
        .as_array_mut()
        .unwrap()
        .retain(|o| o["file"] != "sites.csv");
    save_manifest(d.path(), &m);
    assert_refused(&check_bundle(d.path()), "outputs.incomplete");
}

#[test]
fn a_truncated_parquet_file_is_a_finding_not_a_panic() {
    let d = bundle();
    let p = d.path().join("edges.parquet");
    let bytes = std::fs::read(&p).unwrap();
    std::fs::write(&p, &bytes[..bytes.len() / 2]).unwrap();
    refresh_output(d.path(), "edges.parquet");
    let r = check_bundle(d.path());
    assert_refused(&r, "parquet.unreadable");
}

#[test]
fn a_wrong_column_dtype_is_a_finding() {
    let d = bundle();
    // links.parquet with input_row as Int64 instead of UInt32, same name and order.
    let p = d.path().join("links.parquet");
    let f = std::fs::File::open(&p).unwrap();
    let reader = ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .build()
        .unwrap();
    let batches: Vec<RecordBatch> = reader.map(Result::unwrap).collect();
    let mut fields: Vec<Field> = batches[0]
        .schema()
        .fields()
        .iter()
        .map(|f| f.as_ref().clone())
        .collect();
    let last = fields.len() - 1;
    fields[last] = Field::new("input_row", DataType::Int64, false);
    let schema = Arc::new(Schema::new(fields));
    let out = std::fs::File::create(&p).unwrap();
    let mut w = ArrowWriter::try_new(out, schema.clone(), None).unwrap();
    for b in &batches {
        let mut cols = b.columns().to_vec();
        let ids = cols[last]
            .as_any()
            .downcast_ref::<UInt32Array>()
            .unwrap()
            .values()
            .iter()
            .map(|v| i64::from(*v))
            .collect::<Vec<_>>();
        cols[last] = Arc::new(Int64Array::from(ids));
        w.write(&RecordBatch::try_new(schema.clone(), cols).unwrap())
            .unwrap();
    }
    w.close().unwrap();
    refresh_output(d.path(), "links.parquet");
    assert_refused(&check_bundle(d.path()), "parquet.columns");
}

#[test]
fn a_links_count_that_disagrees_with_the_rows_is_a_finding() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    let kept = m["counts"]["links"]["kept"].as_i64().unwrap();
    m["counts"]["links"]["kept"] = json!(kept + 1);
    save_manifest(d.path(), &m);
    assert_refused(&check_bundle(d.path()), "counts.identity");
}

#[test]
fn an_edges_count_that_disagrees_with_the_rows_is_a_finding() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    let w = m["counts"]["edges"]["written"].as_i64().unwrap();
    m["counts"]["edges"]["written"] = json!(w + 1);
    save_manifest(d.path(), &m);
    let r = check_bundle(d.path());
    assert_refused(&r, "counts.rows");
}

#[test]
fn a_site_count_that_disagrees_with_sites_csv_is_a_finding() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    let read = m["counts"]["sites"]["read"].as_i64().unwrap();
    m["counts"]["sites"]["read"] = json!(read + 1);
    save_manifest(d.path(), &m);
    assert_refused(&check_bundle(d.path()), "counts.identity");
}

#[test]
fn a_sites_csv_row_removed_is_a_finding() {
    let d = bundle();
    let p = d.path().join("sites.csv");
    let text = std::fs::read_to_string(&p).unwrap();
    let mut lines: Vec<&str> = text.lines().collect();
    lines.remove(1);
    std::fs::write(&p, lines.join("\n") + "\n").unwrap();
    refresh_output(d.path(), "sites.csv");
    assert_refused(&check_bundle(d.path()), "counts.rows");
}

#[test]
fn the_kinase_library_licence_must_be_stated_when_scores_are_present() {
    let d = bundle();
    let mut m = manifest_value(d.path());
    m["licences"]["licences"] = json!(["CC BY 4.0"]);
    m["licences"]["notes"] = json!(["nothing about the scores"]);
    save_manifest(d.path(), &m);
    assert_refused(&check_bundle(d.path()), "licence.kinase_library");
}

#[test]
fn an_unexpected_file_in_the_folder_is_a_warning_only() {
    let d = bundle();
    std::fs::write(d.path().join("notes.txt"), "hello").unwrap();
    let r = check_bundle(d.path());
    assert!(r.ok, "{:?}", r.findings);
    assert_eq!(codes(&r, Severity::Warning), vec!["bundle.extra_file"]);
}

#[test]
fn damage_never_panics() {
    // Every file of the bundle, in turn: emptied, replaced by garbage, or truncated. The check must return a
    // report that is not ok, with no panic.
    for name in [
        "links.parquet",
        "links.csv",
        "edges.parquet",
        "sites.csv",
        "manifest.json",
    ] {
        for damage in ["empty", "garbage", "half"] {
            let d = bundle();
            let p = d.path().join(name);
            let bytes = std::fs::read(&p).unwrap();
            let new: Vec<u8> = match damage {
                "empty" => Vec::new(),
                "garbage" => vec![0xff; 97],
                _ => bytes[..bytes.len() / 2].to_vec(),
            };
            std::fs::write(&p, new).unwrap();
            let r = check_bundle(d.path());
            assert!(!r.ok, "{name} {damage}: {:?}", r.findings);
        }
    }
}

/// A named change to a manifest.
type Change = (&'static str, fn(&mut Value));

#[test]
fn the_manifest_shape_agrees_with_the_json_schema() {
    // `check_bundle` validates the manifest with an in-crate shape (the JSON Schema validator is a dev-dependency).
    // On every change below, the two must agree: both accept, or both refuse.
    let schema: Value = serde_json::from_str(
        &std::fs::read_to_string(root().join("schema/manifest.schema.json")).unwrap(),
    )
    .unwrap();
    let v = jsonschema::validator_for(&schema).unwrap();
    let d = bundle();
    let good = manifest_value(d.path());
    let changes: Vec<Change> = vec![
        ("unchanged", |_| {}),
        ("format", |m| m["format"] = json!("ptmlink-links/2")),
        ("extra key", |m| m["surprise"] = json!(1)),
        ("missing citations", |m| {
            m.as_object_mut().unwrap().remove("citations");
        }),
        ("kept as text", |m| {
            m["counts"]["links"]["kept"] = json!("many")
        }),
        ("negative kept", |m| {
            m["counts"]["links"]["kept"] = json!(-1)
        }),
        ("commit not hex", |m| {
            m["ptmlink"]["git_commit"] = json!("abc")
        }),
        ("created shape", |m| {
            m["created"] = json!("2026-12-21 12:00:00")
        }),
        ("shape enum", |m| {
            m["inputs"]["sites"]["shape"] = json!("csv")
        }),
        ("output file", |m| {
            m["outputs"][0]["file"] = json!("other.parquet")
        }),
        ("boolean as text", |m| {
            m["licences"]["non_commercial"] = json!("yes")
        }),
        ("negative timing", |m| m["timings"] = json!({"score": -1.0})),
        ("sequences as number", |m| {
            m["inputs"]["sequences"] = json!(5)
        }),
        ("warning kind", |m| {
            m["inputs"]["library"]["warnings"] =
                json!([{"kind": "other", "subject": "x", "reason": "y"}])
        }),
        ("licence changed", |m| {
            m["inputs"]["library"]["licence"] = json!("MIT")
        }),
        ("short sha256", |m| {
            m["inputs"]["sites"]["sha256"] = json!("abc")
        }),
        ("citation without doi", |m| {
            m["citations"][0].as_object_mut().unwrap().remove("doi");
        }),
    ];
    for (name, change) in changes {
        let mut m = good.clone();
        change(&mut m);
        let by_schema = v.is_valid(&m);
        let by_shape = ptmlink::io::check::manifest_errors(&m).is_empty();
        assert_eq!(
            by_schema,
            by_shape,
            "{name}: schema says valid={by_schema}, the shape says valid={by_shape}: {:?}",
            ptmlink::io::check::manifest_errors(&m)
        );
    }
    assert!(v.is_valid(&good) && ptmlink::io::check::manifest_errors(&good).is_empty());
}
