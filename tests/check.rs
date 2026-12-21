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
    write_fixture_bundle_with(dir, false)
}

/// With `shared`, FAKB shares FAKA's accession and FAKY2 FAKY1's (invented, set in memory): links collapse to edges.
fn write_fixture_bundle_with(dir: &Path, shared: bool) {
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
    let (mut links, stats) = score(&cache, &sites, &options, &ScoreControl::default()).unwrap();
    if shared {
        let mut kinases = (*links.kinases).clone();
        for k in &mut kinases {
            match k.matrix.as_str() {
                "FAKB" => k.enzyme_id = "Q0FAK1".into(),
                "FAKY2" => k.enzyme_id = "Q0FAK4".into(),
                _ => {}
            }
        }
        links.kinases = Arc::new(kinases);
    }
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

/// A bundle whose links collapse to fewer edges.
fn bundle_with_shared_accessions() -> tempfile::TempDir {
    let d = tempfile::tempdir().unwrap();
    write_fixture_bundle_with(d.path(), true);
    d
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
        ("generator name", |m| {
            m["generator"]["name"] = json!("other")
        }),
        ("generator missing", |m| {
            m.as_object_mut().unwrap().remove("generator");
        }),
        ("score_kind", |m| m["edges"]["score_kind"] = json!("rank")),
        ("edges block missing", |m| {
            m.as_object_mut().unwrap().remove("edges");
        }),
        ("collapsed as text", |m| {
            m["counts"]["edges"]["collapsed"] = json!("x")
        }),
        ("commit not hex", |m| {
            m["generator"]["git_commit"] = json!("abc")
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

// ---- Content checks (phase 4+5 review I2): a bundle edited and then re-hashed must still fail. --------------------
//
// Each test changes one thing in a valid bundle, makes the manifest's bytes and sha256 match the edited file again
// (`refresh_output`), and requires `check` to refuse it with the named code.

use arrow_array::{ArrayRef, Float64Array, Int8Array, StringArray};

/// Replace column `name` of every batch of a parquet file with `f(column)`, then re-hash the file in the manifest.
fn edit_column(dir: &Path, file: &str, name: &str, f: impl Fn(&ArrayRef) -> ArrayRef) {
    edit_batches(dir, file, |b| {
        let schema = b.schema();
        let i = schema.index_of(name).unwrap();
        let mut cols = b.columns().to_vec();
        cols[i] = f(&cols[i]);
        RecordBatch::try_new(schema, cols).unwrap()
    });
}

fn edit_batches(dir: &Path, file: &str, f: impl Fn(&RecordBatch) -> RecordBatch) {
    let p = dir.join(file);
    let reader = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&p).unwrap())
        .unwrap()
        .build()
        .unwrap();
    let batches: Vec<RecordBatch> = reader.map(Result::unwrap).collect();
    let schema = batches[0].schema();
    let mut w = ArrowWriter::try_new(std::fs::File::create(&p).unwrap(), schema, None).unwrap();
    for b in &batches {
        w.write(&f(b)).unwrap();
    }
    w.close().unwrap();
    refresh_output(dir, file);
}

fn all_strings(value: &'static str) -> impl Fn(&ArrayRef) -> ArrayRef {
    move |c| Arc::new(StringArray::from(vec![value; c.len()]))
}

/// Replace row `i` of a string column.
fn set_string(i: usize, value: &'static str) -> impl Fn(&ArrayRef) -> ArrayRef {
    move |c| {
        let a = c.as_any().downcast_ref::<StringArray>().unwrap();
        let v: Vec<Option<&str>> = (0..a.len())
            .map(|k| {
                if k == i {
                    Some(value)
                } else {
                    (!a.is_null(k)).then(|| a.value(k))
                }
            })
            .collect();
        Arc::new(StringArray::from(v))
    }
}

fn set_f64(i: usize, value: f64) -> impl Fn(&ArrayRef) -> ArrayRef {
    move |c| {
        let a = c.as_any().downcast_ref::<Float64Array>().unwrap();
        let v: Vec<Option<f64>> = (0..a.len())
            .map(|k| {
                if k == i {
                    Some(value)
                } else {
                    (!a.is_null(k)).then(|| a.value(k))
                }
            })
            .collect();
        Arc::new(Float64Array::from(v))
    }
}

fn set_u32(i: usize, value: u32) -> impl Fn(&ArrayRef) -> ArrayRef {
    move |c| {
        let a = c.as_any().downcast_ref::<UInt32Array>().unwrap();
        let v: Vec<Option<u32>> = (0..a.len())
            .map(|k| {
                if k == i {
                    Some(value)
                } else {
                    (!a.is_null(k)).then(|| a.value(k))
                }
            })
            .collect();
        Arc::new(UInt32Array::from(v))
    }
}

fn edit_text(dir: &Path, file: &str, f: impl Fn(&str) -> String) {
    let p = dir.join(file);
    let text = std::fs::read_to_string(&p).unwrap();
    std::fs::write(&p, f(&text)).unwrap();
    refresh_output(dir, file);
}

fn edit_manifest(dir: &Path, f: impl Fn(&mut Value)) {
    let mut m = manifest_value(dir);
    f(&mut m);
    save_manifest(dir, &m);
}

/// A re-hashed bundle with one edit must fail with `code`.
fn refuses(code: &str, edit: impl FnOnce(&Path)) {
    let d = bundle();
    edit(d.path());
    assert_refused(&check_bundle(d.path()), code);
}

#[test]
fn rehashed_edges_with_another_licence_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "licence", all_strings("MIT"))
    });
}

#[test]
fn rehashed_edges_with_sign_minus_one_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "sign", |c| {
            Arc::new(Int8Array::from(vec![-1i8; c.len()]))
        })
    });
}

#[test]
fn rehashed_edges_with_another_edge_type_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "edge_type", all_strings("tf->gene"))
    });
}

#[test]
fn rehashed_edges_with_another_evidence_class_source_db_or_reference_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "evidence_class", all_strings("curated"))
    });
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "source_db", all_strings("other"))
    });
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "reference", all_strings("doi:10.1/x"))
    });
}

#[test]
fn rehashed_edges_with_a_bad_target_id_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "target_id", set_string(0, "bad id"))
    });
}

#[test]
fn rehashed_edges_with_a_db_version_the_manifest_does_not_have_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "db_version", all_strings("9.9.9"))
    });
}

#[test]
fn rehashed_edges_with_a_changed_score_do_not_derive_from_the_links() {
    refuses("edges.derivation", |d| {
        edit_column(d, "edges.parquet", "score", set_f64(0, 0.0))
    });
}

#[test]
fn rehashed_edges_with_a_changed_enzyme_do_not_derive_from_the_links() {
    refuses("edges.derivation", |d| {
        edit_column(d, "edges.parquet", "source_id", set_string(0, "Q0OTHER"))
    });
}

#[test]
fn rehashed_edges_in_reverse_order_do_not_pair_with_the_links() {
    refuses("edges.derivation", |d| {
        edit_batches(d, "edges.parquet", |b| {
            let cols: Vec<ArrayRef> = b
                .columns()
                .iter()
                .map(|c| {
                    let n = c.len();
                    if let Some(a) = c.as_any().downcast_ref::<StringArray>() {
                        let v: Vec<Option<&str>> = (0..n)
                            .rev()
                            .map(|k| (!a.is_null(k)).then(|| a.value(k)))
                            .collect();
                        Arc::new(StringArray::from(v)) as ArrayRef
                    } else if let Some(a) = c.as_any().downcast_ref::<Float64Array>() {
                        let v: Vec<Option<f64>> = (0..n)
                            .rev()
                            .map(|k| (!a.is_null(k)).then(|| a.value(k)))
                            .collect();
                        Arc::new(Float64Array::from(v)) as ArrayRef
                    } else {
                        let a = c.as_any().downcast_ref::<Int8Array>().unwrap();
                        Arc::new(Int8Array::from(
                            (0..n).rev().map(|k| a.value(k)).collect::<Vec<_>>(),
                        )) as ArrayRef
                    }
                })
                .collect();
            RecordBatch::try_new(b.schema(), cols).unwrap()
        })
    });
}

#[test]
fn rehashed_links_with_a_percentile_out_of_range_fail() {
    refuses("links.values", |d| {
        edit_column(d, "links.parquet", "percentile", set_f64(0, 999.0))
    });
}

#[test]
fn rehashed_links_with_more_decimals_than_the_parity_mode_fail() {
    refuses("links.values", |d| {
        edit_column(d, "links.parquet", "log2_score", set_f64(0, 1.234_567))
    });
}

#[test]
fn rehashed_links_with_a_kin_type_that_is_not_one_fail() {
    refuses("links.values", |d| {
        edit_column(d, "links.parquet", "kin_type", set_string(0, "x"))
    });
}

#[test]
fn rehashed_links_with_a_kin_type_that_does_not_fit_the_residue_fail() {
    refuses("links.values", |d| {
        edit_column(d, "links.parquet", "kin_type", set_string(0, "tyrosine"))
    });
}

#[test]
fn rehashed_links_with_ranks_that_contradict_the_scores_fail() {
    // Rows 0 and 1 are the same site: the first has the better score and rank 1; give it the worse rank.
    refuses("links.values", |d| {
        edit_column(d, "links.parquet", "rank_score", set_u32(0, 3))
    });
    refuses("links.values", |d| {
        edit_column(d, "links.parquet", "rank_percentile", set_u32(1, 1))
    });
}

#[test]
fn rehashed_links_with_an_input_row_beyond_sites_csv_fail() {
    refuses("links.sites", |d| {
        edit_column(d, "links.parquet", "input_row", set_u32(0, 999_999))
    });
}

#[test]
fn rehashed_links_whose_site_id_differs_from_sites_csv_fail() {
    refuses("links.sites", |d| {
        edit_column(
            d,
            "links.parquet",
            "site_id",
            set_string(0, "Q0SEQ1-S-9-phospho"),
        )
    });
}

#[test]
fn rehashed_links_csv_with_other_content_fails() {
    refuses("links.csv", |d| {
        edit_text(d, "links.csv", |t| t.replacen("FAKA", "FAKX", 1))
    });
}

#[test]
fn rehashed_links_csv_with_a_row_removed_fails() {
    refuses("counts.rows", |d| {
        edit_text(d, "links.csv", |t| {
            let mut lines: Vec<&str> = t.lines().collect();
            lines.remove(1);
            lines.join("\n") + "\n"
        })
    });
}

#[test]
fn rehashed_sites_csv_with_a_changed_site_id_fails() {
    refuses("links.sites", |d| {
        edit_text(d, "sites.csv", |t| {
            t.replacen("Q0SEQ1-T-3-phospho", "Q0SEQ1-T-4-phospho", 1)
        })
    });
}

#[test]
fn rehashed_sites_csv_with_swapped_link_counts_fails() {
    // Rows 1 and 2 have 3 and 2 links; swapping them keeps the sum.
    refuses("sites.links", |d| {
        edit_text(d, "sites.csv", |t| {
            t.replacen("used,,,3\n1", "X", 0)
                .lines()
                .map(|l| {
                    if l.starts_with("1,Q0SEQ1-T-3") {
                        l.trim_end_matches('3').to_string() + "2"
                    } else if l.starts_with("2,Q0SEQ1-Y-5") {
                        l.trim_end_matches('2').to_string() + "3"
                    } else {
                        l.to_string()
                    }
                })
                .collect::<Vec<_>>()
                .join("\n")
                + "\n"
        })
    });
}

#[test]
fn a_manifest_with_other_citations_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["citations"][0]["doi"] = json!("10.1/other"))
    });
}

#[test]
fn a_manifest_with_another_scoring_mode_text_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["options"]["scoring_mode"] = json!("x"))
    });
}

#[test]
fn a_manifest_whose_parity_flag_contradicts_its_scoring_mode_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["options"]["parity"] = json!(false))
    });
}

#[test]
fn a_manifest_with_inconsistent_matrix_counts_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| {
            m["counts"]["matrices"]["ser_thr"]["total"] = json!(5)
        })
    });
}

#[test]
fn a_manifest_with_a_wrong_zero_link_count_fails() {
    refuses("counts.rows", |d| {
        edit_manifest(d, |m| m["counts"]["sites"]["zero_links"] = json!(7))
    });
}

#[test]
fn a_manifest_with_a_placeholder_input_hash_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| {
            m["inputs"]["sites"]["sha256"] = json!("0".repeat(64))
        })
    });
}

#[test]
fn a_manifest_with_a_version_that_is_not_one_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["generator"]["version"] = json!("9"))
    });
}

#[test]
fn a_manifest_with_reduced_licence_notes_or_no_redistribution_fails() {
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| {
            m["licences"]["notes"] = json!([m["licences"]["notes"][0].clone()])
        })
    });
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["licences"]["no_redistribution"] = json!(true))
    });
}

#[test]
fn a_manifest_that_claims_parity_for_an_unverified_library_fails() {
    // The fixture library is 0.0.0-invented: claiming parity with 1.8.0 for it is an overclaim.
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["options"]["parity_library_verified"] = json!(true))
    });
    // A library version changed to the target without the claim is also inconsistent.
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["inputs"]["library"]["version"] = json!("1.8.0"))
    });
}

#[test]
fn a_manifest_without_the_known_limits_or_with_them_changed_fails() {
    refuses("manifest.schema", |d| {
        edit_manifest(d, |m| {
            m["options"].as_object_mut().unwrap().remove("known_limits");
        })
    });
    refuses("manifest.constants", |d| {
        edit_manifest(d, |m| m["options"]["known_limits"] = json!(["none"]))
    });
}

#[test]
fn a_folder_of_unrelated_files_gives_a_capped_list_of_warnings() {
    let d = bundle();
    for i in 0..40 {
        std::fs::write(d.path().join(format!("extra{i:02}.txt")), "x").unwrap();
    }
    let r = check_bundle(d.path());
    assert!(r.ok, "{:?}", r.findings);
    let warnings = codes(&r, Severity::Warning);
    assert_eq!(warnings.len(), 11, "ten files and one summary line");
    assert!(
        r.findings
            .iter()
            .any(|f| f.message.contains("and 30 more files")),
        "{:?}",
        r.findings
    );
}

// ---- Owner v0.1 changes: score_kind, deduplicated edges, source_db, generator (tamper tests, re-hashed). -----------

/// The rows `idx` of a batch of edges (strings, float64 and int8 columns), in that order.
fn take_rows(b: &RecordBatch, idx: &[usize]) -> RecordBatch {
    let cols: Vec<ArrayRef> = b
        .columns()
        .iter()
        .map(|c| {
            if let Some(a) = c.as_any().downcast_ref::<StringArray>() {
                let v: Vec<Option<&str>> = idx
                    .iter()
                    .map(|&k| (!a.is_null(k)).then(|| a.value(k)))
                    .collect();
                Arc::new(StringArray::from(v)) as ArrayRef
            } else if let Some(a) = c.as_any().downcast_ref::<Float64Array>() {
                let v: Vec<Option<f64>> = idx
                    .iter()
                    .map(|&k| (!a.is_null(k)).then(|| a.value(k)))
                    .collect();
                Arc::new(Float64Array::from(v)) as ArrayRef
            } else {
                let a = c.as_any().downcast_ref::<Int8Array>().unwrap();
                Arc::new(Int8Array::from(
                    idx.iter().map(|&k| a.value(k)).collect::<Vec<_>>(),
                )) as ArrayRef
            }
        })
        .collect();
    RecordBatch::try_new(b.schema(), cols).unwrap()
}

#[test]
fn a_shared_accession_bundle_passes() {
    let d = bundle_with_shared_accessions();
    let r = check_bundle(d.path());
    assert!(r.ok, "{:?}", r.findings);
    let m = manifest_value(d.path());
    assert!(m["counts"]["edges"]["collapsed"].as_u64().unwrap() > 0);
}

#[test]
fn rehashed_edges_with_another_score_kind_fail() {
    refuses("edges.values", |d| {
        edit_column(d, "edges.parquet", "score_kind", all_strings("probability"))
    });
}

#[test]
fn a_manifest_with_another_score_kind_fails() {
    let d = bundle();
    edit_manifest(d.path(), |m| {
        m["edges"]["score_kind"] = json!("probability")
    });
    assert!(!check_bundle(d.path()).ok);
}

#[test]
fn rehashed_edges_with_a_changed_source_db_fail() {
    refuses("edges.values", |d| {
        edit_column(
            d,
            "edges.parquet",
            "source_db",
            all_strings("ptmlink:kinase_library"),
        )
    });
}

#[test]
fn a_manifest_with_another_source_db_or_dedup_rule_fails() {
    for edit in [
        (|m: &mut Value| m["edges"]["source_db"] = json!("ptmlink:kinase_library"))
            as fn(&mut Value),
        |m| m["edges"]["dedup_rule"] = json!("keep the lowest"),
    ] {
        let d = bundle();
        edit_manifest(d.path(), edit);
        assert_refused(&check_bundle(d.path()), "manifest.constants");
    }
}

#[test]
fn a_manifest_with_a_wrong_generator_fails() {
    let d = bundle();
    edit_manifest(d.path(), |m| m["generator"]["name"] = json!("other-tool"));
    assert!(!check_bundle(d.path()).ok);
    let d = bundle();
    edit_manifest(d.path(), |m| m["generator"]["version"] = json!("x"));
    assert_refused(&check_bundle(d.path()), "manifest.constants");
}

#[test]
fn rehashed_edges_with_a_duplicate_pair_fail() {
    // Duplicate the first row of edges.parquet (and keep the manifest's rows in step): the pair appears twice.
    refuses("edges.derivation", |d| {
        edit_batches(d, "edges.parquet", |b| {
            let idx: Vec<usize> = std::iter::once(0).chain(0..b.num_rows()).collect();
            take_rows(b, &idx)
        });
        edit_manifest(d, |m| {
            let w = m["counts"]["edges"]["written"].as_u64().unwrap();
            m["counts"]["edges"]["written"] = json!(w + 1);
            for o in m["outputs"].as_array_mut().unwrap() {
                if o["file"] == "edges.parquet" {
                    o["rows"] = json!(w + 1);
                }
            }
        });
    });
}

#[test]
fn rehashed_edges_without_the_best_edge_of_a_collapsed_pair_fail() {
    // Replace the winner's score by another link's (a lower one): the edge is no longer the best link of its pair.
    let d = bundle_with_shared_accessions();
    edit_column(d.path(), "edges.parquet", "score", set_f64(0, -1.0));
    assert_refused(&check_bundle(d.path()), "edges.derivation");
}

#[test]
fn rehashed_edges_with_the_best_edge_removed_fail() {
    let d = bundle_with_shared_accessions();
    edit_batches(d.path(), "edges.parquet", |b| {
        take_rows(b, &(1..b.num_rows()).collect::<Vec<_>>())
    });
    let r = check_bundle(d.path());
    assert!(!r.ok);
    assert!(
        has_error(&r, "edges.derivation") || has_error(&r, "counts.rows"),
        "{:?}",
        r.findings
    );
}

#[test]
fn counts_that_forget_the_collapsed_links_fail() {
    let d = bundle_with_shared_accessions();
    edit_manifest(d.path(), |m| m["counts"]["edges"]["collapsed"] = json!(0));
    assert_refused(&check_bundle(d.path()), "counts.identity");
}
