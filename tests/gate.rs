//! The expression gate (task 9.1), on the INVENTED fake library, sites and sequences. No Kinase Library value, no real
//! proteome, no network access.
//!
//! The reader tests come first (the strict single-column input), then the gate on links, the manifest block, the
//! checks, the CLI and determinism.

use ptmlink::expression::{ExpressionError, ExpressionTable};
use std::path::{Path, PathBuf};

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

fn read(name: &str, text: &str) -> Result<ExpressionTable, ExpressionError> {
    let d = tempfile::tempdir().unwrap();
    let p = write(d.path(), name, text);
    ExpressionTable::read(&p)
}

// ---- the reader ----------------------------------------------------------------------------------------------------

#[test]
fn a_valid_csv_tsv_and_txt_are_read() {
    for name in ["e.csv", "e.tsv", "e.txt", "e"] {
        let t = read(name, "uniprot\nQ0FAK1\nQ0FAK3\n").unwrap();
        assert_eq!(t.len(), 2, "{name}");
        assert!(t.contains("Q0FAK1") && t.contains("Q0FAK3") && !t.contains("Q0FAK2"));
        assert_eq!((t.rows_read(), t.duplicates()), (2, 0));
        assert_eq!(t.sha256().len(), 64);
    }
}

#[test]
fn crlf_bom_blank_lines_and_the_canonical_isoform_are_accepted() {
    let t = read(
        "e.csv",
        "\u{feff}\r\nuniprot\r\nQ0FAK1-1\r\n\r\n Q0FAK2 \r\n",
    )
    .unwrap();
    assert!(t.contains("Q0FAK1") && t.contains("Q0FAK2"));
    assert_eq!(t.len(), 2);
}

#[test]
fn a_numbered_isoform_is_its_protein_as_in_ptmweave() {
    // ptmweave's id rules (`isoform`): a protein `ACC-n` is the protein `ACC`, whatever `n` (owner, 2026-12-24).
    let t = read("e.csv", "uniprot\nQ0FAK1-2\nQ0FAK2-11\nQ0FAK2\n").unwrap();
    assert!(t.contains("Q0FAK1") && t.contains("Q0FAK2"));
    assert!(!t.contains("Q0FAK1-2"));
    assert_eq!((t.len(), t.duplicates()), (2, 1));
}

#[test]
fn the_header_must_be_exactly_uniprot() {
    for header in ["UniProt", "accession", "Uniprot", "id", "Q0FAK1"] {
        let e = read("e.csv", &format!("{header}\nQ0FAK1\n")).unwrap_err();
        assert!(
            matches!(&e, ExpressionError::Header { found, .. } if found == header),
            "{header}: {e}"
        );
        assert!(e.to_string().contains("uniprot"), "{e}");
    }
}

#[test]
fn another_column_or_a_second_cell_is_an_error() {
    let e = read("e.csv", "uniprot,gene\nQ0FAK1,FAKA\n").unwrap_err();
    assert!(
        matches!(e, ExpressionError::ExtraColumn { line: 1, .. }),
        "{e}"
    );
    let e = read("e.tsv", "uniprot\tintensity\nQ0FAK1\t3\n").unwrap_err();
    assert!(matches!(e, ExpressionError::ExtraColumn { line: 1, .. }));
    // A data row with a second cell, header fine.
    let e = read("e.csv", "uniprot\nQ0FAK1\nQ0FAK2,1.5\n").unwrap_err();
    assert!(
        matches!(e, ExpressionError::ExtraColumn { line: 3, .. }),
        "{e}"
    );
}

#[test]
fn invalid_accessions_refuse_the_file_and_name_every_line() {
    let e = read("e.csv", "uniprot\nQ0FAK1\nnot-an-acc\nQ0FAK2-X\n\nP1\n").unwrap_err();
    let ExpressionError::Invalid { total, listed, .. } = &e else {
        panic!("{e}")
    };
    assert_eq!(*total, 3);
    let lines: Vec<usize> = listed.iter().map(|b| b.line).collect();
    assert_eq!(lines, [3, 4, 6]);
    let reasons: Vec<&str> = listed.iter().map(|b| b.reason).collect();
    assert_eq!(reasons[1], "not_accession");
    let text = e.to_string();
    assert!(text.contains("line 3") && text.contains("line 6"), "{text}");
}

#[test]
fn duplicates_are_merged_and_counted() {
    let t = read("e.csv", "uniprot\nQ0FAK1\nQ0FAK2\nQ0FAK1\nQ0FAK1-1\n").unwrap();
    assert_eq!((t.len(), t.rows_read(), t.duplicates()), (2, 4, 2));
}

#[test]
fn an_empty_file_or_one_without_accessions_is_refused() {
    assert!(matches!(
        read("e.csv", "").unwrap_err(),
        ExpressionError::Empty { .. }
    ));
    assert!(matches!(
        read("e.csv", "\n  \n").unwrap_err(),
        ExpressionError::Empty { .. }
    ));
    let e = read("e.csv", "uniprot\n").unwrap_err();
    assert!(matches!(e, ExpressionError::NoAccessions { .. }), "{e}");
}

#[test]
fn a_file_that_is_not_text_is_refused() {
    let d = tempfile::tempdir().unwrap();
    let p = d.path().join("e.csv");
    std::fs::write(&p, [0xff, 0xfe, 0x00]).unwrap();
    assert!(matches!(
        ExpressionTable::read(&p).unwrap_err(),
        ExpressionError::NotText { .. }
    ));
    assert!(matches!(
        ExpressionTable::read(&d.path().join("missing.csv")).unwrap_err(),
        ExpressionError::Io { .. }
    ));
}

fn parquet(path: &Path, columns: Vec<(&str, Vec<Option<&str>>)>) {
    use arrow_array::{ArrayRef, RecordBatch, StringArray};
    use parquet::arrow::ArrowWriter;
    let arrays: Vec<(&str, ArrayRef)> = columns
        .into_iter()
        .map(|(n, v)| (n, std::sync::Arc::new(StringArray::from(v)) as ArrayRef))
        .collect();
    let batch = RecordBatch::try_from_iter(arrays).unwrap();
    let mut w =
        ArrowWriter::try_new(std::fs::File::create(path).unwrap(), batch.schema(), None).unwrap();
    w.write(&batch).unwrap();
    w.close().unwrap();
}

#[test]
fn parquet_with_the_single_column_is_read() {
    let d = tempfile::tempdir().unwrap();
    let p = d.path().join("e.parquet");
    parquet(
        &p,
        vec![(
            "uniprot",
            vec![Some("Q0FAK1"), Some("Q0FAK1"), Some("Q0FAK2")],
        )],
    );
    let t = ExpressionTable::read(&p).unwrap();
    assert_eq!((t.len(), t.rows_read(), t.duplicates()), (2, 3, 1));
}

#[test]
fn parquet_with_another_column_a_wrong_name_or_a_null_is_refused() {
    let d = tempfile::tempdir().unwrap();
    let p = d.path().join("e.parquet");
    parquet(
        &p,
        vec![
            ("uniprot", vec![Some("Q0FAK1")]),
            ("gene", vec![Some("FAKA")]),
        ],
    );
    assert!(matches!(
        ExpressionTable::read(&p).unwrap_err(),
        ExpressionError::Columns { .. }
    ));
    parquet(&p, vec![("accession", vec![Some("Q0FAK1")])]);
    assert!(matches!(
        ExpressionTable::read(&p).unwrap_err(),
        ExpressionError::Columns { .. }
    ));
    parquet(&p, vec![("uniprot", vec![Some("Q0FAK1"), None])]);
    let e = ExpressionTable::read(&p).unwrap_err();
    let ExpressionError::Invalid { total, listed, .. } = &e else {
        panic!("{e}")
    };
    assert_eq!((*total, listed[0].line, listed[0].reason), (1, 2, "empty"));
}

// ---- the gate on links ------------------------------------------------------------------------------------------------

use arrow_array::{Array, ArrayRef, BooleanArray, RecordBatch, StringArray, UInt32Array};
use assert_cmd::Command;
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use ptmlink::context::ContextOptions;
use ptmlink::io::check::{CheckReport, Severity, check_bundle};
use ptmlink::pipeline::{ContextRequest, ErrorKind, ScoreRequest, run_context, run_score};
use ptmlink::progress::NoProgress;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::sync::Arc;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(rel)
}

fn request(cache: &Path, out: &Path, expressed: Option<&Path>) -> ScoreRequest {
    ScoreRequest {
        sites: fixture("sites/shape1.csv"),
        sites_label: None,
        sequences: Some(fixture("seq/invented.fasta")),
        sequences_label: None,
        library: Some(fixture("fake_kl")),
        library_version: "1.8.0".into(),
        cache: Some(cache.to_path_buf()),
        out: out.to_path_buf(),
        options: Default::default(),
        csv: true,
        overwrite: false,
        verify: false,
        context: ContextOptions::default(),
        expressed: expressed.map(Path::to_path_buf),
        expressed_label: None,
        calibration: None,
    }
}

/// A scored bundle with `list` as the expressed accessions (None: no gate).
fn run(d: &Path, name: &str, list: Option<&str>) -> PathBuf {
    let out = d.join(name);
    let expressed = list.map(|t| write(d, &format!("{name}-expressed.txt"), t));
    run_score(
        &request(&d.join("cache"), &out, expressed.as_deref()),
        &NoProgress,
    )
    .unwrap();
    out
}

const LIST: &str = "uniprot\nQ0FAK1\nQ0FAK3\nQ0FAK5\nQ0OTH1\n";

/// `(enzyme_id, input_row, gate)` of every link.
fn links(dir: &Path) -> Vec<(Option<String>, u32, Option<bool>)> {
    let f = std::fs::File::open(dir.join("links.parquet")).unwrap();
    let mut out = Vec::new();
    for b in ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .build()
        .unwrap()
    {
        let b = b.unwrap();
        let enzyme = b.column(1).as_any().downcast_ref::<StringArray>().unwrap();
        let row = b.column(9).as_any().downcast_ref::<UInt32Array>().unwrap();
        let gate = b
            .column(b.num_columns() - 1)
            .as_any()
            .downcast_ref::<BooleanArray>();
        for i in 0..b.num_rows() {
            out.push((
                (!enzyme.is_null(i)).then(|| enzyme.value(i).to_string()),
                row.value(i),
                gate.and_then(|g| (!g.is_null(i)).then(|| g.value(i))),
            ));
        }
    }
    out
}

fn manifest(dir: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join("manifest.json")).unwrap()).unwrap()
}

fn assert_ok(r: &CheckReport) {
    assert!(r.ok, "{:?}", r.findings);
}

#[test]
fn gate_is_true_for_a_listed_kinase_and_false_for_an_unlisted_one() {
    let d = tempfile::tempdir().unwrap();
    let out = run(d.path(), "b", Some(LIST));
    let rows = links(&out);
    assert!(!rows.is_empty());
    for (enzyme, _, gate) in &rows {
        let want = matches!(enzyme.as_deref(), Some("Q0FAK1" | "Q0FAK3" | "Q0FAK5"));
        assert_eq!(*gate, Some(want), "{enzyme:?}");
    }
    // Both values occur on the fixture, so the test cannot pass by a constant.
    assert!(rows.iter().any(|r| r.2 == Some(true)) && rows.iter().any(|r| r.2 == Some(false)));
    assert_ok(&check_bundle(&out));
}

#[test]
fn nothing_is_dropped_or_changed_by_the_gate() {
    let d = tempfile::tempdir().unwrap();
    let with = run(d.path(), "with", Some(LIST));
    let without = run(d.path(), "without", None);
    let (a, b) = (links(&with), links(&without));
    assert_eq!(a.len(), b.len(), "the same number of links");
    assert!(
        a.iter().zip(&b).all(|(x, y)| x.0 == y.0 && x.1 == y.1),
        "the same links in the same order"
    );
    for f in ["edges.parquet", "sites.csv"] {
        assert_eq!(
            std::fs::read(with.join(f)).unwrap(),
            std::fs::read(without.join(f)).unwrap(),
            "{f} is unaffected by the gate"
        );
    }
    // links.csv: the same rows, one more column.
    let (cw, cn) = (
        std::fs::read_to_string(with.join("links.csv")).unwrap(),
        std::fs::read_to_string(without.join("links.csv")).unwrap(),
    );
    for (lw, ln) in cw.lines().zip(cn.lines()) {
        assert!(
            lw.starts_with(ln) && lw[ln.len()..].starts_with(','),
            "{lw} / {ln}"
        );
    }
    assert!(cw.lines().next().unwrap().ends_with(",gate"));
    // Without a list: no column and no block.
    let m = manifest(&without);
    assert!(m.get("gate").is_none());
    assert!(!cn.lines().next().unwrap().contains("gate"));
    let counts = |m: &Value| m["counts"].clone();
    assert_eq!(counts(&manifest(&with)), counts(&m));
}

fn copy_dir(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap() {
        let e = e.unwrap();
        let t = to.join(e.file_name());
        if e.file_type().unwrap().is_dir() {
            copy_dir(&e.path(), &t);
        } else {
            std::fs::copy(e.path(), t).unwrap();
        }
    }
}

#[test]
fn a_kinase_without_an_accession_has_a_null_gate_not_false() {
    let d = tempfile::tempdir().unwrap();
    let lib = d.path().join("lib");
    copy_dir(&fixture("fake_kl"), &lib);
    let kin = lib.join("kinase_data/kinome_information.tsv");
    let text = std::fs::read_to_string(&kin).unwrap();
    // FAKB: no accession. FAKC: an id that is not a canonical accession (invented).
    let text = text
        .replace("Q0FAK2", "")
        .replace("Q0FAK3", "NOT-AN-ACCESSION");
    std::fs::write(&kin, text).unwrap();
    let list = write(d.path(), "e.txt", "uniprot\nQ0FAK1\n");
    let out = d.path().join("out");
    let mut req = request(&d.path().join("cache"), &out, Some(&list));
    req.library = Some(lib);
    run_score(&req, &NoProgress).unwrap();
    let rows = links(&out);
    let by_enzyme = |e: Option<&str>| -> Vec<Option<bool>> {
        rows.iter()
            .filter(|r| r.0.as_deref() == e)
            .map(|r| r.2)
            .collect()
    };
    assert!(by_enzyme(Some("Q0FAK1")).iter().all(|g| *g == Some(true)));
    assert!(by_enzyme(Some("Q0FAK4")).iter().all(|g| *g == Some(false)));
    assert!(by_enzyme(Some("Q0FAK5")).iter().all(|g| *g == Some(false)));
    let no_id = by_enzyme(None);
    let bad_id = by_enzyme(Some("NOT-AN-ACCESSION"));
    assert!(!no_id.is_empty() && !bad_id.is_empty());
    assert!(no_id.iter().chain(&bad_id).all(|g| g.is_none()));
    let m = manifest(&out);
    let g = &m["gate"];
    assert_eq!(g["links"]["null"], json!(no_id.len() + bad_id.len()));
    assert_eq!(
        g["links"]["null_by_reason"]["no_enzyme_id"],
        json!(no_id.len())
    );
    assert_eq!(
        g["links"]["null_by_reason"]["enzyme_id_not_accession"],
        json!(bad_id.len())
    );
    // Kinome: FAKA, FAKY1, FAKY2 have accessions (Q0FAK1, Q0FAK4, Q0FAK5); Q0FAK1 is detected.
    assert_eq!(g["kinases"]["in_kinome"], json!(3));
    assert_eq!(g["kinases"]["detected"], json!(1));
    assert_eq!(g["kinases"]["not_detected"], json!(2));
    assert_eq!(g["kinases"]["without_accession"], json!(1));
    assert_eq!(g["kinases"]["invalid_accession"], json!(1));
    // A kinase id that is not an accession is a finding of the existing links and edges checks (it cannot be an edge
    // endpoint); the gate adds none.
    let r = check_bundle(&out);
    assert!(
        r.findings.iter().all(|f| !f.message.contains("gate")),
        "{:?}",
        r.findings
    );
    assert!(
        r.findings
            .iter()
            .all(|f| f.message.contains("NOT-AN-ACCESSION"))
    );
}

#[test]
fn the_manifest_block_counts_the_input_and_the_links() {
    let d = tempfile::tempdir().unwrap();
    let out = run(
        d.path(),
        "b",
        Some("uniprot\nQ0FAK1\nQ0FAK3\nQ0FAK5\nQ0OTH1\nQ0FAK1\nQ0FAK1-1\n"),
    );
    let m = manifest(&out);
    let g = &m["gate"];
    let rows = links(&out);
    let n = |v: Option<bool>| rows.iter().filter(|r| r.2 == v).count();
    assert_eq!(g["links"]["true"], json!(n(Some(true))));
    assert_eq!(g["links"]["false"], json!(n(Some(false))));
    assert_eq!(g["links"]["null"], json!(0));
    assert_eq!(g["links"]["null_by_reason"], json!({}));
    let e = &g["expressed"];
    assert_eq!(
        (
            &e["rows_read"],
            &e["accessions"],
            &e["duplicates"],
            &e["invalid"]
        ),
        (&json!(6), &json!(4), &json!(2), &json!(0))
    );
    assert_eq!(e["sha256"].as_str().unwrap().len(), 64);
    assert!(e["file"].as_str().unwrap().ends_with("b-expressed.txt"));
    assert_eq!(
        (
            &g["kinases"]["in_kinome"],
            &g["kinases"]["detected"],
            &g["kinases"]["not_detected"]
        ),
        (&json!(5), &json!(3), &json!(2))
    );
    assert!(g["note"].as_str().unwrap().contains("not evidence"));
    assert!(g["rule"].as_str().unwrap().contains("flag"));
    // The manifest validates against the packaged JSON schema.
    let schema: Value = serde_json::from_str(
        &std::fs::read_to_string(fixture("../../schema/manifest.schema.json")).unwrap(),
    )
    .unwrap();
    let v = jsonschema::validator_for(&schema).unwrap();
    let errs: Vec<_> = v.iter_errors(&m).map(|e| e.to_string()).collect();
    assert!(errs.is_empty(), "{errs:?}");
    let links_schema: Value = serde_json::from_str(
        &std::fs::read_to_string(fixture("../../schema/links.schema.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(
        links_schema["properties"]["gate"]["x-arrow-type"],
        "Boolean"
    );
    // A bad block is refused by the schema too.
    for change in [
        (|m: &mut Value| m["gate"]["links"]["null_by_reason"] = json!({"no_enzyme_id": 0}))
            as fn(&mut Value),
        |m| m["gate"]["surprise"] = json!(1),
        |m| m["gate"]["links"]["true"] = json!(-1),
        |m| m["gate"]["expressed"]["invalid"] = json!(-1),
    ] {
        let mut bad = m.clone();
        change(&mut bad);
        assert!(!v.is_valid(&bad));
    }
}

#[test]
fn a_list_that_names_no_kinase_warns_and_flags_every_link_false() {
    let d = tempfile::tempdir().unwrap();
    let list = write(d.path(), "e.txt", "uniprot\nQ0SEQ1\nQ0SEQ2\n");
    let out = d.path().join("out");
    let done = run_score(
        &request(&d.path().join("cache"), &out, Some(&list)),
        &NoProgress,
    )
    .unwrap();
    assert!(
        done.warnings
            .iter()
            .any(|w| w.contains("no kinase of the kinome")),
        "{:?}",
        done.warnings
    );
    assert!(links(&out).iter().all(|r| r.2 == Some(false)));
    assert_ok(&check_bundle(&out));
}

#[test]
fn a_bad_list_stops_the_run_before_anything_is_written() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    for (name, text, what) in [
        ("a.csv", "accession\nQ0FAK1\n", "uniprot"),
        (
            "b.csv",
            "uniprot,gene\nQ0FAK1,FAKA\n",
            "more than one column",
        ),
        ("c.csv", "uniprot\nQ0FAK1\nnope\n", "line 3"),
    ] {
        let list = write(d.path(), name, text);
        let e = run_score(
            &request(&d.path().join("cache"), &out, Some(&list)),
            &NoProgress,
        )
        .unwrap_err();
        assert_eq!(e.kind, ErrorKind::Input, "{name}");
        assert!(e.message.contains(what), "{}", e.message);
        assert!(e.hint.as_deref().unwrap_or("").contains("not evidence"));
        assert!(!out.join("manifest.json").exists());
    }
}

#[test]
fn a_list_inside_the_output_folder_is_refused() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("out");
    std::fs::create_dir_all(&out).unwrap();
    let list = write(&out, "expressed.txt", LIST);
    let mut req = request(&d.path().join("cache"), &out, Some(&list));
    req.overwrite = true;
    let e = run_score(&req, &NoProgress).unwrap_err();
    assert!(
        e.message.contains("inside the output folder"),
        "{}",
        e.message
    );
    assert!(list.exists());
}

#[test]
fn the_same_inputs_give_the_same_bytes() {
    let d = tempfile::tempdir().unwrap();
    let a = run(d.path(), "a", Some(LIST));
    let b = run(d.path(), "b", Some(LIST));
    for f in ["links.parquet", "links.csv", "edges.parquet", "sites.csv"] {
        assert_eq!(
            std::fs::read(a.join(f)).unwrap(),
            std::fs::read(b.join(f)).unwrap(),
            "{f}"
        );
    }
    let strip = |mut m: Value| {
        m["created"] = Value::Null;
        m["timings"] = Value::Null;
        m["gate"]["expressed"]["file"] = Value::Null;
        m["outputs"] = Value::Null;
        m
    };
    assert_eq!(strip(manifest(&a)), strip(manifest(&b)));
    // The order of the list does not matter.
    let c = run(
        d.path(),
        "c",
        Some("uniprot\nQ0OTH1\nQ0FAK5\nQ0FAK3\nQ0FAK1\n"),
    );
    assert_eq!(links(&a), links(&c));
}

// ---- ptmlink context on a bundle with a gate ----------------------------------------------------------------------

#[test]
fn context_keeps_the_gate_last() {
    let d = tempfile::tempdir().unwrap();
    let parent = run(d.path(), "parent", Some(LIST));
    let out = d.path().join("ctx");
    let req = ContextRequest {
        bundle: parent.clone(),
        out: out.clone(),
        overwrite: false,
        context: ContextOptions {
            omnipath: Some(fixture("networks/context/omnipath")),
            rwr: Some(ptmlink::context::RwrParams::new(0.3, 1e-12, 10_000).unwrap()),
            ..ContextOptions::default()
        },
    };
    run_context(&req, &NoProgress).unwrap();
    assert_ok(&check_bundle(&out));
    assert_eq!(links(&parent), links(&out));
    let f = std::fs::File::open(out.join("links.parquet")).unwrap();
    let names: Vec<String> = ParquetRecordBatchReaderBuilder::try_new(f)
        .unwrap()
        .schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect();
    assert_eq!(names[10], "context_omnipath");
    assert_eq!(names[13], "context_string_dc");
    assert_eq!(names[14], "gate");
    assert_eq!(manifest(&parent)["gate"], manifest(&out)["gate"]);
    let csv = std::fs::read_to_string(out.join("links.csv")).unwrap();
    assert!(
        csv.lines()
            .next()
            .unwrap()
            .ends_with("context_string_dc,gate")
    );
}

// ---- ptmlink check ---------------------------------------------------------------------------------------------------

fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

fn save_manifest(dir: &Path, m: &Value) {
    std::fs::write(
        dir.join("manifest.json"),
        serde_json::to_string_pretty(m).unwrap(),
    )
    .unwrap();
}

/// Make the manifest's entry for `file` match the file on disk, so a test changes only what it means to change.
fn refresh_output(dir: &Path, file: &str) {
    let bytes = std::fs::read(dir.join(file)).unwrap();
    let mut m = manifest(dir);
    for o in m["outputs"].as_array_mut().unwrap() {
        if o["file"] == file {
            o["bytes"] = json!(bytes.len());
            o["sha256"] = json!(sha256_hex(&bytes));
        }
    }
    save_manifest(dir, &m);
}

fn edit_manifest(dir: &Path, f: impl Fn(&mut Value)) {
    let mut m = manifest(dir);
    f(&mut m);
    save_manifest(dir, &m);
}

/// Rewrite the last column of links.parquet (the gate) with `f`, then refresh the manifest's hash of the file.
fn edit_gate(dir: &Path, f: impl Fn(Vec<Option<bool>>) -> Vec<Option<bool>>) {
    let path = dir.join("links.parquet");
    let reader =
        ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&path).unwrap()).unwrap();
    let schema = reader.schema().clone();
    let batches: Vec<RecordBatch> = reader.build().unwrap().map(|b| b.unwrap()).collect();
    let last = schema.fields().len() - 1;
    let mut w =
        ArrowWriter::try_new(std::fs::File::create(&path).unwrap(), schema.clone(), None).unwrap();
    for b in batches {
        let g = b
            .column(last)
            .as_any()
            .downcast_ref::<BooleanArray>()
            .unwrap();
        let values: Vec<Option<bool>> = (0..g.len())
            .map(|i| (!g.is_null(i)).then(|| g.value(i)))
            .collect();
        let mut cols: Vec<ArrayRef> = b.columns().to_vec();
        cols[last] = Arc::new(BooleanArray::from(f(values)));
        w.write(&RecordBatch::try_new(schema.clone(), cols).unwrap())
            .unwrap();
    }
    w.close().unwrap();
    refresh_output(dir, "links.parquet");
}

fn refused(r: &CheckReport, code: &str) {
    assert!(!r.ok, "must not pass: {:?}", r.findings);
    assert!(
        r.findings
            .iter()
            .any(|f| f.severity == Severity::Error && f.code == code),
        "expected `{code}`, got {:?}",
        r.findings
    );
}

fn gated() -> tempfile::TempDir {
    let d = tempfile::tempdir().unwrap();
    let out = run(d.path(), "b", Some(LIST));
    // Move the bundle up so the temp folder is the bundle.
    let keep = tempfile::tempdir().unwrap();
    copy_dir(&out, keep.path());
    keep
}

#[test]
fn an_intact_gated_bundle_passes_the_check() {
    assert_ok(&check_bundle(gated().path()));
}

#[test]
fn a_rehashed_flipped_gate_value_fails() {
    // One kinase now has both values, and the counts no longer match.
    let d = gated();
    edit_gate(d.path(), |mut v| {
        let first = v.iter().position(|x| *x == Some(true)).unwrap();
        v[first] = Some(false);
        v
    });
    let r = check_bundle(d.path());
    refused(&r, "links.values");
    refused(&r, "counts.rows");
}

#[test]
fn a_rehashed_gate_without_a_kinase_accession_value_fails() {
    // Every gate null although the kinases have accessions.
    let d = gated();
    edit_gate(d.path(), |v| vec![None; v.len()]);
    let r = check_bundle(d.path());
    refused(&r, "links.values");
}

#[test]
fn rehashed_manifest_counts_that_disagree_with_the_links_fail() {
    for (name, change) in [
        (
            "true",
            (|m: &mut Value| {
                let t = m["gate"]["links"]["true"].as_u64().unwrap();
                m["gate"]["links"]["true"] = json!(t + 1);
                let f = m["gate"]["links"]["false"].as_u64().unwrap();
                m["gate"]["links"]["false"] = json!(f - 1);
            }) as fn(&mut Value),
        ),
        ("sum", |m| m["gate"]["links"]["null"] = json!(1)),
        ("accessions", |m| {
            m["gate"]["expressed"]["accessions"] = json!(0)
        }),
        ("kinome", |m| m["gate"]["kinases"]["detected"] = json!(0)),
        ("kinome sum", |m| {
            m["gate"]["kinases"]["in_kinome"] = json!(99)
        }),
        ("rows", |m| m["gate"]["expressed"]["duplicates"] = json!(5)),
        ("invalid", |m| {
            m["gate"]["expressed"]["invalid"] = json!(1);
            m["gate"]["expressed"]["rows_read"] = json!(5);
        }),
    ] {
        let d = gated();
        edit_manifest(d.path(), change);
        let r = check_bundle(d.path());
        assert!(!r.ok, "{name}: {:?}", r.findings);
    }
}

#[test]
fn a_changed_rule_or_note_or_extra_key_fails() {
    for change in [
        (|m: &mut Value| m["gate"]["rule"] = json!("gate is whatever")) as fn(&mut Value),
        |m| m["gate"]["note"] = json!("expressed"),
        |m| m["gate"]["surprise"] = json!(1),
        |m| {
            m["gate"].as_object_mut().unwrap().remove("kinases");
        },
    ] {
        let d = gated();
        edit_manifest(d.path(), change);
        refused(&check_bundle(d.path()), "manifest.schema");
    }
}

#[test]
fn the_gate_column_and_the_block_go_together() {
    // Block removed, column left.
    let d = gated();
    edit_manifest(d.path(), |m| {
        m.as_object_mut().unwrap().remove("gate");
    });
    refused(&check_bundle(d.path()), "parquet.columns");
    // Column removed, block left.
    let plain = tempfile::tempdir().unwrap();
    let out = run(plain.path(), "p", None);
    let d = tempfile::tempdir().unwrap();
    copy_dir(&out, d.path());
    let g = manifest(gated().path())["gate"].clone();
    edit_manifest(d.path(), |m| m["gate"] = g.clone());
    refused(&check_bundle(d.path()), "parquet.columns");
}

#[test]
fn an_edited_gate_in_links_csv_fails() {
    let d = gated();
    let p = d.path().join("links.csv");
    let text = std::fs::read_to_string(&p).unwrap();
    let flipped = text.replacen(",true\n", ",false\n", 1);
    assert_ne!(text, flipped);
    std::fs::write(&p, flipped).unwrap();
    refresh_output(d.path(), "links.csv");
    refused(&check_bundle(d.path()), "links.csv");
}

// ---- the command line -----------------------------------------------------------------------------------------------

fn ptmlink() -> Command {
    let mut c = Command::cargo_bin("ptmlink").unwrap();
    c.env("COLUMNS", "100")
        .env("NO_COLOR", "1")
        .env_remove("RUST_LOG");
    c
}

fn score_cmd(d: &Path, out: &Path, expressed: &Path) -> Command {
    let mut c = ptmlink();
    c.args(["score", "--sites"])
        .arg(fixture("sites/shape1.csv"))
        .arg("--sequences")
        .arg(fixture("seq/invented.fasta"))
        .arg("--library")
        .arg(fixture("fake_kl"))
        .arg("--cache")
        .arg(d.join("cache"))
        .arg("--out")
        .arg(out)
        .arg("--expressed")
        .arg(expressed);
    c
}

#[test]
fn the_command_line_scores_with_a_gate_and_checks_it() {
    let d = tempfile::tempdir().unwrap();
    let list = write(d.path(), "e.tsv", "uniprot\nQ0FAK1\nQ0FAK3\n");
    let out = d.path().join("out");
    let assert = score_cmd(d.path(), &out, &list).assert().success();
    let stdout = String::from_utf8_lossy(&assert.get_output().stdout).to_string();
    assert!(
        stdout.contains("gate: links with the kinase detected"),
        "{stdout}"
    );
    assert!(stdout.contains("no link is dropped"));
    ptmlink().arg("check").arg(&out).assert().success();
    assert!(links(&out).iter().any(|r| r.2 == Some(true)));
}

#[test]
fn the_command_line_refuses_a_bad_list_with_the_reason() {
    let d = tempfile::tempdir().unwrap();
    let list = write(d.path(), "e.csv", "uniprot,gene\nQ0FAK1,FAKA\n");
    let out = d.path().join("out");
    let assert = score_cmd(d.path(), &out, &list).assert().failure();
    let stderr = String::from_utf8_lossy(&assert.get_output().stderr).to_string();
    assert!(stderr.contains("more than one column"), "{stderr}");
    assert!(stderr.contains("not evidence"), "{stderr}");
    assert!(!out.join("manifest.json").exists());
}

#[test]
fn the_help_says_that_detected_sites_are_not_evidence() {
    let assert = ptmlink().args(["score", "--help"]).assert().success();
    let help = String::from_utf8_lossy(&assert.get_output().stdout).to_string();
    assert!(help.contains("--expressed"), "{help}");
    assert!(help.contains("NOT evidence"), "{help}");
    assert!(help.contains("not a filter"), "{help}");
}

/// A named change to a manifest.
type Change = (&'static str, fn(&mut Value));

#[test]
fn the_in_crate_manifest_shape_agrees_with_the_json_schema_on_the_gate_block() {
    let d = tempfile::tempdir().unwrap();
    let out = run(d.path(), "b", Some(LIST));
    let good = manifest(&out);
    let schema: Value = serde_json::from_str(
        &std::fs::read_to_string(fixture("../../schema/manifest.schema.json")).unwrap(),
    )
    .unwrap();
    let v = jsonschema::validator_for(&schema).unwrap();
    let changes: Vec<Change> = vec![
        ("unchanged", |_| {}),
        ("extra key", |m| m["gate"]["x"] = json!(1)),
        ("missing links", |m| {
            m["gate"].as_object_mut().unwrap().remove("links");
        }),
        ("negative", |m| m["gate"]["links"]["false"] = json!(-1)),
        ("string count", |m| {
            m["gate"]["kinases"]["detected"] = json!("3")
        }),
        ("bad sha", |m| {
            m["gate"]["expressed"]["sha256"] = json!("abc")
        }),
        ("invalid negative", |m| {
            m["gate"]["expressed"]["invalid"] = json!(-2)
        }),
        ("gate is null", |m| m["gate"] = Value::Null),
        ("accessions float", |m| {
            m["gate"]["expressed"]["accessions"] = json!(1.5)
        }),
    ];
    for (name, f) in changes {
        let mut m = good.clone();
        f(&mut m);
        let schema_ok = v.is_valid(&m);
        let crate_ok = ptmlink::io::check::manifest_errors(&m).is_empty();
        // The in-crate shape is not stricter than the schema anywhere it is tested, except for the two constants it
        // pins to the writer's own text (not part of this table).
        assert_eq!(
            schema_ok, crate_ok,
            "{name}: schema {schema_ok}, crate {crate_ok}"
        );
    }
}
