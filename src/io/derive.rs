//! `ptmlink context`: a new bundle from an existing one, with the network context columns added (task 8.3).
//!
//! The parent bundle is read, never changed. The new folder holds
//!
//! * `links.parquet` (and `links.csv` when the parent had it): the parent's rows in the same order with the four
//!   context columns of [`crate::context::CONTEXT_COLUMNS`] added;
//! * `edges.parquet` and `sites.csv`: byte copies (the context does not change them in this version);
//! * `manifest.json`: the parent's manifest with the new `created`, `generator`, `timings`, `outputs` (rehashed),
//!   `licences` (the networks' licences added) and the `context` block, whose `parent` records the parent's
//!   `manifest.json` sha256, its `created`, the version of ptmlink that wrote it and its `outputs` (with their sha256).
//!
//! The kinases are the distinct `enzyme_id`s of the parent's links; the substrate of a link is the UniProt accession
//! of its site in `sites.csv` (joined by `input_row`). The values are the same as those `ptmlink score` writes for the
//! same networks and parameters (a test compares them), because a walk depends only on the network, the kinase and the
//! parameters.
//!
//! A parent with the expression gate (`ptmlink score --expressed`) keeps it: the context columns are inserted before the
//! `gate` column and the manifest's `gate` block is carried over unchanged. `ptmlink context` does not itself take an
//! expression list.
//!
//! A parent that fails [`check_bundle`], or that already has context columns, is refused.

use super::tables::{GATE_COLUMN, links_schema};
use super::writer::{Pq, digest_file};
use super::{GIT_COMMIT, MANIFEST_FORMAT, check_bundle, csvw, utc_now};
use crate::context::{CONTEXT_COLUMNS, ContextCounts, ContextTable, KinaseSet};
use crate::ids::Accession;
use crate::pipeline::{
    ContextOutcome, ContextRequest, ErrorKind, PipelineError, check_inputs_outside_out,
    check_out_dir, context_err, context_inputs,
};
use crate::progress::{Progress, ProgressUpdate, Stage};
use arrow_array::{
    Array, ArrayRef, BooleanArray, Float64Array, RecordBatch, StringArray, UInt32Array,
    builder::Float64Builder,
};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

/// Columns of the links table before the optional ones (`input_row` is the last).
const LINKS_COLUMNS_LEN: usize = super::LINKS_COLUMNS.len();

fn input(message: impl Into<String>) -> PipelineError {
    PipelineError::new(ErrorKind::Input, message)
}

fn bundle(message: impl Into<String>) -> PipelineError {
    PipelineError::new(ErrorKind::Bundle, message)
}

fn io(path: &Path, e: impl std::fmt::Display) -> PipelineError {
    bundle(format!("{}: {e}", path.display()))
}

fn open_reader(
    path: &Path,
) -> Result<parquet::arrow::arrow_reader::ParquetRecordBatchReader, PipelineError> {
    let f = File::open(path).map_err(|e| io(path, e))?;
    ParquetRecordBatchReaderBuilder::try_new(f)
        .and_then(ParquetRecordBatchReaderBuilder::build)
        .map_err(|e| io(path, e))
}

/// One cell of a links batch as the CSV writer writes it.
fn csv_cell(a: &ArrayRef, i: usize) -> String {
    if a.is_null(i) {
        return String::new();
    }
    if let Some(s) = a.as_any().downcast_ref::<StringArray>() {
        return s.value(i).to_string();
    }
    if let Some(f) = a.as_any().downcast_ref::<Float64Array>() {
        return f.value(i).to_string();
    }
    if let Some(u) = a.as_any().downcast_ref::<UInt32Array>() {
        return u.value(i).to_string();
    }
    if let Some(b) = a.as_any().downcast_ref::<BooleanArray>() {
        return b.value(i).to_string();
    }
    String::new()
}

/// `p` with `..` and symlinks resolved as far as it exists, and the rest appended (a folder that is not made yet).
fn resolved(p: &Path) -> Option<std::path::PathBuf> {
    let mut rest = std::path::PathBuf::new();
    let mut cur = p.to_path_buf();
    loop {
        if let Ok(c) = std::fs::canonicalize(&cur) {
            return Some(c.join(rest));
        }
        let name = cur.file_name()?.to_owned();
        rest = Path::new(&name).join(&rest);
        cur = cur.parent()?.to_path_buf();
        if cur.as_os_str().is_empty() {
            cur = std::path::PathBuf::from(".");
        }
    }
}

/// `ptmlink context`: see the module documentation.
pub fn derive_context_bundle(
    req: &ContextRequest,
    progress: &dyn Progress,
) -> Result<ContextOutcome, PipelineError> {
    req.context.validate().map_err(context_err)?;
    if req.context.is_empty() {
        return Err(input("no network given").hint(
            "give --omnipath DIR, or --string-links and --string-aliases (with the walk parameters)",
        ));
    }
    let parent = &req.bundle;
    // Refuse a parent that is not intact: the context of a damaged bundle would be a copy of its damage.
    let report = check_bundle(parent);
    if !report.ok {
        let first = report
            .findings
            .iter()
            .find(|f| f.severity == super::Severity::Error)
            .map(|f| format!("{}: {}", f.code, f.message))
            .unwrap_or_default();
        return Err(input(format!(
            "{} does not pass `ptmlink check` ({first})",
            parent.display()
        ))
        .hint("run `ptmlink check` on it and fix or re-create the bundle first"));
    }
    if let (Ok(p), Some(o)) = (std::fs::canonicalize(parent), resolved(&req.out)) {
        if o.starts_with(&p) {
            return Err(bundle(format!(
                "the output folder {} is the bundle {} or inside it",
                req.out.display(),
                parent.display()
            ))
            .hint("write the new bundle to another folder; the parent is never changed"));
        }
    }
    check_out_dir(&req.out, req.overwrite)?;
    let mut inputs = vec![("links bundle", parent.as_path())];
    inputs.extend(context_inputs(&req.context));
    check_inputs_outside_out(&req.out, &inputs)?;

    let t0 = Instant::now();
    let manifest_path = parent.join("manifest.json");
    let manifest_text =
        std::fs::read_to_string(&manifest_path).map_err(|e| io(&manifest_path, e))?;
    let parent_manifest: Value =
        serde_json::from_str(&manifest_text).map_err(|e| io(&manifest_path, e))?;
    if parent_manifest.get("format").and_then(Value::as_str) != Some(MANIFEST_FORMAT) {
        return Err(input(format!(
            "{}: not a ptmlink-links/1 manifest",
            manifest_path.display()
        )));
    }
    if parent_manifest
        .get("calibration")
        .is_some_and(|c| !c.is_null())
    {
        return Err(input(format!(
            "{} has a calibration (probability column)",
            parent.display()
        ))
        .hint("a probability depends on the context it was computed with; run `ptmlink context` on a bundle without a calibration, then `ptmlink score --calibration` with the networks"));
    }
    if parent_manifest.get("context").is_some_and(|c| !c.is_null()) {
        return Err(input(format!(
            "{} already has context columns",
            parent.display()
        ))
        .hint("run `ptmlink context` on a bundle that `ptmlink score` wrote without network context"));
    }
    let manifest_sha = {
        let mut h = Sha256::new();
        h.update(manifest_text.as_bytes());
        crate::data::cache::hex(&h.finalize())
    };
    let parent_outputs: Vec<Value> = parent_manifest
        .get("outputs")
        .and_then(Value::as_array)
        .cloned()
        .unwrap_or_default();
    // A parent with the expression gate keeps its `gate` column last: the context columns go in before it.
    let parent_has_gate = parent_manifest.get("gate").is_some_and(|g| !g.is_null());
    let parent_has_csv = parent_outputs
        .iter()
        .any(|o| o.get("file").and_then(Value::as_str) == Some("links.csv"));

    // The sites' accessions by input row.
    let sites_path = parent.join("sites.csv");
    let sites = crate::context::read_table(&sites_path, &[], Some(crate::sites::Delimiter::Comma))
        .map_err(|e| io(&sites_path, e))?;
    let col = sites
        .header
        .iter()
        .position(|h| h == "uniprot")
        .ok_or_else(|| bundle(format!("{}: no column uniprot", sites_path.display())))?;
    let accessions: Vec<Option<Accession>> = sites
        .rows
        .iter()
        .map(|r| {
            r.as_ref()
                .and_then(|r| r.get(col))
                .and_then(|c| Accession::parse(c).ok())
        })
        .collect();

    // First pass: the kinases of the parent's links.
    let links_path = parent.join("links.parquet");
    let mut matrices: BTreeMap<String, Option<String>> = BTreeMap::new();
    for batch in open_reader(&links_path)? {
        let batch = batch.map_err(|e| io(&links_path, e))?;
        let (Some(enzyme), Some(matrix)) = (
            batch.column(1).as_any().downcast_ref::<StringArray>(),
            batch.column(3).as_any().downcast_ref::<StringArray>(),
        ) else {
            return Err(bundle(format!(
                "{}: unexpected column types",
                links_path.display()
            )));
        };
        for i in 0..batch.num_rows() {
            let e = (!enzyme.is_null(i)).then(|| enzyme.value(i).to_string());
            matrices.entry(matrix.value(i).to_string()).or_insert(e);
        }
    }
    let kinases = KinaseSet::new(matrices.values().map(|v| v.as_deref()));
    let known: BTreeSet<Accession> = accessions.iter().flatten().cloned().collect();
    let table =
        ContextTable::build(&req.context, &kinases, &known, progress).map_err(context_err)?;
    let t_context = t0.elapsed().as_secs_f64();
    if progress.cancelled() {
        return Err(
            PipelineError::new(ErrorKind::Cancelled, "the run was cancelled")
                .hint("the output folder holds no manifest.json and is not a complete bundle"),
        );
    }

    // Second pass: write the new links.
    let t1 = Instant::now();
    let out = &req.out;
    std::fs::create_dir_all(out).map_err(|e| io(out, e))?;
    // The same rule as the score writer: an overwrite replaces the five files of a bundle, and only a ptmlink manifest.
    let existing = out.join("manifest.json");
    if existing.is_file() {
        let ours = std::fs::read_to_string(&existing)
            .ok()
            .and_then(|t| serde_json::from_str::<Value>(&t).ok())
            .is_some_and(|v| v.get("format").and_then(Value::as_str) == Some(MANIFEST_FORMAT));
        if !ours {
            return Err(bundle(format!(
                "{} is not a ptmlink bundle manifest; refusing to overwrite in this folder",
                existing.display()
            )));
        }
    }
    for f in [
        "links.parquet",
        "links.csv",
        "edges.parquet",
        "sites.csv",
        "manifest.json",
    ] {
        let p = out.join(f);
        if p.exists() {
            std::fs::remove_file(&p).map_err(|e| io(&p, e))?;
        }
    }
    let out_links = out.join("links.parquet");
    let mut pq = Pq::create(&out_links, links_schema(true, parent_has_gate, false))
        .map_err(|e| bundle(e.to_string()))?;
    let mut csv = if parent_has_csv {
        let p = out.join("links.csv");
        let mut w = BufWriter::new(File::create(&p).map_err(|e| io(&p, e))?);
        let mut header: Vec<&str> = super::LINKS_COLUMNS.to_vec();
        header.extend(CONTEXT_COLUMNS);
        if parent_has_gate {
            header.push(GATE_COLUMN);
        }
        csvw::row(&mut w, &header).map_err(|e| io(&p, e))?;
        Some((p, w))
    } else {
        None
    };
    let mut counts: ContextCounts = table.counts();
    let mut rows = 0u64;
    let total = links_total(&links_path)?;
    progress.update(&ProgressUpdate {
        stage: Stage::Write,
        done: 0,
        total: Some(total),
    });
    for batch in open_reader(&links_path)? {
        let batch = batch.map_err(|e| io(&links_path, e))?;
        let (Some(enzyme), Some(input_row)) = (
            batch.column(1).as_any().downcast_ref::<StringArray>(),
            batch.column(9).as_any().downcast_ref::<UInt32Array>(),
        ) else {
            return Err(bundle(format!(
                "{}: unexpected column types",
                links_path.display()
            )));
        };
        let mut builders: Vec<Float64Builder> = (0..4).map(|_| Float64Builder::new()).collect();
        let mut values: Vec<[Option<f64>; 4]> = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            let eid = (!enzyme.is_null(i)).then(|| enzyme.value(i));
            let row = input_row.value(i) as usize;
            let substrate = row
                .checked_sub(1)
                .and_then(|r| accessions.get(r))
                .and_then(Option::as_ref);
            let v = table.link(&mut counts, eid, substrate);
            for (b, x) in builders.iter_mut().zip(&v) {
                b.append_option(*x);
            }
            values.push(v);
        }
        // The parent's own columns are the ten of the links table, then (with a gate) `gate`.
        let own = LINKS_COLUMNS_LEN;
        let mut cols: Vec<ArrayRef> = batch.columns()[..own].to_vec();
        cols.extend(
            builders
                .iter_mut()
                .map(|b| Arc::new(b.finish()) as ArrayRef),
        );
        cols.extend(batch.columns()[own..].iter().cloned());
        if let Some((p, w)) = csv.as_mut() {
            for (i, v) in values.iter().enumerate() {
                let mut line: Vec<String> =
                    (0..own).map(|c| csv_cell(batch.column(c), i)).collect();
                line.extend(v.iter().map(|x| x.map_or(String::new(), |y| y.to_string())));
                line.extend((own..batch.num_columns()).map(|c| csv_cell(batch.column(c), i)));
                let refs: Vec<&str> = line.iter().map(String::as_str).collect();
                csvw::row(w, &refs).map_err(|e| io(p, e))?;
            }
        }
        let new = RecordBatch::try_new(links_schema(true, parent_has_gate, false), cols)
            .map_err(|e| io(&out_links, e))?;
        pq.write(&out_links, &new)
            .map_err(|e| bundle(e.to_string()))?;
        rows += new.num_rows() as u64;
        progress.update(&ProgressUpdate {
            stage: Stage::Write,
            done: rows,
            total: Some(total),
        });
        if progress.cancelled() {
            return Err(
                PipelineError::new(ErrorKind::Cancelled, "the run was cancelled")
                    .hint("the output folder holds no manifest.json and is not a complete bundle"),
            );
        }
    }
    pq.close(&out_links).map_err(|e| bundle(e.to_string()))?;
    if let Some((p, mut w)) = csv.take() {
        w.flush().map_err(|e| io(&p, e))?;
    }
    for f in ["edges.parquet", "sites.csv"] {
        std::fs::copy(parent.join(f), out.join(f)).map_err(|e| io(&out.join(f), e))?;
    }

    // The manifest, last.
    let row_of = |name: &str| {
        parent_outputs
            .iter()
            .find(|o| o.get("file").and_then(Value::as_str) == Some(name))
            .and_then(|o| o.get("rows").and_then(Value::as_u64))
            .unwrap_or(0)
    };
    let mut outputs: Vec<Value> = Vec::new();
    let mut add = |name: &str, n: u64| -> Result<(), PipelineError> {
        let p = out.join(name);
        let (bytes, sha) = digest_file(&p).map_err(|e| bundle(e.to_string()))?;
        outputs.push(json!({"file": name, "rows": n, "bytes": bytes, "sha256": sha}));
        Ok(())
    };
    add("links.parquet", rows)?;
    if parent_has_csv {
        add("links.csv", rows)?;
    }
    add("edges.parquet", row_of("edges.parquet"))?;
    add("sites.csv", row_of("sites.csv"))?;
    let t_write = t1.elapsed().as_secs_f64();

    let mut m = parent_manifest.clone();
    m["created"] = json!(utc_now());
    m["generator"] =
        json!({"name": "ptmlink", "version": crate::VERSION, "git_commit": GIT_COMMIT});
    m["timings_recorded"] = json!(true);
    let mut timings = serde_json::Map::new();
    timings.insert("read_bundle_and_networks".into(), json!(t_context));
    for (k, v) in table.timings() {
        timings.insert(k, json!(v));
    }
    timings.insert("write".into(), json!(t_write));
    m["timings"] = Value::Object(timings);
    m["outputs"] = Value::Array(outputs);
    // Licences: the parent's inputs, then the networks'.
    let (network, no_redistribution) = table.licences();
    let mut inputs_v: Vec<Value> = parent_manifest
        .pointer("/licences/inputs")
        .and_then(Value::as_array)
        .cloned()
        .unwrap_or_default();
    inputs_v.extend(
        network
            .iter()
            .map(|l| json!({"name": l.name, "licence": l.licence, "note": l.note})),
    );
    let mut licences = vec![super::KL_LICENCE.to_string()];
    for l in inputs_v
        .iter()
        .filter_map(|i| i.get("licence").and_then(Value::as_str))
    {
        if !licences.iter().any(|x| x == l) {
            licences.push(l.to_string());
        }
    }
    m["licences"]["inputs"] = Value::Array(inputs_v);
    m["licences"]["licences"] = json!(licences);
    let parent_nr = parent_manifest
        .pointer("/licences/no_redistribution")
        .and_then(Value::as_bool)
        == Some(true);
    m["licences"]["no_redistribution"] = json!(parent_nr || no_redistribution);
    let parent_record = json!({
        "manifest_sha256": manifest_sha,
        "created": parent_manifest.get("created"),
        "generator": parent_manifest.get("generator"),
        "outputs": parent_outputs,
    });
    m["context"] = table.manifest_block(&counts, Some(parent_record));
    let mut text = serde_json::to_string_pretty(&m).unwrap_or_default();
    text.push('\n');
    std::fs::write(&existing, text).map_err(|e| io(&existing, e))?;
    Ok(ContextOutcome {
        out: out.clone(),
        links: rows,
        counts,
        timings: vec![
            ("read_bundle_and_networks".to_string(), t_context),
            ("write".to_string(), t_write),
        ],
        warnings: table.warnings(),
    })
}

fn links_total(path: &Path) -> Result<u64, PipelineError> {
    let f = File::open(path).map_err(|e| io(path, e))?;
    let b = ParquetRecordBatchReaderBuilder::try_new(f).map_err(|e| io(path, e))?;
    Ok(u64::try_from(b.metadata().file_metadata().num_rows()).unwrap_or(0))
}
