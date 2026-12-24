//! Shared helpers of the harness tests. Every dataset here is INVENTED (see `ptmlink_bench::invented` and
//! `tests/fixtures/README.md` of the repository).
#![allow(dead_code)]

use ptmlink::calibrate::{ClassWeighting, Grouping, IsotonicMode};
use ptmlink_bench::arms::{ArmId, CvSettings, Experiment, Grids};
use ptmlink_bench::context::{Networks, StringSource};
use ptmlink_bench::invented::{Invented, Signal, generate, graph_from_edges, string_graph};
use ptmlink_bench::run::{RunInput, RunOutput, execute};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::sync::Arc;

pub fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

pub fn grids() -> Grids {
    Grids {
        r: vec![0.2, 0.5],
        tol: 1e-10,
        max_iter: 10_000,
        string_threshold: vec![300, 600],
        lambda: (0.01, 10.0, 4),
        percentile_clip: 0.001,
    }
}

pub fn cv(folds: usize) -> CvSettings {
    CvSettings {
        folds,
        inner_folds: 3,
        seed: 1,
        weighting: ClassWeighting::None,
        isotonic: IsotonicMode::Auto,
        mask: None,
        log_eps: None,
    }
}

/// The networks of an invented dataset. The temporary folder lives as long as the returned networks.
pub fn networks(inv: &Invented, dir: &Path, with_string: bool) -> Networks {
    let omni = graph_from_edges(dir, "omnipath.csv", &inv.omnipath_edges).unwrap();
    let string = with_string.then(|| {
        let edges = Arc::new(inv.string_edges.clone());
        let d: PathBuf = dir.to_path_buf();
        StringSource::Provider(Box::new(move |t| string_graph(&d, &edges, t)))
    });
    Networks {
        omnipath: Some(omni),
        string,
    }
}

pub fn run_input(inv: Invented, networks: Networks, folds: usize, id: &str) -> RunInput {
    RunInput {
        table: inv.table,
        networks,
        grids: grids(),
        cv: cv(folds),
        coverage_threshold: 0.3,
        family: inv.family,
        pynetworkin: None,
        inputs: json!({"note": "invented"}),
        run_id: id.into(),
        settings: json!({"coverage_threshold": 0.3}),
        not_run: vec!["invented data only".into()],
        bootstrap: None,
    }
}

pub fn run_doc(signal: Signal, seed: u64, with_string: bool) -> (Value, RunOutput) {
    run_doc_masked(signal, seed, with_string, None)
}

pub fn run_doc_masked(
    signal: Signal,
    seed: u64,
    with_string: bool,
    mask: Option<ptmlink::calibrate::mask::MaskMode>,
) -> (Value, RunOutput) {
    let d = tempfile::tempdir().unwrap();
    let inv = generate(24, 120, signal, seed);
    let nets = networks(&inv, d.path(), with_string);
    let mut input = run_input(inv, nets, 4, "t");
    input.cv.mask = mask;
    let out = execute(&input).unwrap();
    (out.results.clone(), out)
}

pub fn pooled(doc: &Value, arm: &str, split: &str, key: &str) -> f64 {
    let a = doc["arms"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["id"] == arm)
        .unwrap_or_else(|| panic!("arm {arm} not in the results"));
    a["splits"][split]["pooled"][key].as_f64().unwrap()
}

pub fn experiment<'a>(
    table: &'a ptmlink_bench::table::Table,
    nets: &'a Networks,
    g: &'a Grids,
    c: &'a CvSettings,
    splits: &'a [Grouping],
) -> Experiment<'a> {
    Experiment {
        table,
        networks: nets,
        grids: g,
        cv: c,
        splits,
    }
}

pub const ALL_ARMS: [ArmId; 4] = [ArmId::A1, ArmId::A2, ArmId::A3, ArmId::A4];
