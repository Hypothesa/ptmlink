//! `--mask-curated`: take the curated edges out of the context networks while the calibration is evaluated (and, in
//! mode `all`, fitted). Opt-in; off by default.
//!
//! # Why
//! The positives of `ptmlink calibrate` are curated kinase-substrate pairs, and the networks that give the context
//! (OmniPath, and STRING through its database and text-mining channels) contain the same literature. A positive
//! `(kinase, site)` therefore tends to have a direct edge between the kinase and the site's protein in the network that
//! computes `context(kinase, protein)`: the feature is partly the label. AUROC and AUPRC of a model with context are
//! then **not clean estimates** of how it ranks a novel pair, which has no such edge. See `docs/method.md`.
//!
//! # What
//! The edge masked is the one between the kinase and the **protein** of a curated pair (the networks have proteins, not
//! sites), for every curated `(kinase, protein)` that has a positive row in the rows concerned.
//!
//! * [`MaskMode::HeldOut`]: in each outer fold the context of the **held-out** rows is computed on a network without
//!   the edges of the held-out positives. The training rows keep the unmasked context and so do the choices made on
//!   them. The estimate then answers: how does a model trained on data with this leak rank pairs whose edge is absent.
//!   The stored model is fitted on the unmasked rows.
//! * [`MaskMode::All`]: the edges of every positive row are removed once, from the network that gives the context of
//!   **all** rows (training and held-out), and the model is fitted on that context. The masked network does not depend
//!   on the fold, so it is built once, not per fold.
//!
//! # Cost
//! A masked copy of the graph is one pass over the CSR arrays (`O(nodes + edges)`, a few milliseconds for 20 000
//! nodes and 500 000 edges); the column normalisation of the copy follows. The walks are those of the distinct kinases
//! of the rows concerned: in `held-out` mode the kinases of each held-out fold (so the sum over folds is about one
//! unmasked set of walks for the by-kinase split, where kinases are disjoint across folds, and up to `k` times that for
//! the by-protein split), in `all` mode every kinase once.

use super::CalibrateError;
use super::bundles::Collected;
use super::cv::EvalFeatures;
use super::features::{Dataset, FeatureSpec, LinkRow, build_dataset};
use super::model::{Variant, context_slot};
use crate::context::{Graph, RwrParams, masked_context};
use serde_json::{Value, json};
use std::sync::Mutex;

/// Which rows have their curated edges masked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MaskMode {
    /// The held-out rows of each outer fold; training rows and the stored model keep the unmasked context.
    HeldOut,
    /// All rows, training and held-out, and the stored model.
    All,
}

impl MaskMode {
    /// `held-out` or `all`, as written in `calibration.json`.
    pub fn name(self) -> &'static str {
        match self {
            MaskMode::HeldOut => "held-out",
            MaskMode::All => "all",
        }
    }

    /// Parse `held-out` or `all`.
    pub fn parse(s: &str) -> Option<MaskMode> {
        match s {
            "held-out" => Some(MaskMode::HeldOut),
            "all" => Some(MaskMode::All),
            _ => None,
        }
    }
}

/// The statement written to every calibration, masked or not.
pub const LEAKAGE_NOTE: &str = "The context networks (OmniPath, STRING) can contain the very kinase-substrate edges that are the curated positives, so context_* can encode the label. Unless the mask is on, AUROC and AUPRC of a model with context are not clean estimates of how it ranks a pair with no such edge, and the context coefficient is inflated.";

/// What one masked evaluation did to one network.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MaskRecord {
    /// `omnipath` or `string`.
    pub network: String,
    /// Outer fold; `None` for mode `all`.
    pub fold: Option<usize>,
    /// Rows whose context was recomputed.
    pub rows: usize,
    /// Distinct curated (kinase, protein) pairs asked to be removed.
    pub pairs_requested: usize,
    /// Edges removed.
    pub edges_removed: usize,
    /// Pairs for which there was no edge to remove (an end is not a node, or the pair was not linked).
    pub pairs_without_edge: usize,
}

impl MaskRecord {
    /// JSON for `calibration.json`.
    pub fn to_json(&self) -> Value {
        json!({
            "network": self.network, "fold": self.fold, "rows_recomputed": self.rows,
            "curated_pairs": self.pairs_requested, "edges_removed": self.edges_removed,
            "pairs_without_edge": self.pairs_without_edge,
        })
    }
}

/// The networks and walk parameters of the masked computation, in the order of the model's networks.
pub struct MaskNetworks<'a> {
    /// `(name, graph)`.
    pub graphs: &'a [(String, Graph)],
    /// The walk parameters (equal to the bundles').
    pub params: RwrParams,
}

type Values = Vec<(Option<f64>, Option<f64>)>;
type Pairs<'c> = Vec<(&'c str, &'c str)>;

fn pair_rows(data: &Collected, rows: impl Iterator<Item = usize>) -> (Pairs<'_>, Pairs<'_>) {
    let mut all = Vec::new();
    let mut positives = Vec::new();
    for i in rows {
        let r = &data.rows[i];
        let pair = (
            data.kinases[r.kinase as usize].as_str(),
            data.proteins[r.protein as usize].as_str(),
        );
        all.push(pair);
        if r.label {
            positives.push(pair);
        }
    }
    (all, positives)
}

/// Mode `all`: replace the context of every row of `data` by the masked one, and say what was done.
pub fn mask_all(data: &mut Collected, nets: &MaskNetworks<'_>) -> Vec<MaskRecord> {
    let (rows, remove) = pair_rows(data, 0..data.rows.len());
    let mut records = Vec::new();
    let mut updates: Vec<(usize, Values)> = Vec::new();
    for (name, graph) in nets.graphs {
        let Some(slot) = context_slot(name, Variant::Raw) else {
            continue;
        };
        let m = masked_context(graph, &rows, &remove, &nets.params);
        records.push(MaskRecord {
            network: name.clone(),
            fold: None,
            rows: rows.len(),
            pairs_requested: m.pairs_requested,
            edges_removed: m.edges_removed,
            pairs_without_edge: m.pairs_without_edge,
        });
        updates.push((slot, m.values));
    }
    for (slot, values) in updates {
        for (r, (raw, dc)) in data.rows.iter_mut().zip(values) {
            r.context[slot] = raw;
            r.context[slot + 1] = dc;
        }
    }
    records
}

/// Mode `held-out`: the features of the held-out rows of each fold, with the context of those rows on the masked network.
pub struct HeldOutMask<'a> {
    /// The rows.
    pub data: &'a Collected,
    /// The networks.
    pub nets: &'a MaskNetworks<'a>,
    /// The feature columns.
    pub spec: &'a FeatureSpec,
    /// The variant of each network of `spec` for each candidate (`variants[c][j]`).
    pub variants: &'a [Vec<Variant>],
    /// What was done in each fold (filled while the cross-validation runs).
    pub records: Mutex<Vec<MaskRecord>>,
}

impl EvalFeatures for HeldOutMask<'_> {
    fn test_datasets(
        &self,
        fold: usize,
        test_rows: &[usize],
    ) -> Result<Vec<Dataset>, CalibrateError> {
        let (rows, remove) = pair_rows(self.data, test_rows.iter().copied());
        let mut masked: Vec<Option<Values>> = vec![None; self.spec.networks.len()];
        let mut recs = Vec::new();
        for (j, net) in self.spec.networks.iter().enumerate() {
            let Some((name, graph)) = self.nets.graphs.iter().find(|g| &g.0 == net) else {
                continue;
            };
            let m = masked_context(graph, &rows, &remove, &self.nets.params);
            recs.push(MaskRecord {
                network: name.clone(),
                fold: Some(fold),
                rows: rows.len(),
                pairs_requested: m.pairs_requested,
                edges_removed: m.edges_removed,
                pairs_without_edge: m.pairs_without_edge,
            });
            masked[j] = Some(m.values);
        }
        let mut out = Vec::with_capacity(self.variants.len());
        for vs in self.variants {
            let link_rows: Vec<LinkRow> = test_rows
                .iter()
                .enumerate()
                .map(|(k, &i)| {
                    let r = &self.data.rows[i];
                    LinkRow {
                        label: r.label,
                        kinase: r.kinase,
                        protein: r.protein,
                        percentile: r.percentile,
                        log2_score: r.log2_score,
                        context: self
                            .spec
                            .networks
                            .iter()
                            .zip(vs)
                            .enumerate()
                            .map(|(j, (n, v))| match &masked[j] {
                                Some(vals) => match v {
                                    Variant::Raw => vals[k].0,
                                    Variant::DegreeCorrected => vals[k].1,
                                },
                                None => context_slot(n, *v).and_then(|s| r.context[s]),
                            })
                            .collect(),
                        gate: r.gate,
                    }
                })
                .collect();
            out.push(build_dataset(&link_rows, self.spec)?);
        }
        self.records.lock().expect("mask records lock").extend(recs);
        Ok(out)
    }
}

/// What the caller gives to mask curated edges: the mode and the **same network files and walk parameters** that made
/// the bundles. They are checked against the bundles (file sha256, walk parameters, STRING threshold, and the context
/// values of a sample of rows), because a masked context only means something next to the unmasked one it replaces.
#[derive(Debug, Clone)]
pub struct MaskRequest {
    /// Which rows are masked.
    pub mode: MaskMode,
    /// The networks and walk parameters of the bundles.
    pub context: crate::context::ContextOptions,
}

use crate::calibrate::facts::RunFacts;
use crate::pipeline::{ErrorKind, PipelineError};
use std::collections::BTreeSet;

fn bad(message: String) -> PipelineError {
    PipelineError::new(ErrorKind::Input, message)
        .hint("--mask-curated needs the same network files, --rwr-* values and --string-* values that `ptmlink score` / `ptmlink context` used for the links bundles")
}

/// Rows compared with the bundle's stored context when the masked machinery is set up.
pub const SAMPLE_ROWS: usize = 200;

/// Read the networks of `req` and check them against the bundles (`requires`) and the rows' stored context.
///
/// # Errors
/// A missing or different network file, other walk parameters, a network the bundles do not have, or a sample of rows
/// whose unmasked context does not reproduce the bundles'.
pub fn load_networks(
    req: &MaskRequest,
    requires: &RunFacts,
    data: &Collected,
    manifest: &Value,
) -> Result<(Vec<(String, Graph)>, RwrParams), PipelineError> {
    use crate::context::{StringOptions, read_ptmweave_network, read_string};
    use crate::ids::Accession;
    let o = &req.context;
    o.validate().map_err(|e| bad(e.to_string()))?;
    let params = o
        .rwr
        .ok_or_else(|| bad("--mask-curated: the walk parameters are missing".into()))?;
    let facts = requires.rwr.ok_or_else(|| {
        bad("--mask-curated: the bundles have no context (no network to mask)".into())
    })?;
    if (facts.restart, facts.tol, facts.max_iter)
        != (params.r(), params.tol(), params.max_iter() as u64)
    {
        return Err(bad(format!(
            "the walk parameters differ from the bundles' (restart {} tol {} max_iter {}; given restart {} tol {} max_iter {})",
            facts.restart,
            facts.tol,
            facts.max_iter,
            params.r(),
            params.tol(),
            params.max_iter()
        )));
    }
    let mut graphs: Vec<(String, Graph)> = Vec::new();
    if let Some(dir) = &o.omnipath {
        let g = read_ptmweave_network(dir).map_err(|e| bad(format!("omnipath: {e}")))?;
        graphs.push(("omnipath".into(), g));
    }
    if let (Some(links), Some(aliases)) = (&o.string_links, &o.string_aliases) {
        let mut known: BTreeSet<Accession> = BTreeSet::new();
        for a in data.kinases.iter().chain(&data.proteins) {
            if let Ok(a) = Accession::parse(a) {
                known.insert(a);
            }
        }
        if let Some(path) = &o.string_known {
            let t = crate::expression::ExpressionTable::read(path)
                .map_err(|e| bad(format!("--string-known: {e}")))?;
            known.extend(t.iter().filter_map(|a| Accession::parse(a).ok()));
        }
        let g = read_string(
            links,
            aliases,
            &StringOptions {
                threshold: o.string_threshold,
                known: Some(known),
                version: None,
                ..StringOptions::default()
            },
        )
        .map_err(|e| bad(format!("string: {e}")))?;
        graphs.push(("string".into(), g));
    }
    for (name, g) in &graphs {
        let Some(want) = requires.networks.get(name) else {
            return Err(bad(format!("the bundles have no {name} context")));
        };
        for f in &g.provenance().files {
            if want.files.get(f.role) != Some(&f.sha256) {
                return Err(bad(format!(
                    "{name}: the {} file {} is not the one the bundles were made with (sha256 {} against {})",
                    f.role,
                    f.file,
                    f.sha256,
                    want.files
                        .get(f.role)
                        .map_or("none recorded", String::as_str)
                )));
            }
        }
    }
    // STRING: the same mapping coverage as the bundle's manifest records (the known set decides it).
    if let Some((_, g)) = graphs.iter().find(|g| g.0 == "string") {
        if let (Some(m), Some(want)) = (
            g.report().mapping.as_ref(),
            manifest
                .pointer("/context/networks/string/mapping")
                .filter(|v| !v.is_null()),
        ) {
            for (key, got) in [
                ("ids_mapped", m.ids_mapped),
                ("ids_ambiguous", m.ids_ambiguous),
                ("ids_not_in_known_set", m.ids_not_in_known_set),
            ] {
                if want.get(key).and_then(Value::as_u64) != Some(got as u64) {
                    return Err(bad(format!(
                        "string: {key} is {got} here and {} in the bundle's manifest: the STRING ids were mapped with another known set (give the same --string-known file the bundles were made with)",
                        want.get(key)
                            .map_or("absent".to_string(), ToString::to_string)
                    )));
                }
            }
        }
    }
    for name in requires.networks.keys() {
        if !graphs.iter().any(|g| &g.0 == name) {
            return Err(bad(format!(
                "the bundles carry {name} context but no {name} network was given to mask"
            )));
        }
    }
    // Reproduce the unmasked context of a sample of rows: the same files can still give another graph (the STRING
    // `known` set), and a masked value is only comparable with an unmasked one from the same graph.
    let n = data.rows.len();
    let step = (n / SAMPLE_ROWS).max(1);
    let idx: Vec<usize> = (0..n).step_by(step).collect();
    let (rows, _) = pair_rows(data, idx.iter().copied());
    for (name, graph) in &graphs {
        let Some(slot) = context_slot(name, Variant::Raw) else {
            continue;
        };
        let m = masked_context(graph, &rows, &[], &params);
        for (k, &i) in idx.iter().enumerate() {
            let stored = (data.rows[i].context[slot], data.rows[i].context[slot + 1]);
            let same = |a: Option<f64>, b: Option<f64>| match (a, b) {
                (None, None) => true,
                (Some(a), Some(b)) => (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0),
                _ => false,
            };
            if !same(stored.0, m.values[k].0) || !same(stored.1, m.values[k].1) {
                return Err(bad(format!(
                    "{name}: the context recomputed from the given files does not reproduce the bundles' (row {i}: stored {:?}, recomputed {:?}); the network was read differently (for STRING: another set of known accessions)",
                    stored, m.values[k]
                )));
            }
        }
    }
    Ok((graphs, params))
}
