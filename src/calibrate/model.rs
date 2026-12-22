//! A fitted `calibration.json` read back, and the probability of a link (task 9.3).
//!
//! # The format (`ptmlink-calibration/1`)
//!
//! `schema/calibration.schema.json` describes every key. The part a run needs is `model` and `requires`:
//!
//! * `model.features`: in this order, `name`, `mean`, `sd` (the training standardisation) and `coefficient` (on the
//!   **standardised** feature); `model.intercept`. The probability of a link is
//!   `sigmoid(intercept + sum_k coefficient_k * (x_k - mean_k) / sd_k)`, then the isotonic map when
//!   `model.isotonic.used`;
//! * the features are `logit_percentile = logit(clip(percentile / 100, c, 1 - c))` with `c` =
//!   `model.percentile_clip`, `log2_score`, then per network `context_<network>` (the `raw` or the degree-corrected
//!   column, as `model.context` says) and `missing_<network>` (1 when the context is null, and the context is then 0),
//!   then `gate` (1 true, 0 false or null) and `gate_missing` (1 when the gate is null);
//! * `requires`: what a run must match ([`RunFacts`]).
//!
//! A link with no percentile or no log2 score has **no probability** (null, counted by reason), never a guess. A missing
//! context or gate uses the recorded imputation and indicator, and each such link is counted.

use super::facts::{LINKS_FORMAT, RunFacts};
use super::isotonic::Isotonic;
use super::logistic::sigmoid;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// The `format` value of `calibration.json`.
pub const CALIBRATION_FORMAT: &str = "ptmlink-calibration/1";
/// The licence of every calibration (derived from the Kinase Library scores).
pub const CALIBRATION_LICENCE: &str = "CC BY-NC-SA 3.0";

/// Which context column of a network enters the model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Variant {
    /// The raw random-walk probability (`context_<network>`).
    Raw,
    /// The degree-corrected value (`context_<network>_dc`).
    DegreeCorrected,
}

impl Variant {
    /// `raw` or `dc`, as written to the file.
    pub fn name(self) -> &'static str {
        match self {
            Variant::Raw => "raw",
            Variant::DegreeCorrected => "dc",
        }
    }
}

/// The index (in `[omnipath, omnipath_dc, string, string_dc]`) of a network's column.
pub fn context_slot(network: &str, variant: Variant) -> Option<usize> {
    let base = match network {
        "omnipath" => 0,
        "string" => 2,
        _ => return None,
    };
    Some(base + usize::from(variant == Variant::DegreeCorrected))
}

/// True when any curated resource of a calibration's `licence` block has an unknown licence (no licence at all, or some
/// rows without one). An unknown licence is treated like a ptmweave network that states none: the bundle that applies
/// the calibration is marked `licences.no_redistribution = true` until the owner has resolved it.
pub fn curated_licence_unknown(licence_block: &Value) -> bool {
    licence_block
        .get("curated_resources")
        .and_then(Value::as_array)
        .is_some_and(|rs| {
            rs.iter()
                .any(|r| r.get("licence_unknown").and_then(Value::as_bool) == Some(true))
        })
}

/// Why a calibration file cannot be used.
#[derive(Debug, thiserror::Error)]
pub enum CalibrationError {
    /// The file could not be read.
    #[error("{path}: {message}")]
    Read {
        /// The file.
        path: PathBuf,
        /// What happened.
        message: String,
    },
    /// The `format` is not the one this version reads.
    #[error(
        "{path}: format {found:?} is not supported; this version of ptmlink reads {CALIBRATION_FORMAT}"
    )]
    Format {
        /// The file.
        path: PathBuf,
        /// What the file says.
        found: String,
    },
    /// A key is missing or has the wrong type.
    #[error("{path}: {message}")]
    Invalid {
        /// The file.
        path: PathBuf,
        /// What is wrong.
        message: String,
    },
}

struct Feature {
    name: String,
    mean: f64,
    sd: f64,
    coefficient: f64,
}

/// One link's inputs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinkInput {
    /// Motif percentile.
    pub percentile: Option<f64>,
    /// Motif log2 score.
    pub log2_score: Option<f64>,
    /// `[omnipath, omnipath_dc, string, string_dc]`.
    pub context: [Option<f64>; 4],
    /// The gate; `None` is null.
    pub gate: Option<bool>,
}

/// Counts of a run's probabilities, for the manifest.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct CalibrationCounts {
    /// Links seen.
    pub links: u64,
    /// Links with a probability.
    pub with_probability: u64,
    /// Links without one, by reason (`no_percentile`, `no_log2_score`).
    pub null_by_reason: BTreeMap<&'static str, u64>,
    /// Links with a probability that used an imputed feature, by feature (`context_<network>`, `gate`).
    pub imputed: BTreeMap<String, u64>,
    /// Links with a probability that used at least one imputed feature.
    pub links_with_imputation: u64,
}

impl CalibrationCounts {
    /// Links without a probability.
    pub fn null_total(&self) -> u64 {
        self.null_by_reason.values().sum()
    }
}

/// A calibration file, parsed and checked.
pub struct Calibration {
    doc: Value,
    path: String,
    sha256: String,
    requires: RunFacts,
    features: Vec<Feature>,
    intercept: f64,
    isotonic: Option<Isotonic>,
    percentile_clip: f64,
    /// `(network, slot)` for each network of the model, in feature order.
    networks: Vec<(String, usize)>,
    gate: bool,
}

impl std::fmt::Debug for Calibration {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Calibration")
            .field("path", &self.path)
            .field("sha256", &self.sha256)
            .field(
                "features",
                &self.features.iter().map(|x| &x.name).collect::<Vec<_>>(),
            )
            .finish_non_exhaustive()
    }
}

fn clipped_logit(percentile: f64, c: f64) -> f64 {
    let q = (percentile / 100.0).clamp(c, 1.0 - c);
    (q / (1.0 - q)).ln()
}

impl Calibration {
    /// Read and check a `calibration.json`.
    ///
    /// # Errors
    /// An unreadable file, another `format`, or a missing or malformed key.
    pub fn read(path: &Path) -> Result<Calibration, CalibrationError> {
        let bytes = std::fs::read(path).map_err(|e| CalibrationError::Read {
            path: path.to_path_buf(),
            message: e.to_string(),
        })?;
        let mut h = Sha256::new();
        h.update(&bytes);
        let sha = crate::data::cache::hex(&h.finalize());
        let doc: Value = serde_json::from_slice(&bytes).map_err(|e| CalibrationError::Read {
            path: path.to_path_buf(),
            message: format!("not JSON: {e}"),
        })?;
        Calibration::from_value(doc, path.display().to_string(), sha)
    }

    /// Check a parsed document (`path` and `sha256` are recorded for the manifest).
    ///
    /// # Errors
    /// As [`Calibration::read`].
    pub fn from_value(
        doc: Value,
        path: String,
        sha256: String,
    ) -> Result<Calibration, CalibrationError> {
        let bad = |message: String| CalibrationError::Invalid {
            path: PathBuf::from(&path),
            message,
        };
        let fmt = doc.get("format").and_then(Value::as_str).unwrap_or("");
        if fmt != CALIBRATION_FORMAT {
            return Err(CalibrationError::Format {
                path: PathBuf::from(&path),
                found: fmt.to_owned(),
            });
        }
        let requires =
            RunFacts::from_value(doc.get("requires").ok_or(bad("no `requires`".into()))?)
                .map_err(&bad)?;
        let m = doc.get("model").ok_or(bad("no `model`".into()))?;
        let num = |v: &Value, what: &str| {
            v.as_f64()
                .filter(|x| x.is_finite())
                .ok_or(bad(format!("{what} is not a finite number")))
        };
        let intercept = num(
            m.get("intercept").unwrap_or(&Value::Null),
            "model.intercept",
        )?;
        let percentile_clip = num(
            m.get("percentile_clip").unwrap_or(&Value::Null),
            "model.percentile_clip",
        )?;
        if !(percentile_clip > 0.0 && percentile_clip < 0.5) {
            return Err(bad("model.percentile_clip is not in (0, 0.5)".into()));
        }
        let mut features = Vec::new();
        for (i, f) in m
            .get("features")
            .and_then(Value::as_array)
            .ok_or(bad("model.features is missing".into()))?
            .iter()
            .enumerate()
        {
            let name = f
                .get("name")
                .and_then(Value::as_str)
                .ok_or(bad(format!("model.features[{i}].name is missing")))?
                .to_owned();
            let sd = num(f.get("sd").unwrap_or(&Value::Null), &format!("{name}.sd"))?;
            if sd <= 0.0 {
                return Err(bad(format!("{name}.sd is not positive")));
            }
            features.push(Feature {
                mean: num(
                    f.get("mean").unwrap_or(&Value::Null),
                    &format!("{name}.mean"),
                )?,
                sd,
                coefficient: num(
                    f.get("coefficient").unwrap_or(&Value::Null),
                    &format!("{name}.coefficient"),
                )?,
                name,
            });
        }
        let mut networks = Vec::new();
        for c in m
            .get("context")
            .and_then(Value::as_array)
            .ok_or(bad("model.context is missing".into()))?
        {
            let net = c
                .get("network")
                .and_then(Value::as_str)
                .ok_or(bad("model.context[].network is missing".into()))?;
            let variant = match c.get("variant").and_then(Value::as_str) {
                Some("raw") => Variant::Raw,
                Some("dc") => Variant::DegreeCorrected,
                other => {
                    return Err(bad(format!(
                        "model.context variant {other:?} is not raw or dc"
                    )));
                }
            };
            let slot = context_slot(net, variant).ok_or(bad(format!(
                "model.context names an unknown network {net:?}"
            )))?;
            networks.push((net.to_owned(), slot));
        }
        let gate = m
            .get("gate")
            .and_then(Value::as_bool)
            .ok_or(bad("model.gate is missing".into()))?;
        // The features must be exactly the ones the context list and the gate flag imply, in order.
        let mut want = vec!["logit_percentile".to_string(), "log2_score".to_string()];
        for (n, _) in &networks {
            want.push(format!("context_{n}"));
            want.push(format!("missing_{n}"));
        }
        if gate {
            want.push("gate".into());
            want.push("gate_missing".into());
        }
        let have: Vec<&str> = features.iter().map(|f| f.name.as_str()).collect();
        if have != want {
            return Err(bad(format!(
                "model.features are {have:?}, the context and gate entries imply {want:?}"
            )));
        }
        // The networks the model uses are the networks `requires` lists, and the gate flag agrees.
        let mut a: Vec<&str> = networks.iter().map(|n| n.0.as_str()).collect();
        let mut b: Vec<&str> = requires.networks.keys().map(String::as_str).collect();
        a.sort_unstable();
        b.sort_unstable();
        if a != b || requires.gate != gate {
            return Err(bad(
                "`requires` and `model` disagree on the networks or the gate".into(),
            ));
        }
        let iso = m.get("isotonic");
        let used = iso
            .and_then(|i| i.get("used"))
            .and_then(Value::as_bool)
            .ok_or(bad("model.isotonic.used is missing".into()))?;
        let isotonic = if used {
            let blocks: Option<Vec<(f64, f64, f64)>> = iso
                .and_then(|i| i.get("blocks"))
                .and_then(Value::as_array)
                .map(|a| {
                    a.iter()
                        .map(|b| {
                            let b = b.as_array()?;
                            Some((
                                b.first()?.as_f64()?,
                                b.get(1)?.as_f64()?,
                                b.get(2)?.as_f64()?,
                            ))
                        })
                        .collect::<Option<Vec<_>>>()
                })
                .unwrap_or(None);
            let blocks =
                blocks.ok_or(bad("model.isotonic.blocks is missing or malformed".into()))?;
            Some(Isotonic::from_blocks(blocks).map_err(|e| bad(e.to_string()))?)
        } else {
            None
        };
        Ok(Calibration {
            doc,
            path,
            sha256,
            requires,
            features,
            intercept,
            isotonic,
            percentile_clip,
            networks,
            gate,
        })
    }

    /// The whole document.
    pub fn document(&self) -> &Value {
        &self.doc
    }

    /// The path as given.
    pub fn path(&self) -> &str {
        &self.path
    }

    /// sha256 of the file's bytes.
    pub fn sha256(&self) -> &str {
        &self.sha256
    }

    /// What a run must match.
    pub fn requires(&self) -> &RunFacts {
        &self.requires
    }

    /// The feature names, in model order.
    pub fn feature_names(&self) -> Vec<&str> {
        self.features.iter().map(|f| f.name.as_str()).collect()
    }

    /// Whether the model uses the expression gate.
    pub fn uses_gate(&self) -> bool {
        self.gate
    }

    /// `(network, context column slot)` of the model's networks.
    pub fn networks(&self) -> &[(String, usize)] {
        &self.networks
    }

    /// Every way `run` differs from what the calibration was fitted on; empty when they agree.
    pub fn mismatches(&self, run: &RunFacts) -> Vec<String> {
        let mut v = super::facts::mismatches(&self.requires, run);
        // The model's own version of the links format is fixed by this build.
        if self.requires.links_format.as_deref() != Some(LINKS_FORMAT) {
            v.push(format!(
                "links format: the calibration says {:?}, this ptmlink writes {LINKS_FORMAT}",
                self.requires.links_format
            ));
        }
        v
    }

    /// The probability of a link, or `None` (counted by reason) when it has no percentile or no log2 score.
    pub fn probability(&self, l: &LinkInput, counts: &mut CalibrationCounts) -> Option<f64> {
        counts.links += 1;
        let reason = match (l.percentile, l.log2_score) {
            (Some(p), Some(s)) if p.is_finite() && s.is_finite() => None,
            (Some(p), _) if !p.is_finite() => Some("no_percentile"),
            (None, _) => Some("no_percentile"),
            _ => Some("no_log2_score"),
        };
        if let Some(r) = reason {
            *counts.null_by_reason.entry(r).or_default() += 1;
            return None;
        }
        let (p, s) = (l.percentile?, l.log2_score?);
        let mut any = false;
        let mut eta = self.intercept;
        let mut z = |f: &Feature, x: f64| eta += f.coefficient * (x - f.mean) / f.sd;
        let mut it = self.features.iter();
        if let Some(f) = it.next() {
            z(f, clipped_logit(p, self.percentile_clip));
        }
        if let Some(f) = it.next() {
            z(f, s);
        }
        for (net, slot) in &self.networks {
            let (Some(fc), Some(fm)) = (it.next(), it.next()) else {
                break;
            };
            match l.context[*slot].filter(|v| v.is_finite()) {
                Some(v) => {
                    z(fc, v);
                    z(fm, 0.0);
                }
                None => {
                    z(fc, 0.0);
                    z(fm, 1.0);
                    any = true;
                    *counts.imputed.entry(format!("context_{net}")).or_default() += 1;
                }
            }
        }
        if self.gate {
            if let (Some(fg), Some(fm)) = (it.next(), it.next()) {
                match l.gate {
                    Some(g) => {
                        z(fg, f64::from(u8::from(g)));
                        z(fm, 0.0);
                    }
                    None => {
                        z(fg, 0.0);
                        z(fm, 1.0);
                        any = true;
                        *counts.imputed.entry("gate".into()).or_default() += 1;
                    }
                }
            }
        }
        let mut prob = sigmoid(eta);
        if let Some(iso) = &self.isotonic {
            prob = iso.predict(prob);
        }
        counts.with_probability += 1;
        if any {
            counts.links_with_imputation += 1;
        }
        Some(prob.clamp(0.0, 1.0))
    }

    /// The manifest's `calibration` block for a run that applied this file.
    pub fn manifest_block(&self, counts: &CalibrationCounts) -> Value {
        let g = |p: &str| self.doc.pointer(p).cloned().unwrap_or(Value::Null);
        json!({
            "file": self.path,
            "sha256": self.sha256,
            "format": CALIBRATION_FORMAT,
            "created": g("/created"),
            "fitted_with": g("/generator"),
            "matrix": g("/requires/matrix"),
            "networks": g("/requires/networks"),
            "rwr": g("/requires/rwr"),
            "features": self.feature_names(),
            "isotonic": self.isotonic.is_some(),
            "score_kind": "probability",
            "counts": {
                "links": counts.links,
                "with_probability": counts.with_probability,
                "null": counts.null_total(),
                "null_by_reason": counts.null_by_reason.iter()
                    .map(|(k, v)| ((*k).to_owned(), json!(v))).collect::<serde_json::Map<_, _>>(),
                "links_with_imputation": counts.links_with_imputation,
                "imputed": counts.imputed.iter()
                    .map(|(k, v)| (k.clone(), json!(v))).collect::<serde_json::Map<_, _>>(),
            },
            "licence": g("/licence"),
        })
    }
}
