//! What a run and a calibration must agree on (task 9.3, spec 5.4 "refuses a calibration whose recorded matrix version,
//! network versions or feature set do not match the run, and says which").
//!
//! [`RunFacts`] is read from a bundle's `manifest.json` (or from a manifest-shaped value that `ptmlink score` builds for
//! the run it is about to make), so the facts of a training bundle and of a scoring run are extracted by the same
//! code. `ptmlink calibrate` stores them in `calibration.json` under `requires`; `ptmlink score --calibration` compares
//! them with the run's and lists **every** difference ([`mismatches`]).
//!
//! What must match: the links format; the Kinase Library version and the sdist sha256 (an unknown version is a mismatch; a
//! calibration fitted on a copy without an sdist sha256 matches only a run whose copy has none either); how the scores were made (parity, decimals, whether non-canonical matrices are
//! scored); for each network the sha256 of every input file, the version and, for STRING, the threshold; the walk's restart
//! probability (not its tolerance or iteration limit, which are numerical)
//! parameters; whether there is an expression gate; and the feature set (which networks and the gate exist), which must
//! be **equal**, because a calibration that ignores a column the bundle carries would let the bundle look calibrated
//! on features it does not use.

use crate::io::MANIFEST_FORMAT;
use serde_json::{Map, Value, json};
use std::collections::BTreeMap;

/// The facts of one network.
#[derive(Debug, Clone, PartialEq)]
pub struct NetworkFacts {
    /// `(role, sha256)` of every input file (`manifest`, `nodes`, `edges`; `links`, `aliases`).
    pub files: BTreeMap<String, String>,
    /// The source's version (STRING `v12.0`; a ptmweave directory's version when its manifest gives one).
    pub source_version: Option<String>,
    /// STRING `combined_score` threshold; `None` for other networks.
    pub threshold: Option<u64>,
    /// Licence text of the network as the manifest records it.
    pub licence: Option<String>,
}

/// The walk parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RwrFacts {
    /// Restart probability.
    pub restart: f64,
    /// L1 tolerance.
    pub tol: f64,
    /// Iteration limit.
    pub max_iter: u64,
}

/// Everything a run and a calibration must agree on.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RunFacts {
    /// `format` of the links manifest.
    pub links_format: Option<String>,
    /// Kinase Library version.
    pub library_version: Option<String>,
    /// sha256 of the Kinase Library sdist.
    pub library_sdist_sha256: Option<String>,
    /// Parity mode.
    pub parity: Option<bool>,
    /// Decimals of the log2 score.
    pub score_decimals: Option<u64>,
    /// Decimals of the percentile.
    pub percentile_decimals: Option<u64>,
    /// Non-canonical matrices scored.
    pub include_noncanonical: Option<bool>,
    /// The networks the run has (`omnipath`, `string`).
    pub networks: BTreeMap<String, NetworkFacts>,
    /// The walk parameters, when there is a network.
    pub rwr: Option<RwrFacts>,
    /// An expression gate is present.
    pub gate: bool,
}

fn non_null(v: Option<&Value>) -> Option<&Value> {
    v.filter(|x| !x.is_null())
}

impl RunFacts {
    /// From a manifest (or a value with the same `inputs.library`, `options`, `context` and `gate` keys).
    pub fn from_manifest(m: &Value) -> RunFacts {
        let s = |p: &str| m.pointer(p).and_then(Value::as_str).map(str::to_owned);
        let mut networks = BTreeMap::new();
        if let Some(nets) = m.pointer("/context/networks").and_then(Value::as_object) {
            for (name, n) in nets {
                if n.is_null() {
                    continue;
                }
                let files = n
                    .get("files")
                    .and_then(Value::as_array)
                    .map(|a| {
                        a.iter()
                            .filter_map(|f| {
                                Some((
                                    f.get("role")?.as_str()?.to_owned(),
                                    f.get("sha256")?.as_str()?.to_owned(),
                                ))
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                networks.insert(
                    name.clone(),
                    NetworkFacts {
                        files,
                        source_version: n
                            .get("source_version")
                            .and_then(Value::as_str)
                            .map(str::to_owned),
                        threshold: n.get("threshold").and_then(Value::as_u64),
                        licence: n.get("licence").and_then(Value::as_str).map(str::to_owned),
                    },
                );
            }
        }
        let rwr = non_null(m.pointer("/context/rwr")).and_then(|r| {
            Some(RwrFacts {
                restart: r.get("restart")?.as_f64()?,
                tol: r.get("tol")?.as_f64()?,
                max_iter: r.get("max_iter")?.as_u64()?,
            })
        });
        RunFacts {
            links_format: s("/format"),
            library_version: s("/inputs/library/version"),
            library_sdist_sha256: s("/inputs/library/sdist_sha256"),
            parity: m.pointer("/options/parity").and_then(Value::as_bool),
            score_decimals: m.pointer("/options/score_decimals").and_then(Value::as_u64),
            percentile_decimals: m
                .pointer("/options/percentile_decimals")
                .and_then(Value::as_u64),
            include_noncanonical: m
                .pointer("/options/include_noncanonical")
                .and_then(Value::as_bool),
            networks,
            rwr,
            gate: non_null(m.get("gate")).is_some(),
        }
    }

    /// The facts as the `requires` block of `calibration.json`.
    pub fn to_value(&self) -> Value {
        let mut nets = Map::new();
        for (name, n) in &self.networks {
            nets.insert(
                name.clone(),
                json!({
                    "files": n.files,
                    "source_version": n.source_version,
                    "string_threshold": n.threshold,
                    "licence": n.licence,
                }),
            );
        }
        json!({
            "links_format": self.links_format,
            "matrix": {
                "package": "kinase-library",
                "version": self.library_version,
                "sdist_sha256": self.library_sdist_sha256,
            },
            "scoring": {
                "parity": self.parity,
                "score_decimals": self.score_decimals,
                "percentile_decimals": self.percentile_decimals,
                "include_noncanonical": self.include_noncanonical,
            },
            "networks": Value::Object(nets),
            "rwr": self.rwr.map(|r| json!({"restart": r.restart, "tol": r.tol, "max_iter": r.max_iter})),
            "gate": self.gate,
        })
    }

    /// Read the `requires` block back.
    ///
    /// # Errors
    /// A message naming the first key that is missing or of the wrong type.
    pub fn from_value(v: &Value) -> Result<RunFacts, String> {
        let get = |p: &str| v.pointer(p).filter(|x| !x.is_null());
        let opt_s = |p: &str| get(p).and_then(Value::as_str).map(str::to_owned);
        let mut networks = BTreeMap::new();
        let nets = v
            .get("networks")
            .and_then(Value::as_object)
            .ok_or("requires.networks is missing or not an object")?;
        for (name, n) in nets {
            let files = n
                .get("files")
                .and_then(Value::as_object)
                .ok_or(format!("requires.networks.{name}.files is missing"))?
                .iter()
                .map(|(k, x)| {
                    x.as_str().map(|s| (k.clone(), s.to_owned())).ok_or(format!(
                        "requires.networks.{name}.files.{k} is not a string"
                    ))
                })
                .collect::<Result<BTreeMap<_, _>, _>>()?;
            networks.insert(
                name.clone(),
                NetworkFacts {
                    files,
                    source_version: n
                        .get("source_version")
                        .and_then(Value::as_str)
                        .map(str::to_owned),
                    threshold: n.get("string_threshold").and_then(Value::as_u64),
                    licence: n.get("licence").and_then(Value::as_str).map(str::to_owned),
                },
            );
        }
        let rwr = match get("/rwr") {
            None => None,
            Some(r) => Some(RwrFacts {
                restart: r
                    .get("restart")
                    .and_then(Value::as_f64)
                    .ok_or("requires.rwr.restart is missing")?,
                tol: r
                    .get("tol")
                    .and_then(Value::as_f64)
                    .ok_or("requires.rwr.tol is missing")?,
                max_iter: r
                    .get("max_iter")
                    .and_then(Value::as_u64)
                    .ok_or("requires.rwr.max_iter is missing")?,
            }),
        };
        Ok(RunFacts {
            links_format: opt_s("/links_format"),
            library_version: opt_s("/matrix/version"),
            library_sdist_sha256: opt_s("/matrix/sdist_sha256"),
            parity: get("/scoring/parity").and_then(Value::as_bool),
            score_decimals: get("/scoring/score_decimals").and_then(Value::as_u64),
            percentile_decimals: get("/scoring/percentile_decimals").and_then(Value::as_u64),
            include_noncanonical: get("/scoring/include_noncanonical").and_then(Value::as_bool),
            networks,
            rwr,
            gate: v
                .get("gate")
                .and_then(Value::as_bool)
                .ok_or("requires.gate is missing")?,
        })
    }
}

/// The names of the optional feature groups a facts value has, for messages: `omnipath`, `string`, `gate`.
fn feature_set(f: &RunFacts) -> Vec<String> {
    let mut v: Vec<String> = f.networks.keys().cloned().collect();
    if f.gate {
        v.push("gate".into());
    }
    v
}

fn show<T: std::fmt::Display>(v: &Option<T>) -> String {
    v.as_ref()
        .map_or("unknown".to_string(), ToString::to_string)
}

/// Every difference between what the calibration was fitted on (`cal`) and the run (`run`), as sentences. Empty means
/// they agree. Nothing is skipped and nothing is tolerated: an unknown value on either side is a difference.
pub fn mismatches(cal: &RunFacts, run: &RunFacts) -> Vec<String> {
    let mut out = Vec::new();
    fn cmp(out: &mut Vec<String>, what: &str, a: String, b: String) {
        if a != b {
            out.push(format!(
                "{what}: the calibration was fitted on {a}, this run has {b}"
            ));
        }
    }
    cmp(
        &mut out,
        "links format",
        show(&cal.links_format),
        show(&run.links_format),
    );
    if cal.library_version.is_none() || run.library_version.is_none() {
        out.push(format!(
            "Kinase Library version: the calibration was fitted on {}, this run has {}; an unknown version cannot be matched",
            show(&cal.library_version),
            show(&run.library_version)
        ));
    } else {
        cmp(
            &mut out,
            "Kinase Library version",
            show(&cal.library_version),
            show(&run.library_version),
        );
    }
    cmp(
        &mut out,
        "Kinase Library sdist sha256",
        show(&cal.library_sdist_sha256),
        show(&run.library_sdist_sha256),
    );
    cmp(
        &mut out,
        "parity mode",
        show(&cal.parity),
        show(&run.parity),
    );
    cmp(
        &mut out,
        "score decimals",
        show(&cal.score_decimals),
        show(&run.score_decimals),
    );
    cmp(
        &mut out,
        "percentile decimals",
        show(&cal.percentile_decimals),
        show(&run.percentile_decimals),
    );
    cmp(
        &mut out,
        "include_noncanonical",
        show(&cal.include_noncanonical),
        show(&run.include_noncanonical),
    );
    cmp(
        &mut out,
        "feature set (networks and gate)",
        format!("[{}]", feature_set(cal).join(", ")),
        format!("[{}]", feature_set(run).join(", ")),
    );
    for (name, a) in &cal.networks {
        let Some(b) = run.networks.get(name) else {
            continue; // already reported as a feature-set difference
        };
        cmp(
            &mut out,
            &format!("network {name} version"),
            show(&a.source_version),
            show(&b.source_version),
        );
        cmp(
            &mut out,
            &format!("network {name} threshold"),
            show(&a.threshold),
            show(&b.threshold),
        );
        let roles: std::collections::BTreeSet<&String> =
            a.files.keys().chain(b.files.keys()).collect();
        for role in roles {
            cmp(
                &mut out,
                &format!("network {name} {role} file sha256"),
                show(&a.files.get(role)),
                show(&b.files.get(role)),
            );
        }
    }
    // The restart probability changes the feature (a different walk); the tolerance and the iteration limit are
    // numerical (a convergence criterion), so a run that used another one is not refused: the run's manifest records its
    // own, and `restart` and the STRING threshold stay compared exactly.
    let rwr =
        |r: &Option<RwrFacts>| r.map_or("none".to_string(), |r| format!("restart {}", r.restart));
    cmp(
        &mut out,
        "random walk parameters",
        rwr(&cal.rwr),
        rwr(&run.rwr),
    );
    out
}

/// The format value of a links manifest that this version reads.
pub const LINKS_FORMAT: &str = MANIFEST_FORMAT;
