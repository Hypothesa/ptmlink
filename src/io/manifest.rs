//! `manifest.json` (format `ptmlink-links/1`, `schema/manifest.schema.json`).
//!
//! Keys, as written (all objects have sorted keys, so the file is the same bytes for the same inputs):
//!
//! * `format`, `generator` (`name` `ptmlink`, `version`, `git_commit`: null outside a git build), `created` (UTC),
//!   `timings_recorded`, `timings` (seconds per stage);
//! * `edges`: what the rows of `edges.parquet` are: `source_db` (`kinase_library`, the data source), `score_kind`
//!   (`percentile` in v0.1; v0.2 writes `probability`) and `dedup_rule` (the text of `DEDUP_RULE` in `src/io/dedup.rs`);
//! * `inputs`: `sites` (file, sha256, rows, shape, whether phospho was assumed), `sequences` (file, sha256, records
//!   read and kept, skipped by reason, non-standard count) or null, `library` (package, source, version, URL, sdist
//!   sha256, path, retrieval date, licence, the key of the compact cache, and the warnings of the cache build);
//! * `options`: the scoring options as run, and `scoring_mode` in words
//!   ([`ScoringMode::description`](crate::percentile::ScoringMode::description)), `parity_library_verified` (true only
//!   when parity is on and the library version is known and equals the parity target, 1.8.0) and `known_limits` (the
//!   route and the half-way caveat of `docs/method.md`);
//! * `counts`: `sites` (read, used, unused with reasons, scored by family, encode failures, scored sites with no
//!   link), `links` (evaluated, kept, dropped by reason, written, kept with no percentile), `edges` (links with both
//!   ids, written, collapsed into a better link of the same pair, not written by reason), `matrices` (per family: total, canonical, non-canonical, scored);
//! * `outputs`: file, rows, bytes and sha256 of every file written (what `ptmlink check` verifies);
//! * `licences`: the Kinase Library licence (CC BY-NC-SA 3.0) and the licences of other inputs passed in, in the
//!   shape of ptmweave's `licences` block (`licences`, `non_commercial`, `no_redistribution`, `notes`);
//! * `citations`: the two Kinase Library papers ([`CITATIONS`]);
//! * `context` (only when the run had network context): the walk parameters, the degree correction in words, and per
//!   network (`omnipath`, `string`; null when it was omitted) its files with sha256, version, licence and credit
//!   statement, the changes ptmlink made, the graph and mapping reports, and the counts of kinases, substrates and
//!   links with null context by reason (see [`crate::context`]). `context.parent` is set for a bundle written by
//!   `ptmlink context` from another bundle. Additive: the format stays `ptmlink-links/1`.
//! * `gate` (only when the run had an expression list): the rule and the caveat in words, `expressed` (the input file,
//!   its sha256, rows read, distinct accessions, duplicates merged, invalid rows: always 0, since a file with an invalid
//!   accession is refused), `links` (counts of `gate` true, false and null, the nulls by reason) and `kinases` (distinct
//!   accessions of the scored kinome, detected, not detected, kinases without an accession, ids that are not
//!   accessions). Additive: the format stays `ptmlink-links/1`.
//!
//! * `calibration` (only when the run applied a `calibration.json`): the file and its sha256, `format`, `created`, the
//!   generator that fitted it, what it was fitted on (`matrix`, `networks`, `rwr`), the `features`, whether it has an
//!   isotonic step, `score_kind` `probability`, the `counts` of probabilities (links, with a probability, null by reason,
//!   links with an imputed feature and the imputations per feature) and the calibration's `licence` block, copied.
//!   With it, `edges.score_kind` is `probability` and `edges.dedup_rule` is the probability rule. Additive.
//!
//! Paths are recorded as given (`inputs.*.file`, `inputs.library.path`): the sha256 identifies the file, the path is
//! provenance and can reveal a folder layout, so remove it before sharing a bundle if that matters (review M3).
//!
//! Sum identities (checked by the writer and by `ptmlink check`): `sites.read = used + unused`,
//! `used = scored_serthr + scored_tyr + encode_failed`, `links.evaluated = kept + dropped.total`,
//! `links.kept = links.written`, `edges.links_with_ids = edges.written + edges.collapsed`,
//! `edges.links_with_ids + sum(edges.not_written) = links.written`.

use super::dedup::{DEDUP_RULE, DEDUP_RULE_PROBABILITY};
use super::writer::{BundleSpec, Counters};
use super::{
    EDGE_SCORE_KIND, EDGE_SCORE_KIND_PROBABILITY, EDGE_SOURCE_DB, GIT_COMMIT, KL_LICENCE,
    MANIFEST_FORMAT,
};
use crate::calibrate::model::{Calibration, CalibrationCounts};
use crate::context::{ContextCounts, ContextTable};
use crate::data::Kind;
use crate::expression::{ExpressionTable, GateCounts};
use crate::links::ScoreStats;
use crate::percentile::ScoringMode;
use crate::sites::Shape;
use serde_json::{Map, Value, json};

/// A paper to cite, as in `CITATION.cff` (spec section 3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Citation {
    /// Authors, as `Family, Given, et al.`.
    pub authors: &'static str,
    /// Title.
    pub title: &'static str,
    /// Journal.
    pub journal: &'static str,
    /// Year.
    pub year: u32,
    /// Volume.
    pub volume: u32,
    /// First and last page.
    pub pages: &'static str,
    /// DOI.
    pub doi: &'static str,
}

/// The two papers behind the Kinase Library matrices. Titles, volumes and pages as in `CITATION.cff`; the DOIs are those
/// of spec section 3.
pub const CITATIONS: [Citation; 2] = [
    Citation {
        authors: "Johnson, Jared L., et al.",
        title: "An atlas of substrate specificities for the human serine/threonine kinome",
        journal: "Nature",
        year: 2023,
        volume: 613,
        pages: "759-766",
        doi: "10.1038/s41586-022-05575-3",
    },
    Citation {
        authors: "Yaron-Barir, Tomer M., et al.",
        title: "The intrinsic substrate specificity of the human tyrosine kinome",
        journal: "Nature",
        year: 2024,
        volume: 629,
        pages: "1174-1181",
        doi: "10.1038/s41586-024-07407-y",
    },
];

/// `licences.notes` of every manifest (`ptmlink check` compares the written notes with these).
pub(crate) const LICENCE_NOTES: [&str; 2] = [
    "links.parquet, links.csv, edges.parquet and sites.csv hold scores derived from the Kinase Library (CC BY-NC-SA 3.0: attribution, non-commercial use, share alike). Cite both papers in `citations`.",
    "ptmlink's own code is BSD-3-Clause; the outputs are not covered by that licence.",
];

/// The `citations` array as written to the manifest.
pub(crate) fn citations_value() -> Value {
    Value::Array(
        CITATIONS
            .iter()
            .map(|c| {
                json!({
                    "authors": c.authors, "title": c.title, "journal": c.journal, "year": c.year,
                    "volume": c.volume, "pages": c.pages, "doi": c.doi,
                })
            })
            .collect(),
    )
}

/// `reference` of every edge: the DOIs in ptmweave's `doi:...;doi:...` form.
pub(crate) fn edge_reference() -> String {
    CITATIONS
        .iter()
        .map(|c| format!("doi:{}", c.doi))
        .collect::<Vec<_>>()
        .join(";")
}

fn reasons(items: &[(String, usize)]) -> Value {
    let mut m = Map::new();
    for (k, n) in items {
        if *n > 0 {
            m.insert(k.clone(), json!(n));
        }
    }
    Value::Object(m)
}

fn shape_name(s: Shape) -> &'static str {
    match s {
        Shape::Columns => "columns",
        Shape::SiteId => "site_id",
        Shape::Window => "window",
        Shape::Entities => "entities",
    }
}

fn kind_value(k: Option<Kind>) -> Value {
    k.map_or(Value::Null, |k| json!(k.dir_name()))
}

/// Build the manifest. `outputs` are `(file, rows, bytes, sha256)`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn build(
    spec: &BundleSpec<'_>,
    stats: &ScoreStats,
    counters: &Counters,
    timings: &[(String, f64)],
    outputs: &[(String, u64, u64, String)],
    context: Option<(&ContextTable, &ContextCounts)>,
    gate: Option<(&ExpressionTable, &GateCounts)>,
    calibration: Option<(&Calibration, &CalibrationCounts)>,
) -> Value {
    let report = &spec.sites.report;
    let o = &spec.options;
    let mut matrices = Map::new();
    for kind in [Kind::SerThr, Kind::Tyrosine] {
        if let Some(kc) = spec.cache.kind(kind) {
            let total = kc.kinases().len();
            let canonical = kc.kinases().iter().filter(|k| k.is_canonical()).count();
            matrices.insert(
                kind.dir_name().into(),
                json!({
                    "total": total,
                    "canonical": canonical,
                    "non_canonical": total - canonical,
                    "scored": if o.include_noncanonical { total } else { canonical },
                }),
            );
        }
    }
    let timings: Map<String, Value> = if spec.deterministic {
        Map::new()
    } else {
        timings.iter().map(|(k, v)| (k.clone(), json!(v))).collect()
    };
    let dropped_total =
        stats.dropped_min_percentile + stats.dropped_no_percentile + stats.dropped_top_k;
    let warnings: Vec<Value> = spec
        .cache
        .warnings()
        .iter()
        .map(|w| json!({"kind": kind_value(w.kind), "subject": w.subject, "reason": w.reason}))
        .collect();
    let lib = &spec.library;
    let mut input_licences: Vec<(String, String, Option<String>)> = spec
        .input_licences
        .iter()
        .map(|l| (l.name.clone(), l.licence.clone(), l.note.clone()))
        .collect();
    let mut no_redistribution = false;
    if let Some((t, _)) = context {
        let (network, no_redist) = t.licences();
        no_redistribution = no_redist;
        input_licences.extend(network.into_iter().map(|l| (l.name, l.licence, l.note)));
    }
    // The curated resources' licences are those of the calibration's licence block, listed as inputs of the run.
    if let Some((cal, _)) = calibration {
        if cal
            .document()
            .get("licence")
            .is_some_and(crate::calibrate::model::curated_licence_unknown)
        {
            no_redistribution = true;
        }
        for r in cal
            .document()
            .pointer("/licence/curated_resources")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            let name = r.get("source_db").and_then(Value::as_str).unwrap_or("?");
            let known: Vec<&str> = r
                .get("licences")
                .and_then(Value::as_array)
                .map(|a| a.iter().filter_map(Value::as_str).collect())
                .unwrap_or_default();
            if known.is_empty() {
                input_licences.push((
                    format!("curated pairs of the calibration: {name}"),
                    "unknown".to_string(),
                    Some("the curated file gave no licence for this resource".to_string()),
                ));
            }
            for l in known {
                input_licences.push((
                    format!("curated pairs of the calibration: {name}"),
                    l.to_string(),
                    None,
                ));
            }
        }
        input_licences.push((
            "calibration (derived from the Kinase Library)".to_string(),
            super::KL_LICENCE.to_string(),
            Some("see the calibration block".to_string()),
        ));
    }
    let mut licences = vec![KL_LICENCE.to_string()];
    for (_, l, _) in &input_licences {
        if !licences.contains(l) {
            licences.push(l.clone());
        }
    }
    let seq = spec.sequences.as_ref().map_or(Value::Null, |s| {
        json!({
            "file": s.file.path,
            "sha256": s.file.sha256,
            "records_read": s.records_read,
            "records_kept": s.records_kept,
            "skipped": reasons(&s.skipped),
            "nonstandard": s.nonstandard,
        })
    });
    let mut manifest = json!({
        "format": MANIFEST_FORMAT,
        "generator": {"name": "ptmlink", "version": crate::VERSION, "git_commit": GIT_COMMIT},
        "edges": {
            "source_db": EDGE_SOURCE_DB,
            "score_kind": if calibration.is_some() { EDGE_SCORE_KIND_PROBABILITY } else { EDGE_SCORE_KIND },
            "dedup_rule": if calibration.is_some() { DEDUP_RULE_PROBABILITY } else { DEDUP_RULE },
        },
        "created": spec.created,
        "timings_recorded": !spec.deterministic,
        "timings": timings,
        "inputs": {
            "sites": {
                "file": spec.sites_file,
                "sha256": spec.sites.source_sha256,
                "rows": report.input_rows,
                "shape": shape_name(report.shape),
                "ptm_assumed": report.ptm_assumed,
            },
            "sequences": seq,
            "library": {
                "package": lib.package,
                "source": lib.source,
                "version": lib.version,
                "url": lib.url,
                "sdist_sha256": lib.sdist_sha256,
                "path": lib.path,
                "retrieved": lib.retrieved,
                "licence": KL_LICENCE,
                "cache_key": crate::data::cache::hex(spec.cache.source_sha256()),
                "warnings": warnings,
            },
        },
        "options": {
            "parity": o.parity,
            "score_decimals": o.score_decimals,
            "percentile_decimals": o.percentile_decimals,
            "min_percentile": o.min_percentile,
            "top_k": o.top_k,
            "include_noncanonical": o.include_noncanonical,
            "scoring_mode": ScoringMode::from_options(o).description(),
            "parity_library_verified": crate::percentile::parity_library_verified(o, lib.version.as_deref()),
            "known_limits": crate::percentile::KNOWN_LIMITS,
        },
        "counts": {
            "sites": {
                "read": report.input_rows,
                "used": report.used,
                "unused": report.unused_total(),
                "unused_by_reason": reasons(&report.unused),
                "scored_serthr": stats.sites_scored_serthr,
                "scored_tyr": stats.sites_scored_tyr,
                "encode_failed": stats.sites_encode_failed,
                "zero_links": stats.sites_zero_links,
            },
            "links": {
                "evaluated": stats.links_evaluated,
                "kept": stats.links_kept,
                "dropped": {
                    "min_percentile": stats.dropped_min_percentile,
                    "no_percentile": stats.dropped_no_percentile,
                    "top_k": stats.dropped_top_k,
                    "total": dropped_total,
                },
                "written": counters.links,
                "missing_percentile": counters.missing_percentile,
            },
            "edges": {
                "links_with_ids": counters.links_with_ids,
                "written": counters.edges,
                "collapsed": counters.edges_collapsed,
                "not_written": reasons(&[
                    ("no_enzyme_id".to_string(), counters.edges_no_enzyme as usize),
                    ("no_site_id".to_string(), counters.edges_no_site as usize),
                ]),
            },
            "matrices": matrices,
        },
        "outputs": outputs.iter().map(|(f, r, b, s)| json!({"file": f, "rows": r, "bytes": b, "sha256": s})).collect::<Vec<_>>(),
        "licences": {
            "licences": licences,
            "non_commercial": true,
            "no_redistribution": no_redistribution,
            "notes": LICENCE_NOTES,
            "inputs": input_licences.iter()
                .map(|(n, l, note)| json!({"name": n, "licence": l, "note": note}))
                .collect::<Vec<_>>(),
        },
        "citations": citations_value(),
    });
    if let Some((table, counts)) = context {
        manifest["context"] = table.manifest_block(counts, None);
    }
    if let Some((cal, counts)) = calibration {
        manifest["calibration"] = cal.manifest_block(counts);
    }
    if let Some((table, counts)) = gate {
        manifest["gate"] = crate::expression::manifest_block(table, counts);
    }
    manifest
}
