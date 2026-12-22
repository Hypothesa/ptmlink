//! `results.json`: the aggregates-only check, and the Markdown report generated from it.
//!
//! The report is a function of the JSON value alone ([`render_report`]): every number in it is read from
//! `results.json`, none is computed from anything else.

use serde_json::Value;
use std::fmt::Write as _;

/// Keys that would mean a per-row or per-site structure. Refused anywhere in the document.
pub const FORBIDDEN_KEYS: [&str; 22] = [
    "percentile",
    "log2_score",
    "log2",
    "site",
    "site_id",
    "sites_list",
    "enzyme_id",
    "enzyme_gene",
    "uniprot",
    "kinase_id",
    "kinase_list",
    "rows_list",
    "pairs_list",
    "scores",
    "oof",
    "labels",
    "probabilities",
    "rank",
    "rank_percentile",
    "rank_score",
    "matrix",
    "window",
];

/// The longest array allowed anywhere: grids, folds, bins and candidates are far below it; a per-row column is far
/// above it.
pub const MAX_ARRAY: usize = 256;

/// Check that a document holds aggregates only: no forbidden key, no array longer than [`MAX_ARRAY`], no string that
/// looks like a site id (`ACCESSION-S-12-phospho`). Returns every violation found.
///
/// # Errors
/// The list of violations, each with its JSON path.
pub fn check_aggregates_only(v: &Value) -> Result<(), Vec<String>> {
    let mut bad = Vec::new();
    walk(v, "$", &mut bad);
    if bad.is_empty() { Ok(()) } else { Err(bad) }
}

fn looks_like_site_id(s: &str) -> bool {
    let p: Vec<&str> = s.split('-').collect();
    p.len() == 4
        && p[1].len() == 1
        && p[1].chars().all(|c| c.is_ascii_uppercase())
        && !p[2].is_empty()
        && p[2].bytes().all(|b| b.is_ascii_digit())
        && matches!(p[3], "phospho")
        && p[0].len() >= 6
}

fn walk(v: &Value, path: &str, bad: &mut Vec<String>) {
    match v {
        Value::Object(m) => {
            for (k, x) in m {
                if FORBIDDEN_KEYS.contains(&k.as_str()) {
                    bad.push(format!("{path}.{k}: forbidden key"));
                }
                walk(x, &format!("{path}.{k}"), bad);
            }
        }
        Value::Array(a) => {
            if a.len() > MAX_ARRAY {
                bad.push(format!(
                    "{path}: array of {} items (limit {MAX_ARRAY})",
                    a.len()
                ));
            }
            for (i, x) in a.iter().enumerate() {
                walk(x, &format!("{path}[{i}]"), bad);
            }
        }
        Value::String(s) if looks_like_site_id(s) => bad.push(format!("{path}: a site id")),
        _ => {}
    }
}

fn f(v: &Value) -> String {
    match v.as_f64() {
        Some(x) => format!("{x:.4}"),
        None => "n/a".to_string(),
    }
}

fn pm(s: &Value) -> String {
    match (s["mean"].as_f64(), s["sd"].as_f64()) {
        (Some(m), Some(sd)) => format!("{m:.4} +/- {sd:.4}"),
        (Some(m), None) => format!("{m:.4}"),
        _ => "n/a".to_string(),
    }
}

fn choice(c: &Value) -> String {
    let mut parts = Vec::new();
    if let Some(r) = c["r"].as_f64() {
        parts.push(format!("r={r}"));
    }
    if let Some(t) = c["string_threshold"].as_u64() {
        parts.push(format!("string>={t}"));
    }
    if let Some(v) = c["omnipath_variant"].as_str() {
        parts.push(format!("omnipath:{v}"));
    }
    if let Some(v) = c["string_variant"].as_str() {
        parts.push(format!("string:{v}"));
    }
    if parts.is_empty() {
        "no context".to_string()
    } else {
        parts.join(" ")
    }
}

fn split_table(out: &mut String, doc: &Value, split: &str) {
    let _ = writeln!(
        out,
        "| arm | AUPRC pooled | AUPRC over folds | AUROC pooled | AUROC over folds | Brier | log-loss | P@1 | P@3 | P@10 | coverage |"
    );
    let _ = writeln!(
        out,
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
    );
    let mut rows: Vec<(&str, &Value, bool)> = Vec::new();
    for a in doc["arms"].as_array().into_iter().flatten() {
        rows.push((a["id"].as_str().unwrap_or("?"), &a["splits"][split], true));
    }
    if doc["a6"].is_object() {
        rows.push(("A6", &doc["a6"]["splits"][split], false));
    }
    for (id, s, prob) in rows {
        if !s.is_object() {
            continue;
        }
        let p = &s["pooled"];
        let pa = s["precision_at"].as_array().cloned().unwrap_or_default();
        let at = |i: usize| pa.get(i).map_or("n/a".to_string(), |x| f(&x["mean"]));
        let _ = writeln!(
            out,
            "| {id} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            f(&p["auprc"]),
            pm(&s["fold_summary"]["auprc"]),
            f(&p["auroc"]),
            pm(&s["fold_summary"]["auroc"]),
            if prob { f(&p["brier"]) } else { "n/a".into() },
            if prob {
                f(&p["log_loss"])
            } else {
                "n/a".into()
            },
            at(0),
            at(1),
            at(2),
            f(&s["coverage"]["fraction"]),
        );
    }
}

/// The Markdown report of a results document.
pub fn render_report(doc: &Value) -> String {
    let mut o = String::new();
    let id = doc["run_id"].as_str().unwrap_or("?");
    let _ = writeln!(o, "# Benchmark report: run `{id}`\n");
    let _ = writeln!(
        o,
        "*Generated by `ptmlink-bench` from `benchmarks/results/{id}/results.json`; every number below is copied from that file. Aggregates only: no per-link or per-site Kinase Library value.*\n"
    );
    let d = &doc["data"];
    let _ = writeln!(o, "## Data\n");
    let _ = writeln!(
        o,
        "{} rows (links): {} positive (curated), {} negative; {} sites, {} kinases, {} substrate proteins. {} sites had links but no curated kinase and were not used ({} links); {} duplicate sites. Curated pairs: {} given, {} used as a positive row, {} seen but not usable, {} with no link in the bundles.\n",
        d["rows"],
        d["positives"],
        d["negatives"],
        d["sites"],
        d["kinases"],
        d["substrate_proteins"],
        d["sites_without_positive"],
        d["links_in_sites_without_positive"],
        d["duplicate_sites"],
        d["curated_pairs"],
        d["curated_pairs_used_as_positive"],
        d["curated_pairs_seen_not_used"],
        d["curated_pairs_not_in_links"]
    );
    let _ = writeln!(
        o,
        "Kinase families: {}.\n",
        d["family"]["source"].as_str().unwrap_or("?")
    );
    let _ = writeln!(
        o,
        "**Closed-world caveat.** {}\n",
        doc["closed_world"].as_str().unwrap_or("")
    );
    let _ = writeln!(
        o,
        "**Label leakage.** {} Mask (`--mask-curated`): **{}**. {}\n",
        doc["label_leakage"].as_str().unwrap_or(""),
        doc["mask_curated"]["mode"].as_str().unwrap_or("?"),
        doc["mask_curated"]["note"].as_str().unwrap_or("")
    );
    let _ = writeln!(
        o,
        "**Splits.** One split holds out whole **kinases**, the other whole **substrate proteins**. {} **Intervals.** {}\n",
        doc["primary_split_note"].as_str().unwrap_or(""),
        doc["interval_note"].as_str().unwrap_or("")
    );

    let _ = writeln!(o, "## Held-out kinases (primary)\n");
    split_table(&mut o, doc, "kinase");
    let _ = writeln!(o, "\n## Held-out substrate proteins\n");
    split_table(&mut o, doc, "protein");
    let _ = writeln!(
        o,
        "\nP@k is the mean precision at k over (site, fold) units that hold at least one positive; coverage is the share of sites with at least one link at or above the threshold (probability {} for the calibrated arms).\n",
        doc["settings"]["coverage_threshold"]
    );

    let _ = writeln!(o, "## Change against motif only (A1), by fold\n");
    for split in ["kinase", "protein"] {
        let p = &doc["paired_vs_a1"][split];
        if let Some(m) = p.as_object() {
            let _ = writeln!(o, "Held-out {split}s:\n");
            let _ = writeln!(
                o,
                "| arm | delta AUPRC pooled | delta AUROC pooled | delta AUPRC over folds | folds improved |"
            );
            let _ = writeln!(o, "|---|---:|---:|---:|---:|");
            for (arm, v) in m {
                let _ = writeln!(
                    o,
                    "| {arm} | {} | {} | {} | {} of {} |",
                    f(&v["delta_auprc_pooled"]),
                    f(&v["delta_auroc_pooled"]),
                    pm(&v["delta_auprc_fold_summary"]),
                    v["folds_where_auprc_improved"],
                    v["folds_compared"]
                );
            }
            let _ = writeln!(o);
        }
    }
    let _ = writeln!(
        o,
        "An arm that does not beat motif only is reported as it is.\n"
    );

    let _ = writeln!(o, "## Settings chosen on the training folds\n");
    let _ = writeln!(
        o,
        "Each outer fold chose its setting by an inner grouped cross-validation on its training groups only (the held-out groups never entered the choice). The table lists, per arm, the choice of each outer fold of the kinase split.\n"
    );
    for a in doc["arms"].as_array().into_iter().flatten() {
        let s = &a["splits"]["kinase"];
        let _ = writeln!(
            o,
            "### {} ({})\n",
            a["id"].as_str().unwrap_or("?"),
            a["name"].as_str().unwrap_or("")
        );
        let _ = writeln!(
            o,
            "| fold | held-out kinases | train rows | test rows | chosen | lambda | isotonic |"
        );
        let _ = writeln!(o, "|---:|---:|---:|---:|---|---:|---|");
        for fc in s["fold_choices"].as_array().into_iter().flatten() {
            let _ = writeln!(
                o,
                "| {} | {} | {} | {} | {} | {} | {} |",
                fc["fold"],
                fc["n_test_groups"],
                fc["n_train"],
                fc["n_test"],
                choice(&fc["chosen"]),
                f(&fc["lambda"]),
                fc["isotonic"]
            );
        }
        let cs = &s["choice_summary"];
        let _ = writeln!(
            o,
            "\nMost frequent across folds: {} ({} of {} folds). Chosen on all rows (no held-out data): {}, lambda {}.\n",
            choice(&cs["most_frequent"]),
            cs["most_frequent_in_folds"],
            s["outer_folds"],
            choice(&a["chosen_on_all_rows"]["candidate"]),
            f(&a["chosen_on_all_rows"]["lambda"])
        );
    }

    if doc["a6"].is_object() {
        let p = &doc["pynetworkin"];
        let _ = writeln!(o, "## pynetworkin (A6)\n");
        let _ = writeln!(
            o,
            "Format read: {}. {} rows read, {} bad rows; {} pairs mapped to benchmark rows, {} benchmark rows scored and {} not reported (ranked last, not scored 0).\n",
            p["format_verified_against"].as_str().unwrap_or("?"),
            p["rows_read"],
            p["bad_rows"],
            p["pairs_mapped"],
            p["benchmark_rows_scored"],
            p["benchmark_rows_not_reported"]
        );
        if let Some(m) = p["unmapped_by_reason"].as_object() {
            let _ = writeln!(o, "Rows not mapped, by reason:\n");
            for (k, v) in m {
                let _ = writeln!(o, "- `{k}`: {v}");
            }
            let _ = writeln!(o);
        }
        let c = &p["pair_comparison"];
        let _ = writeln!(
            o,
            "Pairs, ptmlink arm {} against pynetworkin ({}; {}):\n",
            c["ptmlink_arm"].as_str().unwrap_or("?"),
            c["ptmlink_finds"].as_str().unwrap_or(""),
            c["pynetworkin_finds"].as_str().unwrap_or("")
        );
        let _ = writeln!(o, "| group | pairs | of them curated |");
        let _ = writeln!(o, "|---|---:|---:|");
        if let Some(m) = c["pairs"].as_object() {
            for (k, v) in m {
                let _ = writeln!(o, "| {k} | {} | {} |", v["pairs"], v["curated"]);
            }
        }
        let _ = writeln!(
            o,
            "\nUniverse: {}\n\nThe list of the pairs only pynetworkin finds stays local (git-ignored); it is not part of this report.\n",
            c["universe"].as_str().unwrap_or("")
        );
    }

    let _ = writeln!(o, "## Per kinase family (held-out kinases, pooled)\n");
    let fams: Vec<String> = doc["arms"][0]["splits"]["kinase"]["per_family"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x["family"].as_str().map(str::to_owned))
        .collect();
    let arms: Vec<&Value> = doc["arms"].as_array().into_iter().flatten().collect();
    let _ = write!(o, "| family | positives |");
    for a in &arms {
        let _ = write!(
            o,
            " {} AUROC | {} AUPRC |",
            a["id"].as_str().unwrap_or("?"),
            a["id"].as_str().unwrap_or("?")
        );
    }
    let _ = writeln!(o);
    let _ = write!(o, "|---|---:|");
    for _ in &arms {
        let _ = write!(o, "---:|---:|");
    }
    let _ = writeln!(o);
    for fam in &fams {
        let find = |a: &Value| {
            a["splits"]["kinase"]["per_family"]
                .as_array()
                .and_then(|l| l.iter().find(|x| x["family"].as_str() == Some(fam)))
                .cloned()
                .unwrap_or(Value::Null)
        };
        let pos = arms
            .first()
            .map(|a| find(a)["positives"].clone())
            .unwrap_or(Value::Null);
        let _ = write!(o, "| {fam} | {pos} |");
        for a in &arms {
            let x = find(a);
            let _ = write!(o, " {} | {} |", f(&x["auroc"]), f(&x["auprc"]));
        }
        let _ = writeln!(o);
    }
    let _ = writeln!(
        o,
        "\nA family with one class in the held-out rows has no AUROC (n/a).\n"
    );

    let _ = writeln!(
        o,
        "## Reliability (A-arms, held-out kinases, pooled; 10 equal-width bins)\n"
    );
    for a in &arms {
        let _ = writeln!(o, "{}:\n", a["id"].as_str().unwrap_or("?"));
        let _ = writeln!(o, "| bin | rows | mean predicted | observed |");
        let _ = writeln!(o, "|---|---:|---:|---:|");
        for b in a["splits"]["kinase"]["reliability"]
            .as_array()
            .into_iter()
            .flatten()
        {
            let _ = writeln!(
                o,
                "| {:.1}-{:.1} | {} | {} | {} |",
                b["lo"].as_f64().unwrap_or(0.0),
                b["hi"].as_f64().unwrap_or(0.0),
                b["n"],
                f(&b["mean_predicted"]),
                f(&b["observed"])
            );
        }
        let _ = writeln!(o);
    }

    let _ = writeln!(o, "## Inputs and versions\n");
    let _ = writeln!(
        o,
        "Threads: {}. Total time: {:.1} s (fitting {:.1} s).\n",
        doc["threads"],
        doc["timings"]["total_seconds"].as_f64().unwrap_or(0.0),
        doc["timings"]["fit_seconds"].as_f64().unwrap_or(0.0)
    );
    if let Some(v) = doc["inputs"]["software"].as_object() {
        for (k, x) in v {
            let _ = writeln!(
                o,
                "- {k}: {}",
                x.as_str().map_or(x.to_string(), str::to_owned)
            );
        }
        let _ = writeln!(o);
    }
    let _ = writeln!(o, "## What was not run\n");
    for x in doc["not_run"].as_array().into_iter().flatten() {
        let _ = writeln!(o, "- {}", x.as_str().unwrap_or(""));
    }
    for x in doc["arms_not_run"].as_array().into_iter().flatten() {
        let _ = writeln!(
            o,
            "- arm {}: {}",
            x["arm"].as_str().unwrap_or("?"),
            x["reason"].as_str().unwrap_or("")
        );
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn accepts_aggregates() {
        let v = json!({"a": {"auprc": 0.5, "folds": [1, 2, 3], "family": "CMGC"}});
        assert!(check_aggregates_only(&v).is_ok());
    }

    #[test]
    fn refuses_forbidden_keys_long_arrays_and_site_ids() {
        let v = json!({"x": {"percentile": 1}});
        assert!(check_aggregates_only(&v).is_err());
        let long: Vec<u32> = (0..300).collect();
        assert!(check_aggregates_only(&json!({"x": long})).is_err());
        let v = json!({"x": ["Q0P001-S-10-phospho"]});
        let e = check_aggregates_only(&v).unwrap_err();
        assert!(e[0].contains("site id"), "{e:?}");
        // an accession alone, a gene or a number is not a site id
        assert!(check_aggregates_only(&json!({"x": ["Q0P001", "CDK2", "S-1"]})).is_ok());
    }
}
