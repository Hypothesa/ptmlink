//! The parity gate (v0.1, spec section 9): ptmlink against `kinase-library==1.8.0`.
//!
//! The reference is written by `tools/parity/make_reference.py` into `$PTMLINK_PARITY_DIR` (outside the repository;
//! it holds Kinase Library derived values, which are never committed). `$PTMLINK_KL_DIR` is the package's
//! `databases` directory (the pip-installed `kinase_library/databases`, or a fetched copy). Both are needed.
//!
//! For every reference window and every matrix of its type, the test asserts, with exact equality and no
//! tolerance:
//!
//! * the log2 score, after the package's rounding (4 decimals, half to even), equals the package's;
//! * the percentile (2 decimals) equals the package's;
//! * the rank by percentile and the rank by score equal the package's, over the canonical kinases (the package
//!   default) and over every matrix (`non_canonical=True`).
//!
//! Windows the package rejects must be rejected by ptmlink's window encoder; a window the package pads or trims
//! (an odd length other than 15) is rejected by ptmlink by design and counted separately.
//!
//! A mismatch prints a compact table (count per quantity, the first 20 offending cells) and fails the test. The
//! test is a gate: when it fails, the cause is fixed in the scorer, never in this file.
//!
//! The test is `#[ignore]`d: run it with `cargo test --release --test parity -- --include-ignored`. When the two
//! environment variables are unset it prints a message and passes without comparing, unless
//! `PTMLINK_PARITY_REQUIRE` is set (CI sets it), in which case it fails.

use ptmlink::data::cache::{Cache, KindCache, load_or_build};
use ptmlink::data::{KinaseLibrary, Kind};
use ptmlink::percentile::{RankMatrix, percentiles, rank_percentile, rank_score, round_scores};
use ptmlink::score::{Options, ScoreMatrix, score_windows};
use ptmlink::window::{Acceptor, EncodeOptions, Window, WindowError, encode_with};
use std::collections::HashMap;
use std::path::PathBuf;
use std::time::Instant;

struct WindowRow {
    id: String,
    window: String,
    pp: bool,
    kind: String,
    status: String,
    category: String,
}

struct ScoreRow {
    kinase: String,
    canonical: bool,
    score: f64,
    percentile: f64,
    rank_percentile: Option<u32>,
    rank_score: Option<u32>,
    rank_percentile_all: u32,
    rank_score_all: u32,
}

struct Finding {
    quantity: &'static str,
    window_id: String,
    window: String,
    kinase: String,
    ours: String,
    theirs: String,
}

fn read_windows(dir: &std::path::Path) -> Vec<WindowRow> {
    let text = std::fs::read_to_string(dir.join("windows.tsv")).expect("windows.tsv");
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert!(f.len() >= 7, "bad windows.tsv line: {l}");
            WindowRow {
                id: f[0].to_string(),
                window: f[2].replace("<TAB>", "\t").replace("<NL>", "\n"),
                pp: f[3] == "1",
                kind: f[4].to_string(),
                status: f[5].to_string(),
                category: f[6].to_string(),
            }
        })
        .collect()
}

fn read_scores(dir: &std::path::Path) -> HashMap<String, Vec<ScoreRow>> {
    let text = std::fs::read_to_string(dir.join("scores.tsv")).expect("scores.tsv");
    let mut map: HashMap<String, Vec<ScoreRow>> = HashMap::new();
    for l in text.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f.len(), 9, "bad scores.tsv line: {l}");
        let canonical = f[2] == "1";
        let opt = |s: &str| -> Option<u32> { (!s.is_empty()).then(|| s.parse().unwrap()) };
        map.entry(f[0].to_string()).or_default().push(ScoreRow {
            kinase: f[1].to_string(),
            canonical,
            score: f[3].parse().unwrap(),
            percentile: f[4].parse().unwrap(),
            rank_percentile: opt(f[5]),
            rank_score: opt(f[6]),
            rank_percentile_all: f[7].parse().unwrap(),
            rank_score_all: f[8].parse().unwrap(),
        });
    }
    map
}

fn kind_of(name: &str) -> Kind {
    match name {
        "ser_thr" => Kind::SerThr,
        "tyrosine" => Kind::Tyrosine,
        other => panic!("unknown kind {other}"),
    }
}

/// Everything ptmlink computes for one family's windows.
struct Ours {
    scores: ScoreMatrix,
    pct: ScoreMatrix,
    rank_pct_all: RankMatrix,
    rank_score_all: RankMatrix,
    rank_pct_canon: RankMatrix,
    rank_score_canon: RankMatrix,
    canon_cols: Vec<usize>,
}

fn compute(kc: &KindCache, windows: &[Window], opts: &Options) -> Ours {
    let raw = score_windows(kc, windows, opts).expect("score");
    let scores = round_scores(&raw, opts);
    let pct = percentiles(kc, &raw, opts).expect("percentiles");
    let canon_cols: Vec<usize> = kc
        .kinases()
        .iter()
        .enumerate()
        .filter(|(_, k)| k.is_canonical())
        .map(|(i, _)| i)
        .collect();
    Ours {
        rank_pct_all: rank_percentile(&pct),
        rank_score_all: rank_score(&scores),
        rank_pct_canon: rank_percentile(&pct.select_columns(&canon_cols)),
        rank_score_canon: rank_score(&scores.select_columns(&canon_cols)),
        scores,
        pct,
        canon_cols,
    }
}

#[test]
#[ignore = "needs PTMLINK_PARITY_DIR and PTMLINK_KL_DIR; run with --include-ignored"]
fn parity_with_kinase_library_1_8_0() {
    let (parity_dir, kl_dir) = match (
        std::env::var_os("PTMLINK_PARITY_DIR"),
        std::env::var_os("PTMLINK_KL_DIR"),
    ) {
        (Some(p), Some(k)) => (PathBuf::from(p), PathBuf::from(k)),
        _ => {
            let msg = "parity: SKIPPED (set PTMLINK_PARITY_DIR to the output of tools/parity/make_reference.py \
                       and PTMLINK_KL_DIR to the kinase_library/databases directory); nothing was compared";
            assert!(
                std::env::var_os("PTMLINK_PARITY_REQUIRE").is_none(),
                "{msg}, and PTMLINK_PARITY_REQUIRE is set"
            );
            eprintln!("{msg}");
            return;
        }
    };
    let t_total = Instant::now();

    // ptmlink's compact cache of the real library. A temporary directory unless PTMLINK_CACHE is set.
    let tmp;
    let cache_dir = match std::env::var_os("PTMLINK_CACHE") {
        Some(d) => PathBuf::from(d),
        None => {
            tmp = tempfile::tempdir().expect("tempdir");
            tmp.path().to_path_buf()
        }
    };
    let lib = KinaseLibrary::open(&kl_dir).expect("open the Kinase Library databases directory");
    let t_cache = Instant::now();
    let (cache, _origin): (Cache, _) = load_or_build(&lib, &cache_dir).expect("cache");
    let cache_secs = t_cache.elapsed().as_secs_f64();

    let windows = read_windows(&parity_dir);
    let reference = read_scores(&parity_dir);
    let opts = Options::default();
    assert!(opts.parity, "the gate runs in parity mode");

    let mut findings: Vec<Finding> = Vec::new();
    let mut counts: HashMap<&'static str, usize> = HashMap::new();
    let mut by_design_odd_length = 0usize;
    let mut rejected_both = 0usize;
    let mut comparisons = 0usize;
    let mut compared_windows = 0usize;
    let mut matrices_seen: HashMap<&str, usize> = HashMap::new();

    // 1. Encode every window; check the rejections agree.
    let mut ok_by_kind: HashMap<String, Vec<(&WindowRow, Window)>> = HashMap::new();
    for w in &windows {
        let enc = encode_with(
            &w.window,
            EncodeOptions {
                priming: w.pp,
                ..Default::default()
            },
        );
        match (w.status.as_str(), enc) {
            ("rejected", Err(_)) => rejected_both += 1,
            ("rejected", Ok(_)) => {
                *counts.entry("accepted_but_package_rejects").or_default() += 1;
                findings.push(Finding {
                    quantity: "accepted_but_package_rejects",
                    window_id: w.id.clone(),
                    window: w.window.clone(),
                    kinase: String::new(),
                    ours: "accepted".into(),
                    theirs: format!("rejected ({})", w.category),
                });
            }
            ("ok", Err(WindowError::Length { found })) if found % 2 == 1 && found != 15 => {
                by_design_odd_length += 1;
            }
            ("ok", Err(e)) => {
                *counts.entry("rejected_but_package_accepts").or_default() += 1;
                findings.push(Finding {
                    quantity: "rejected_but_package_accepts",
                    window_id: w.id.clone(),
                    window: w.window.clone(),
                    kinase: String::new(),
                    ours: format!("rejected: {e}"),
                    theirs: format!("accepted ({})", w.category),
                });
            }
            ("ok", Ok(enc)) => {
                let kind_ours = Acceptor::of(&enc).kind();
                if kind_ours != kind_of(&w.kind) {
                    *counts.entry("kind").or_default() += 1;
                    findings.push(Finding {
                        quantity: "kind",
                        window_id: w.id.clone(),
                        window: w.window.clone(),
                        kinase: String::new(),
                        ours: format!("{kind_ours:?}"),
                        theirs: w.kind.clone(),
                    });
                    continue;
                }
                ok_by_kind.entry(w.kind.clone()).or_default().push((w, enc));
            }
            (other, _) => panic!("unknown status {other}"),
        }
    }

    // 2. Score each family's windows in one batch and compare every cell.
    let t_score = Instant::now();
    let mut score_secs = 0.0;
    for (kind_name, rows) in &ok_by_kind {
        let kc = cache.kind(kind_of(kind_name)).expect("kind in the cache");
        let encoded: Vec<Window> = rows.iter().map(|(_, e)| *e).collect();
        let t = Instant::now();
        let ours = compute(kc, &encoded, &opts);
        score_secs += t.elapsed().as_secs_f64();
        let col_of: HashMap<String, usize> = kc
            .kinases()
            .iter()
            .enumerate()
            .map(|(i, k)| (k.matrix_name.to_ascii_uppercase(), i))
            .collect();
        let canon_pos: HashMap<usize, usize> = ours
            .canon_cols
            .iter()
            .enumerate()
            .map(|(p, &c)| (c, p))
            .collect();
        *matrices_seen
            .entry(if kind_name == "ser_thr" {
                "ser_thr"
            } else {
                "tyrosine"
            })
            .or_default() = kc.kinases().len();

        for (i, (w, _)) in rows.iter().enumerate() {
            let refrows = reference
                .get(&w.id)
                .unwrap_or_else(|| panic!("no reference rows for {}", w.id));
            compared_windows += 1;
            if refrows.len() != kc.kinases().len() {
                *counts.entry("matrix_set").or_default() += 1;
                findings.push(Finding {
                    quantity: "matrix_set",
                    window_id: w.id.clone(),
                    window: w.window.clone(),
                    kinase: String::new(),
                    ours: format!("{} matrices", kc.kinases().len()),
                    theirs: format!("{} matrices", refrows.len()),
                });
                continue;
            }
            let s_row = ours.scores.row(i).unwrap();
            let p_row = ours.pct.row(i).unwrap();
            let rpa = ours.rank_pct_all.row(i).unwrap();
            let rsa = ours.rank_score_all.row(i).unwrap();
            let rpc = ours.rank_pct_canon.row(i).unwrap();
            let rsc = ours.rank_score_canon.row(i).unwrap();
            for r in refrows {
                let Some(&c) = col_of.get(&r.kinase.to_ascii_uppercase()) else {
                    *counts.entry("matrix_set").or_default() += 1;
                    findings.push(Finding {
                        quantity: "matrix_set",
                        window_id: w.id.clone(),
                        window: w.window.clone(),
                        kinase: r.kinase.clone(),
                        ours: "absent".into(),
                        theirs: "present".into(),
                    });
                    continue;
                };
                let mut check =
                    |quantity: &'static str, ours: String, theirs: String, equal: bool| {
                        comparisons += 1;
                        if !equal {
                            *counts.entry(quantity).or_default() += 1;
                            findings.push(Finding {
                                quantity,
                                window_id: w.id.clone(),
                                window: w.window.clone(),
                                kinase: r.kinase.clone(),
                                ours,
                                theirs,
                            });
                        }
                    };
                check(
                    "score",
                    format!("{:?}", s_row[c]),
                    format!("{:?}", r.score),
                    s_row[c] == r.score,
                );
                check(
                    "percentile",
                    format!("{:?}", p_row[c]),
                    format!("{:?}", r.percentile),
                    p_row[c] == r.percentile,
                );
                check(
                    "rank_percentile_all",
                    rpa[c].to_string(),
                    r.rank_percentile_all.to_string(),
                    rpa[c] == r.rank_percentile_all,
                );
                check(
                    "rank_score_all",
                    rsa[c].to_string(),
                    r.rank_score_all.to_string(),
                    rsa[c] == r.rank_score_all,
                );
                // canonical ranks exist only for canonical kinases, and the flag must agree
                let ours_canon = canon_pos.get(&c);
                check(
                    "canonical_flag",
                    ours_canon.is_some().to_string(),
                    r.canonical.to_string(),
                    ours_canon.is_some() == r.canonical,
                );
                if let (Some(&p), true) = (ours_canon, r.canonical) {
                    check(
                        "rank_percentile",
                        rpc[p].to_string(),
                        format!("{:?}", r.rank_percentile),
                        Some(rpc[p]) == r.rank_percentile,
                    );
                    check(
                        "rank_score",
                        rsc[p].to_string(),
                        format!("{:?}", r.rank_score),
                        Some(rsc[p]) == r.rank_score,
                    );
                }
            }
        }
    }
    let _ = t_score;
    let mismatches: usize = counts.values().sum();

    let mut summary = format!(
        "PARITY RESULT: windows={} compared_windows={} rejected_by_both={} odd_length_rejected_by_design={} \
         matrices(ser_thr={}, tyrosine={}) comparisons={} mismatches={} cache_seconds={:.2} \
         scoring_seconds={:.2} total_seconds={:.2}",
        windows.len(),
        compared_windows,
        rejected_both,
        by_design_odd_length,
        matrices_seen.get("ser_thr").copied().unwrap_or(0),
        matrices_seen.get("tyrosine").copied().unwrap_or(0),
        comparisons,
        mismatches,
        cache_secs,
        score_secs,
        t_total.elapsed().as_secs_f64(),
    );
    if mismatches > 0 {
        summary.push_str(
            "\nFINDING: ptmlink and kinase-library==1.8.0 disagree. Count per quantity:\n",
        );
        let mut keys: Vec<_> = counts.iter().collect();
        keys.sort();
        for (q, n) in keys {
            summary.push_str(&format!("  {q}: {n}\n"));
        }
        summary.push_str(
            "First 20 offending cells (quantity, window id, window, matrix, ours, theirs):\n",
        );
        for f in findings.iter().take(20) {
            summary.push_str(&format!(
                "  {}\t{}\t{}\t{}\t{}\t{}\n",
                f.quantity, f.window_id, f.window, f.kinase, f.ours, f.theirs
            ));
        }
    }
    println!("{summary}");
    assert_eq!(
        mismatches, 0,
        "parity gate failed: this is a finding, fix the cause in the scorer, do not widen anything\n{summary}"
    );
    assert!(
        comparisons > 0,
        "nothing was compared: the reference is empty"
    );
}

// ---------------------------------------------------------------------------------------------------------------
// Second gate: the same reference through the user-facing pipeline, `links::score` and `links::score_stream`.
//
// The first test checks the scorer, the percentile and the ranks as functions. This one checks that the pipeline
// users call (family grouping, kinase indexing, the canonical subset, `min_percentile`, `top_k`, the `Links`
// columns, chunking) attaches the right value to the right kinase: every kept link must equal the reference cell of
// the same (window, matrix), and the selection must equal the selection made directly on the reference values with
// the documented rule (percentile >= min, then percentile descending, score descending, matrix order, first k).
// ---------------------------------------------------------------------------------------------------------------

use ptmlink::links::{Links, ScoreControl, score, score_stream};
use ptmlink::sites::{Shape, SiteRecord, SiteReport, SiteStatus, SiteTable};

/// What one run through the pipeline is checked against.
struct LinkCheck<'a> {
    cache: &'a Cache,
    table: &'a SiteTable,
    /// Reference window id of every table record.
    ids: &'a [String],
    reference: &'a HashMap<String, Vec<ScoreRow>>,
}

impl LinkCheck<'_> {
    /// Candidates of one window as the pipeline defines them, from the reference only, in matrix (cache) order, as
    /// `(cache index of the matrix, reference row)`.
    fn expected(&self, id: &str, kind: Kind, opts: &Options) -> Vec<(usize, &ScoreRow)> {
        let kc = self.cache.kind(kind).unwrap();
        let col_of: HashMap<String, usize> = kc
            .kinases()
            .iter()
            .enumerate()
            .map(|(i, k)| (k.matrix_name.to_ascii_uppercase(), i))
            .collect();
        let mut v: Vec<(usize, &ScoreRow)> = self.reference[id]
            .iter()
            .filter(|r| opts.include_noncanonical || r.canonical)
            .map(|r| (col_of[&r.kinase.to_ascii_uppercase()], r))
            .collect();
        v.sort_by_key(|(c, _)| *c);
        v
    }

    /// Compare the links with the reference; returns the number of comparisons. Panics with the first findings.
    fn check(&self, links: &Links, opts: &Options, label: &str) -> usize {
        let mut per_site: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, &site) in links.site.iter().enumerate() {
            per_site.entry(site).or_default().push(i);
        }
        let mut findings: Vec<String> = Vec::new();
        let mut compared = 0usize;
        for (s, rec) in self.table.records.iter().enumerate() {
            let window =
                encode_with(rec.window.as_deref().unwrap(), EncodeOptions::default()).unwrap();
            let kind = Acceptor::of(&window).kind();
            let mut exp = self.expected(&self.ids[s], kind, opts);
            // the documented selection, applied to the reference values
            if let Some(m) = opts.min_percentile {
                exp.retain(|(_, r)| r.percentile >= m);
            }
            exp.sort_by(|(ca, a), (cb, b)| {
                b.percentile
                    .total_cmp(&a.percentile)
                    .then(b.score.total_cmp(&a.score))
                    .then(ca.cmp(cb))
            });
            if let Some(k) = opts.top_k {
                exp.truncate(k);
            }
            let got = per_site.get(&s).map_or(&[][..], Vec::as_slice);
            let want: Vec<String> = exp
                .iter()
                .map(|(_, r)| r.kinase.to_ascii_uppercase())
                .collect();
            let have: Vec<String> = got
                .iter()
                .map(|&i| links.matrix(i).to_ascii_uppercase())
                .collect();
            compared += 1;
            if want != have {
                findings.push(format!(
                    "{label}: window {} selected {:?} expected {:?}",
                    self.ids[s],
                    &have[..have.len().min(6)],
                    &want[..want.len().min(6)]
                ));
                continue;
            }
            for (&i, (_, r)) in got.iter().zip(&exp) {
                let ours_ranks = (Some(links.rank_percentile[i]), Some(links.rank_score[i]));
                let (rp, rs) = if opts.include_noncanonical {
                    (Some(r.rank_percentile_all), Some(r.rank_score_all))
                } else {
                    (r.rank_percentile, r.rank_score)
                };
                for (q, ok) in [
                    ("link score", links.log2_score[i] == r.score),
                    ("link percentile", links.percentile[i] == r.percentile),
                    ("link rank_percentile", ours_ranks.0 == rp),
                    ("link rank_score", ours_ranks.1 == rs),
                    (
                        "link kind",
                        links.kin_type(i)
                            == if kind == Kind::SerThr {
                                "ser_thr"
                            } else {
                                "tyrosine"
                            },
                    ),
                ] {
                    compared += 1;
                    if !ok {
                        findings.push(format!(
                            "{label}: {q}: window {} matrix {}",
                            self.ids[s], r.kinase
                        ));
                    }
                }
            }
        }
        assert!(
            findings.is_empty(),
            "parity through links::score failed ({} findings); first 20:\n{}",
            findings.len(),
            findings
                .iter()
                .take(20)
                .cloned()
                .collect::<Vec<_>>()
                .join("\n")
        );
        compared
    }
}

#[test]
#[ignore = "needs PTMLINK_PARITY_DIR and PTMLINK_KL_DIR; run with --include-ignored"]
fn parity_through_links_score() {
    let (parity_dir, kl_dir) = match (
        std::env::var_os("PTMLINK_PARITY_DIR"),
        std::env::var_os("PTMLINK_KL_DIR"),
    ) {
        (Some(p), Some(k)) => (PathBuf::from(p), PathBuf::from(k)),
        _ => {
            let msg = "parity (links): SKIPPED (set PTMLINK_PARITY_DIR and PTMLINK_KL_DIR); nothing was compared";
            assert!(
                std::env::var_os("PTMLINK_PARITY_REQUIRE").is_none(),
                "{msg}, and PTMLINK_PARITY_REQUIRE is set"
            );
            eprintln!("{msg}");
            return;
        }
    };
    let tmp = tempfile::tempdir().expect("tempdir");
    let lib = KinaseLibrary::open(&kl_dir).expect("open the Kinase Library databases directory");
    let (cache, _): (Cache, _) = load_or_build(&lib, tmp.path()).expect("cache");
    let windows = read_windows(&parity_dir);
    let reference = read_scores(&parity_dir);

    // Windows the package scores without priming and that ptmlink accepts (no padding of odd lengths).
    let mut ids: Vec<String> = Vec::new();
    let mut records: Vec<SiteRecord> = Vec::new();
    for w in &windows {
        if w.status != "ok" || w.pp || encode_with(&w.window, EncodeOptions::default()).is_err() {
            continue;
        }
        ids.push(w.id.clone());
        records.push(SiteRecord {
            input_row: records.len() + 1,
            site_id: None,
            uniprot: None,
            residue: None,
            position: None,
            ptm: None,
            window: Some(w.window.clone()),
            status: SiteStatus::Used,
        });
    }
    assert!(records.len() > 1000, "too few windows: {}", records.len());
    let n = records.len();
    let table = SiteTable {
        report: SiteReport {
            input_rows: n,
            used: n,
            unused: Vec::new(),
            shape: Shape::Window,
            ptm_assumed: false,
        },
        records,
        source_sha256: String::new(),
    };
    let chk = LinkCheck {
        cache: &cache,
        table: &table,
        ids: &ids,
        reference: &reference,
    };

    let with = |min: Option<f64>, k: Option<usize>, nc: bool| {
        let mut o = Options::default();
        o.min_percentile = min;
        o.top_k = k;
        o.include_noncanonical = nc;
        o
    };
    let runs: Vec<(&str, Options)> = vec![
        ("canonical, all links", with(None, None, false)),
        ("all matrices, all links", with(None, None, true)),
        ("min_percentile 90", with(Some(90.0), None, false)),
        ("top_k 5", with(None, Some(5), false)),
        (
            "min_percentile 75 and top_k 3, all matrices",
            with(Some(75.0), Some(3), true),
        ),
    ];
    let mut comparisons = 0usize;
    for (label, opts) in &runs {
        let (links, stats) = score(&cache, &table, opts, &ScoreControl::default()).expect("score");
        comparisons += chk.check(&links, opts, label);
        assert_eq!(
            stats
                .links_per_site
                .iter()
                .map(|&x| u64::from(x))
                .sum::<u64>(),
            stats.links_kept,
            "{label}"
        );
        // the streamed run, in small chunks, is the same links as the collected one
        let mut ctl = ScoreControl::default();
        ctl.chunk_sites = 331;
        let mut streamed: Option<Links> = None;
        score_stream(
            &cache,
            &table,
            opts,
            &ctl,
            |ch| -> Result<(), std::convert::Infallible> {
                match &mut streamed {
                    None => streamed = Some(ch.clone()),
                    Some(s) => {
                        s.site.extend_from_slice(&ch.site);
                        s.kinase.extend_from_slice(&ch.kinase);
                        s.log2_score.extend_from_slice(&ch.log2_score);
                        s.percentile.extend_from_slice(&ch.percentile);
                        s.rank_percentile.extend_from_slice(&ch.rank_percentile);
                        s.rank_score.extend_from_slice(&ch.rank_score);
                    }
                }
                Ok(())
            },
        )
        .expect("stream");
        assert_eq!(
            streamed.as_ref(),
            Some(&links),
            "{label}: streamed in chunks of 331 differs from collected"
        );
    }
    println!(
        "PARITY LINKS RESULT: sites={n} runs={} comparisons={comparisons} mismatches=0",
        runs.len()
    );
    assert!(comparisons > 0);
}
