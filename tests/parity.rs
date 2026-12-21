//! The parity gate (v0.1, spec section 9): ptmlink against `kinase-library==1.8.0`, **batch route**
//! (`PhosphoProteomics(..., pad=False, pp=pp, drop_invalid_subs=True).score(values_only=True)` and
//! `.percentile(values_only=True)`, as ptmweave calls it; owner decision of 2026-12-21).
//!
//! The reference is written by `tools/parity/make_reference.py` into `$PTMLINK_PARITY_DIR` (outside the repository;
//! it holds Kinase Library derived values, which are never committed). `$PTMLINK_KL_DIR` is the package's
//! `databases` directory (the pip-installed `kinase_library/databases`, or a fetched copy). Both are needed.
//!
//! For every reference window and every matrix of its type, the test asserts, with exact equality and no
//! tolerance:
//!
//! * the log2 score, `round(round(dot, 3) + log2(favorability), 3)` with halves to even, equals the package's;
//! * the percentile (2 decimals) equals the package's;
//! * the rank by percentile and the rank by score equal the package's, over the canonical kinases (the package
//!   default) and over every matrix (`non_canonical=True`).
//!
//! # Why the score stage separates half-way cells (a finding, measured 2026-12-21)
//!
//! The package's matrices are written with 4 decimals, so a sum of matrix terms is an exact multiple of 1e-4 and
//! about one cell in ten is **half-way** at the third decimal (the sum ends in 5): `np.round` then depends on the
//! last bit of a floating-point sum. The package sums with `np.dot` on an `int64` window matrix, which numpy casts
//! and hands to OpenBLAS; the order of that sum depends on the kernel, the CPU and the number of windows in the
//! call. The same window scored in a batch of 64 and in a batch of 653 gives a different rounded score in about
//! 0.4 % of its cells, all half-way ones (probe in the task R1 report). The batch route is therefore not a function
//! of the window at half-way cells, and no deterministic implementation equals it there. (The earlier per-site gate
//! rounded to 4 decimals, the grid itself, and did not see this.)
//!
//! So the test holds each stage to the package as exactly as that stage can be defined, and states what it could not:
//!
//! 1. **Score**: every cell whose exact decimal dot is *not* half-way must be equal. A half-way cell is classified
//!    by integer arithmetic on the matrices (`exact_dot_units`); there the package's value, and ours, must be one of
//!    the two rounded neighbours (`tie_candidates`), and the rate of equality is printed.
//! 2. **Percentile**: `percentile_of` applied to the package's own score must equal the package's percentile, for
//!    every cell. Exact.
//! 3. **Ranks**: ptmlink's ranks of the package's own scores and percentiles must equal the package's ranks, for
//!    every cell, canonical and all matrices. Exact.
//! 4. End to end (windows to ranks) agreement is printed per quantity, not asserted; the percentile of a
//!    determinate cell is asserted.
//!
//! The set of windows the package drops (`drop_invalid_subs=True`) must equal the set ptmlink's window encoder
//! rejects, in both directions; a window the package pads or trims (an odd length other than 15) is rejected by
//! ptmlink by design and counted separately.
//!
//! **Informational, not asserted:** `stored.tsv` holds the package's *stored* reference score of each window
//! sampled from its reference phosphoproteome. The test prints how often ptmlink's score equals it (the package's
//! live batch scores differ from its own stored file in about 2 % of cells, a known upstream difference, see
//! `docs/method.md`); nothing is compared with a tolerance and nothing is asserted on it.
//!
//! A mismatch prints a compact table (count per quantity, the first 20 offending cells) and fails the test. The
//! test is a gate: when it fails, the cause is fixed in the scorer, never in this file.
//!
//! The test is `#[ignore]`d: run it with `cargo test --release --test parity -- --include-ignored`. When the two
//! environment variables are unset it prints a message and passes without comparing, unless
//! `PTMLINK_PARITY_REQUIRE` is set (CI sets it), in which case it fails.

use ptmlink::data::cache::{Cache, KindCache, load_or_build};
use ptmlink::data::{KinaseLibrary, Kind};
use ptmlink::percentile::{
    RankMatrix, percentile_of, percentiles, rank_percentile, rank_score, round_half_even,
    round_scores,
};
use ptmlink::score::{Options, ScoreMatrix, score_windows};
use ptmlink::window::{
    Acceptor, EncodeOptions, FLANK, OTHER, PAD, Window, WindowError, encode_with, slot_of_position,
};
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
    /// Score and percentile of the call over the canonical kinases only, from which the canonical ranks come.
    score_canon: Option<f64>,
    percentile_canon: Option<f64>,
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
        assert_eq!(f.len(), 11, "bad scores.tsv line: {l}");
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
            score_canon: (!f[9].is_empty()).then(|| f[9].parse().unwrap()),
            percentile_canon: (!f[10].is_empty()).then(|| f[10].parse().unwrap()),
        });
    }
    map
}

/// `stored.tsv` (window id, kinase, stored reference score), if the reference directory has it.
fn read_stored(dir: &std::path::Path) -> Option<HashMap<String, HashMap<String, f64>>> {
    let text = std::fs::read_to_string(dir.join("stored.tsv")).ok()?;
    let mut map: HashMap<String, HashMap<String, f64>> = HashMap::new();
    for l in text.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f.len(), 3, "bad stored.tsv line: {l}");
        map.entry(f[0].to_string())
            .or_default()
            .insert(f[1].to_ascii_uppercase(), f[2].parse().unwrap());
    }
    Some(map)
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

/// Exact integer dot product of a window with every matrix of a family, in units of 1e-4 (the matrices of the
/// package are written with 4 decimals). Panics if a matrix value is off that grid: then half-way cells could not
/// be told apart and the gate would need a different design.
fn exact_dot_units(kc: &KindCache, w: &Window) -> Vec<i64> {
    let n = kc.kinases().len();
    let mut units = vec![0i64; n];
    for (pi, &p) in kc.positions().iter().enumerate() {
        let code = w[slot_of_position(p).expect("position in window")];
        if code == PAD || code == OTHER {
            continue;
        }
        let row = kc.row(pi, code as usize).expect("matrix row");
        for (u, &v) in units.iter_mut().zip(row) {
            let k = (v * 1e4).round();
            assert!(
                (v * 1e4 - k).abs() < 1e-6,
                "matrix value {v} is not on the 1e-4 grid"
            );
            *u += k as i64;
        }
    }
    units
}

/// The two scores a half-way cell can have in the batch route: the matrix sum rounded down or up at the third
/// decimal (`lo`, `lo + 1` thousandths), then the favorability term and the second rounding.
fn tie_candidates(kc: &KindCache, w: &Window, c: usize, units: i64, opts: &Options) -> (f64, f64) {
    let lo = units.div_euclid(10);
    let fav = if kc.kind() == Kind::SerThr {
        let (s, t) = kc.favorability()[c];
        if w[FLANK] == 20 { s } else { t }.log2()
    } else {
        0.0
    };
    let one = |thousandths: i64| {
        let r = thousandths as f64 / 1000.0;
        let x = if kc.kind() == Kind::SerThr {
            r + fav
        } else {
            r
        };
        round_half_even(x, opts.score_decimals)
    };
    (one(lo), one(lo + 1))
}

/// Cells whose exact dot is half-way at the third decimal.
#[derive(Default)]
struct TieStats {
    cells: usize,
    equal: usize,
}

/// End to end (windows to ranks), informational counts of equal cells by quantity.
#[derive(Default)]
struct EndToEnd(std::collections::BTreeMap<&'static str, (usize, usize)>);

impl EndToEnd {
    fn add(&mut self, quantity: &'static str, equal: bool) {
        let e = self.0.entry(quantity).or_default();
        e.0 += 1;
        e.1 += usize::from(equal);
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
    let stored = read_stored(&parity_dir);
    let opts = Options::default();
    assert!(opts.parity, "the gate runs in parity mode");
    assert_eq!(
        (opts.score_decimals, opts.percentile_decimals),
        (3, 2),
        "the batch route's defaults"
    );

    let mut findings: Vec<Finding> = Vec::new();
    let mut counts: HashMap<&'static str, usize> = HashMap::new();
    let mut by_design_odd_length = 0usize;
    let mut rejected_both = 0usize;
    // informational: ptmlink's score against the package's stored reference file, by family and priming
    let mut stored_cells: HashMap<String, (usize, usize, usize, usize)> = HashMap::new();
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

    // 2. Score each family's windows in one batch and compare every cell, stage by stage (see the module docs on
    //    why the score stage separates half-way cells).
    let t_score = Instant::now();
    let mut score_secs = 0.0;
    let mut tie = TieStats::default();
    let mut e2e = EndToEnd::default();
    for (kind_name, rows) in &ok_by_kind {
        let kc = cache.kind(kind_of(kind_name)).expect("kind in the cache");
        let encoded: Vec<Window> = rows.iter().map(|(_, e)| *e).collect();
        let t = Instant::now();
        let ours = compute(kc, &encoded, &opts);
        score_secs += t.elapsed().as_secs_f64();
        let n_k = kc.kinases().len();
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
            .or_default() = n_k;

        for (i, (w, enc)) in rows.iter().enumerate() {
            let refrows = reference
                .get(&w.id)
                .unwrap_or_else(|| panic!("no reference rows for {}", w.id));
            compared_windows += 1;
            let mut by_col: Vec<Option<&ScoreRow>> = vec![None; n_k];
            let mut matrix_set_ok = refrows.len() == n_k;
            for r in refrows {
                match col_of.get(&r.kinase.to_ascii_uppercase()) {
                    Some(&c) if by_col[c].is_none() => by_col[c] = Some(r),
                    _ => matrix_set_ok = false,
                }
            }
            if !matrix_set_ok {
                *counts.entry("matrix_set").or_default() += 1;
                findings.push(Finding {
                    quantity: "matrix_set",
                    window_id: w.id.clone(),
                    window: w.window.clone(),
                    kinase: String::new(),
                    ours: format!("{n_k} matrices"),
                    theirs: format!("{} rows", refrows.len()),
                });
                continue;
            }
            let s_row = ours.scores.row(i).unwrap();
            let p_row = ours.pct.row(i).unwrap();
            let units = exact_dot_units(kc, enc);
            if let Some(st) = stored.as_ref().and_then(|m| m.get(&w.id)) {
                let e = stored_cells
                    .entry(format!(
                        "{kind_name}, priming {}",
                        if w.pp { "on" } else { "off" }
                    ))
                    .or_default();
                for (k, &v) in st {
                    if let Some(&c) = col_of.get(k) {
                        e.0 += 1;
                        let same = ours.scores.row(i).unwrap()[c] == v;
                        e.1 += usize::from(same);
                        if !same {
                            e.2 += 1;
                            e.3 += usize::from(units[c].rem_euclid(10) == 5);
                        }
                    }
                }
            }

            // The package's own scores and percentiles of this window, in matrix order, to feed the later stages.
            let theirs_s: Vec<f64> = by_col.iter().map(|r| r.unwrap().score).collect();
            let theirs_p: Vec<f64> = by_col.iter().map(|r| r.unwrap().percentile).collect();
            let ts = ScoreMatrix::new(n_k, theirs_s).unwrap();
            let tp = ScoreMatrix::new(n_k, theirs_p).unwrap();
            // the canonical ranks are those of the package's call over the canonical kinases (its own scores)
            let canon_of = |f: &dyn Fn(&ScoreRow) -> Option<f64>| -> Vec<f64> {
                ours.canon_cols
                    .iter()
                    .map(|&c| by_col[c].and_then(f).unwrap_or(f64::NAN))
                    .collect()
            };
            let tsc =
                ScoreMatrix::new(ours.canon_cols.len(), canon_of(&|r| r.score_canon)).unwrap();
            let tpc =
                ScoreMatrix::new(ours.canon_cols.len(), canon_of(&|r| r.percentile_canon)).unwrap();
            let rpa = rank_percentile(&tp);
            let rsa = rank_score(&ts);
            let rpc = rank_percentile(&tpc);
            let rsc = rank_score(&tsc);
            let (rpa, rsa, rpc, rsc) = (
                rpa.row(0).unwrap(),
                rsa.row(0).unwrap(),
                rpc.row(0).unwrap(),
                rsc.row(0).unwrap(),
            );
            let o_rpa = ours.rank_pct_all.row(i).unwrap();
            let o_rsa = ours.rank_score_all.row(i).unwrap();
            let o_rpc = ours.rank_pct_canon.row(i).unwrap();
            let o_rsc = ours.rank_score_canon.row(i).unwrap();

            for (c, r) in by_col.iter().enumerate() {
                let r = r.unwrap();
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
                // Stage 1, the score. A cell whose exact decimal dot is not half-way at the third decimal is
                // rounded the same way by every summation order: it must be equal. A half-way cell is rounded by
                // the package according to floating-point noise of its BLAS (module docs): the package's value
                // must be one of the two neighbours, and so must ours; the rate of equality is reported.
                let is_tie = units[c].rem_euclid(10) == 5;
                if !is_tie {
                    check(
                        "score",
                        format!("{:?}", s_row[c]),
                        format!("{:?}", r.score),
                        s_row[c] == r.score,
                    );
                    check(
                        "percentile_end_to_end_determinate_cell",
                        format!("{:?}", p_row[c]),
                        format!("{:?}", r.percentile),
                        p_row[c] == r.percentile,
                    );
                } else {
                    let cands = tie_candidates(kc, enc, c, units[c], &opts);
                    tie.cells += 1;
                    tie.equal += usize::from(s_row[c] == r.score);
                    check(
                        "score_half_way_cell_theirs_not_a_neighbour",
                        format!("{cands:?}"),
                        format!("{:?}", r.score),
                        r.score == cands.0 || r.score == cands.1,
                    );
                    check(
                        "score_half_way_cell_ours_not_a_neighbour",
                        format!("{cands:?}"),
                        format!("{:?}", s_row[c]),
                        s_row[c] == cands.0 || s_row[c] == cands.1,
                    );
                }
                // Stage 2, the percentile of the package's own score: a function, so exact for every cell.
                let want_p = percentile_of(kc.reference(c).expect("reference"), r.score, &opts);
                check(
                    "percentile_of_the_packages_score",
                    format!("{want_p:?}"),
                    format!("{:?}", r.percentile),
                    want_p == Some(r.percentile),
                );
                if let (Some(sc), Some(pc)) = (r.score_canon, r.percentile_canon) {
                    let want = percentile_of(kc.reference(c).expect("reference"), sc, &opts);
                    check(
                        "percentile_of_the_packages_canonical_call_score",
                        format!("{want:?}"),
                        format!("{pc:?}"),
                        want == Some(pc),
                    );
                }
                // Stage 3, the ranks of the package's own scores and percentiles: exact for every cell.
                check(
                    "rank_percentile_all_of_the_packages_percentiles",
                    rpa[c].to_string(),
                    r.rank_percentile_all.to_string(),
                    rpa[c] == r.rank_percentile_all,
                );
                check(
                    "rank_score_all_of_the_packages_scores",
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
                        "rank_percentile_of_the_packages_percentiles",
                        rpc[p].to_string(),
                        format!("{:?}", r.rank_percentile),
                        Some(rpc[p]) == r.rank_percentile,
                    );
                    check(
                        "rank_score_of_the_packages_scores",
                        rsc[p].to_string(),
                        format!("{:?}", r.rank_score),
                        Some(rsc[p]) == r.rank_score,
                    );
                    e2e.add("rank_percentile", Some(o_rpc[p]) == r.rank_percentile);
                    e2e.add("rank_score", Some(o_rsc[p]) == r.rank_score);
                }
                e2e.add("score", s_row[c] == r.score);
                e2e.add("percentile", p_row[c] == r.percentile);
                e2e.add("rank_percentile_all", o_rpa[c] == r.rank_percentile_all);
                e2e.add("rank_score_all", o_rsa[c] == r.rank_score_all);
            }
        }
    }
    let _ = t_score;
    let mismatches: usize = counts.values().sum();

    let mut summary = format!(
        "PARITY RESULT: windows={} compared_windows={} dropped_by_package_and_rejected_by_ptmlink={} \
         odd_length_rejected_by_design={} matrices(ser_thr={}, tyrosine={}) comparisons={} mismatches={} cache_seconds={:.2} \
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
        // the first 20 overall, then up to 5 more of every quantity not yet shown, so no quantity is hidden
        let mut shown = 0usize;
        let mut per_q: HashMap<&str, usize> = HashMap::new();
        for f in &findings {
            let n = per_q.entry(f.quantity).or_default();
            if shown < 20 || *n < 5 {
                summary.push_str(&format!(
                    "  {}\t{}\t{}\t{}\t{}\t{}\n",
                    f.quantity, f.window_id, f.window, f.kinase, f.ours, f.theirs
                ));
                shown += 1;
            }
            *n += 1;
        }
    }
    println!("{summary}");
    // Informational, never asserted: the half-way cells, the end-to-end agreement, and the package's stored file.
    println!(
        "HALF-WAY CELLS (exact dot is half-way at the 3rd decimal; the package's value depends on its BLAS noise): \
         cells={} ptmlink_equal_to_package={} ({:.2} %), of {} score cells ({:.2} %)",
        tie.cells,
        tie.equal,
        100.0 * tie.equal as f64 / tie.cells.max(1) as f64,
        e2e.0.get("score").map_or(0, |v| v.0),
        100.0 * tie.cells as f64 / e2e.0.get("score").map_or(1, |v| v.0).max(1) as f64,
    );
    for (q, &(n, eq)) in &e2e.0 {
        println!(
            "END TO END (informational, not asserted) {q}: cells={n} equal={eq} ({:.4} %)",
            100.0 * eq as f64 / n.max(1) as f64
        );
    }
    if stored.is_some() {
        let mut keys: Vec<_> = stored_cells.iter().collect();
        keys.sort();
        let (mut n, mut eq, mut df, mut dft) = (0usize, 0usize, 0usize, 0usize);
        for &(key, &(cells, equal, differing, differing_tie)) in &keys {
            println!(
                "STORED REFERENCE AGREEMENT (informational, not asserted) {key}: cells={cells} equal={equal} ({:.2} %) \
                 differing={differing} of which half-way cells={differing_tie}",
                100.0 * equal as f64 / cells.max(1) as f64
            );
            n += cells;
            eq += equal;
            df += differing;
            dft += differing_tie;
        }
        println!(
            "STORED REFERENCE AGREEMENT (informational, not asserted) total: cells={n} equal={eq} ({:.2} %) \
             differing={df} of which half-way cells={dft}",
            100.0 * eq as f64 / n.max(1) as f64
        );
    } else {
        println!("STORED REFERENCE AGREEMENT: stored.tsv not found, nothing printed");
    }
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

/// ptmlink's direct computation for the windows `ids` (unprimed, accepted by ptmlink), as rows in the shape of the
/// package's reference, keyed by window id.
fn direct_reference(
    cache: &Cache,
    windows: &[WindowRow],
    ids: &[String],
) -> HashMap<String, Vec<ScoreRow>> {
    let opts = Options::default();
    let by_id: HashMap<&str, &WindowRow> = windows.iter().map(|w| (w.id.as_str(), w)).collect();
    let mut groups: HashMap<&'static str, Vec<(&str, Window)>> = HashMap::new();
    for id in ids {
        let w = by_id[id.as_str()];
        let enc = encode_with(&w.window, EncodeOptions::default()).unwrap();
        let name = match Acceptor::of(&enc).kind() {
            Kind::SerThr => "ser_thr",
            Kind::Tyrosine => "tyrosine",
        };
        groups.entry(name).or_default().push((id.as_str(), enc));
    }
    let mut out: HashMap<String, Vec<ScoreRow>> = HashMap::new();
    for (name, rows) in groups {
        let kc = cache.kind(kind_of(name)).unwrap();
        let encoded: Vec<Window> = rows.iter().map(|(_, e)| *e).collect();
        let ours = compute(kc, &encoded, &opts);
        let canon_pos: HashMap<usize, usize> = ours
            .canon_cols
            .iter()
            .enumerate()
            .map(|(p, &c)| (c, p))
            .collect();
        for (i, (id, _)) in rows.iter().enumerate() {
            let mut v = Vec::new();
            for (c, k) in kc.kinases().iter().enumerate() {
                let p = canon_pos.get(&c);
                v.push(ScoreRow {
                    kinase: k.matrix_name.clone(),
                    canonical: p.is_some(),
                    score: ours.scores.row(i).unwrap()[c],
                    percentile: ours.pct.row(i).unwrap()[c],
                    rank_percentile: p.map(|&p| ours.rank_pct_canon.row(i).unwrap()[p]),
                    rank_score: p.map(|&p| ours.rank_score_canon.row(i).unwrap()[p]),
                    rank_percentile_all: ours.rank_pct_all.row(i).unwrap()[c],
                    rank_score_all: ours.rank_score_all.row(i).unwrap()[c],
                    score_canon: None,
                    percentile_canon: None,
                });
            }
            out.insert((*id).to_string(), v);
        }
    }
    out
}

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
    // The reference of this test is ptmlink's own direct computation (`compute`, the functions the first test holds
    // to the package), not the package's values: at half-way cells the package's scores depend on the BLAS noise of
    // its call (module docs), so no window equals the package end to end, and this test checks the plumbing only
    // (family grouping, kinase indexing, canonical subset, selection, chunking).
    let reference = direct_reference(&cache, &windows, &ids);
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
