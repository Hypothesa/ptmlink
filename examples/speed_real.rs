//! Timing of the real Kinase Library path, for `benchmarks/reports/SPEED.md`. Prints timings only; no value of the
//! library is printed, written or stored.
//!
//! `cargo run --release --example speed_real -- <databases dir> <windows.tsv> [sites]`
//!
//! `<databases dir>` is `kinase_library/databases` of an installed `kinase-library`; `windows.tsv` is the window
//! list of the parity reference (`tools/parity/`), of which the rows with `status = ok` and `pp = 0` are used,
//! repeated up to `sites` (default 100000). Reports cold cache build, warm load (both through
//! `data::cache::load_or_build`, which reads the sources) and sites/s of `links::score` (top_k 5) and of the
//! streamed run with every link kept.

use ptmlink::data::KinaseLibrary;
use ptmlink::data::cache::load_or_build;
use ptmlink::links::{ScoreControl, score, score_stream};
use ptmlink::score::Options;
use ptmlink::sites::{Shape, SiteRecord, SiteReport, SiteStatus, SiteTable};
use std::convert::Infallible;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 3 {
        eprintln!("usage: speed_real <databases dir> <windows.tsv> [sites]");
        std::process::exit(2);
    }
    let n: usize = a.get(3).map_or(100_000, |s| s.parse().expect("sites"));
    let windows: Vec<String> = std::fs::read_to_string(&a[2])
        .expect("windows.tsv")
        .lines()
        .skip(1)
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f.len() >= 7 && f[3] == "0" && f[5] == "ok").then(|| f[2].to_string())
        })
        .collect();
    let records: Vec<SiteRecord> = (0..n)
        .map(|i| SiteRecord {
            input_row: i + 1,
            site_id: None,
            uniprot: None,
            residue: None,
            position: None,
            ptm: None,
            window: Some(windows[i % windows.len()].clone()),
            status: SiteStatus::Used,
        })
        .collect();
    let sites = SiteTable {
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
    let dir = std::env::temp_dir().join(format!("ptmlink-speed-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let lib = KinaseLibrary::open(&a[1]).expect("open library");
    let t = Instant::now();
    let (_c, o1) = load_or_build(&lib, &dir).expect("cold build");
    println!("cold build: {:.2} s ({o1:?})", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let (cache, o2) = load_or_build(&lib, &dir).expect("warm load");
    println!("warm load: {:.2} s ({o2:?})", t.elapsed().as_secs_f64());
    println!(
        "distinct windows {}, sites {n}, threads {}",
        windows.len(),
        rayon::current_num_threads()
    );
    for round in 0..3 {
        let mut top5 = Options::default();
        top5.top_k = Some(5);
        let t = Instant::now();
        let (links, st) = score(&cache, &sites, &top5, &ScoreControl::default()).unwrap();
        let s = t.elapsed().as_secs_f64();
        println!(
            "round {round} top_k=5: {s:.3} s, {:.0} sites/s ({} links)",
            n as f64 / s,
            links.len()
        );
        println!(
            "  stages (summed over chunks): encode {:.3} s, score {:.3} s, percentile+rank {:.3} s, select {:.3} s",
            st.t_encode.as_secs_f64(),
            st.t_score.as_secs_f64(),
            st.t_percentile_rank.as_secs_f64(),
            st.t_select.as_secs_f64()
        );
        let t = Instant::now();
        let mut kept = 0u64;
        score_stream(
            &cache,
            &sites,
            &Options::default(),
            &ScoreControl::default(),
            |c| -> Result<(), Infallible> {
                kept += c.len() as u64;
                Ok(())
            },
        )
        .unwrap();
        let s = t.elapsed().as_secs_f64();
        println!(
            "round {round} all links: {s:.3} s, {:.0} sites/s ({kept} links)",
            n as f64 / s
        );
    }
    std::fs::remove_dir_all(&dir).ok();
}
