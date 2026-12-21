//! Speed of scoring (criterion). `cargo bench --bench score`.
//!
//! The library is INVENTED and has the size of the real one: 311 Ser/Thr matrices (9 positions x 23 residues) and
//! 93 Tyr matrices (10 positions x 23 residues), built in memory by `Cache::invented_for_benches` from a seeded
//! generator; no Kinase Library value is involved. Reference scores: 20,000 per kinase (the real library has more,
//! so the percentile lookup here is a little shallower, see `benchmarks/reports/SPEED.md`). Windows are seeded
//! random 15-mers over the 20 amino acids and `_`, centre S, T or Y (about two thirds Ser/Thr, one third Tyr).
//! Wall time depends on the core count (rayon over sites); `RAYON_NUM_THREADS` sets it.
//!
//! Groups: `links_all` (the whole pipeline, every link kept, streamed into a counting sink so 10^6 sites do not
//! fill memory), `links_top5` (`links::score` with `top_k = 5`) and `gather_sum` (the scorer alone,
//! `score::score_windows` on the Ser/Thr family). Throughput is reported in sites per second.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use ptmlink::data::Kind;
use ptmlink::data::cache::Cache;
use ptmlink::links::{ScoreControl, score, score_stream};
use ptmlink::score::{Options, score_windows};
use ptmlink::sites::{Shape, SiteRecord, SiteReport, SiteStatus, SiteTable};
use ptmlink::window::{Window, encode};
use std::convert::Infallible;
use std::hint::black_box;
use std::time::Duration;

const SIZES: [usize; 3] = [10_000, 100_000, 1_000_000];
const N_REF: usize = 20_000;

fn windows(n: usize, seed: u64) -> Vec<String> {
    let alpha: Vec<char> = "ACDEFGHIKLMNPQRSTVWY_".chars().collect();
    let mut x = seed | 1;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    (0..n)
        .map(|_| {
            let mut w: Vec<char> = (0..15)
                .map(|_| alpha[(next() % alpha.len() as u64) as usize])
                .collect();
            w[7] = ['S', 'T', 'Y'][(next() % 3) as usize];
            w.into_iter().collect()
        })
        .collect()
}

fn table(windows: &[String]) -> SiteTable {
    let records: Vec<SiteRecord> = windows
        .iter()
        .enumerate()
        .map(|(i, w)| SiteRecord {
            input_row: i + 1,
            site_id: None,
            uniprot: None,
            residue: None,
            position: None,
            ptm: None,
            window: Some(w.clone()),
            status: SiteStatus::Used,
        })
        .collect();
    SiteTable {
        report: SiteReport {
            input_rows: records.len(),
            used: records.len(),
            unused: Vec::new(),
            shape: Shape::Window,
            ptm_assumed: false,
        },
        records,
        source_sha256: String::new(),
    }
}

fn bench(c: &mut Criterion) {
    let cache = Cache::invented_for_benches(311, 93, N_REF, 1);
    let all = windows(*SIZES.last().unwrap(), 7);

    let mut g = c.benchmark_group("links_all");
    g.sample_size(10).measurement_time(Duration::from_secs(10));
    for n in SIZES {
        let sites = table(&all[..n]);
        g.throughput(Throughput::Elements(n as u64));
        g.bench_with_input(BenchmarkId::from_parameter(n), &sites, |b, sites| {
            b.iter(|| {
                let mut kept = 0u64;
                let stats = score_stream(
                    &cache,
                    sites,
                    &Options::default(),
                    &ScoreControl::default(),
                    |ch| -> Result<(), Infallible> {
                        kept += ch.len() as u64;
                        Ok(())
                    },
                )
                .unwrap();
                assert_eq!(kept, stats.links_kept);
                black_box(kept)
            })
        });
    }
    g.finish();

    let mut g = c.benchmark_group("links_top5");
    g.sample_size(10).measurement_time(Duration::from_secs(10));
    let mut top5 = Options::default();
    top5.top_k = Some(5);
    for n in SIZES {
        let sites = table(&all[..n]);
        g.throughput(Throughput::Elements(n as u64));
        g.bench_with_input(BenchmarkId::from_parameter(n), &sites, |b, sites| {
            b.iter(|| {
                let (links, stats) = score(&cache, sites, &top5, &ScoreControl::default()).unwrap();
                black_box((links.len(), stats.links_kept))
            })
        });
    }
    g.finish();

    let mut g = c.benchmark_group("gather_sum");
    g.sample_size(10).measurement_time(Duration::from_secs(10));
    let kc = cache.kind(Kind::SerThr).unwrap();
    let encoded: Vec<Window> = all
        .iter()
        .filter(|w| !w.ends_with('x') && w.as_bytes()[7] != b'Y')
        .map(|w| encode(w).unwrap())
        .collect();
    for n in SIZES {
        let n = n.min(encoded.len());
        let ws = &encoded[..n];
        g.throughput(Throughput::Elements(n as u64));
        g.bench_with_input(BenchmarkId::from_parameter(n), ws, |b, ws| {
            b.iter(|| {
                black_box(
                    score_windows(kc, ws, &Options::default())
                        .unwrap()
                        .n_sites(),
                )
            })
        });
    }
    g.finish();
}

criterion_group!(benches, bench);
criterion_main!(benches);
