# Speed and memory of the command line on real data

Measured 2026-12-24 on commit `93f923d` (ptmlink 0.2.1; `src/` is unchanged by the commits of this branch), release build
(`cargo build --release --features cli --bin ptmlink`). Answers issue #16: `ptmlink score`, `ptmlink context` and
`ptmlink calibrate` run from the command line on the real inputs of the v0.2 benchmark. **Times and memory only.** The
settings below are the benchmark's candidate defaults, used to have a realistic workload: these timings are not a model
choice and no probability from these runs is reported here. Aggregates only; no Kinase Library value is in this file.

## Machine

| | |
|---|---|
| CPU | 2 x AMD EPYC 7451 (24 cores per socket, 2 threads per core), 96 hardware threads, 8 NUMA nodes, 128 MiB L3 in total |
| Memory | 503 GiB |
| OS | Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic (x86_64) |
| Rust | rustc 1.100.1 (20ddd0171 2026-11-25), `--release` |
| Threads | "default" = one per core as the tool's `--threads` documents = 96 here; 1 and 48 are `--threads 1` and `--threads 48` |
| Other load | nothing else of this project ran during these measurements (they were run one after the other, before the follow-up harness runs); the machine is shared and was not isolated. One measurement of each, no repeats. |

**This is not the machine of the 2026-12-22 benchmark** (2 x Intel Xeon E5-2687W v4, 48 threads, 251 GiB). The `ptmlink
score` figure of that report (8.3 s, 0.86 GB) and the one here (11.4 s, 0.84 GB at the default thread count) are on different CPUs and are not
comparable as a speed-up or a regression.

How the numbers were taken: `/usr/bin/time -v` is not installed on this machine, so a 12-line Python wrapper
(`os.wait4`, reading the child's `rusage`: user and system CPU seconds and `ru_maxrss`, the same kernel counters GNU
time prints) timed each command; wall time is the wrapper's own clock around the child. Max RSS is in MiB (KiB / 1024).

## Inputs

All rebuilt on 2026-12-24 from the live sources by `benchmarks/prep` (`fetch_inputs.py`, `make_pairs.py`) and by ptmweave's
own CLI (ptmweave 0.3.1, commit `89064d3`; the 2026-12-22 benchmark used ptmweave 0.2.1). Nothing is stored in git.

| input | size |
|---|---|
| sites (`ptmlink score --sites`) | 11,414 sites of 3,386 proteins (every site with a curated pair in any label set) |
| UniProt reviewed human FASTA | 20,429 proteins, 13,670,961 bytes |
| links bundle (`ptmlink score` output) | 3,131,519 links (one per site and matrix), 40 MB on disk; with context 61 to 83 MB |
| OmniPath network (ptmweave `build`, whole `protein-protein` layer) | 20,429 nodes, 55,436 edge rows (48,754 undirected edges after merging), 12,560 nodes without an edge |
| STRING v12.0 human links (gz) | 13,715,404 link rows, 83,164,437 bytes; at threshold 900: 12,105 nodes, 96,935 edges |
| STRING aliases (gz) | 3,889,207 alias rows, 19,777,800 bytes |
| curated pairs for `calibrate` | SIGNOR: 7,561 pairs, 6,465 used as positives (4,293 sites, 389 kinases, 1,647 proteins; 1,178,547 rows); 1,096 pairs have a kinase with no matrix |

## Commands

`$S` is the scratch folder; `$CTX` is `--string-links 9606.protein.links.v12.0.txt.gz --string-aliases
9606.protein.aliases.v12.0.txt.gz --string-threshold 900 --string-known entities.csv --omnipath omnipath_net
--rwr-restart 0.1 --rwr-tol 1e-9 --rwr-max-iter 1000` (STRING 900 and r = 0.1 are the candidate defaults of the arm that
helped; `entities.csv` is the one-column `uniprot` list of the reviewed proteome).

```
ptmlink score    --sites sites_union.csv --sequences human_reviewed.fasta --out links --progress none [--threads N]
ptmlink context  --links links --out links-ctx $CTX --progress none [--threads N]
# calibrate, workload 1: both networks, no mask (the context columns are read from links-ctx; no network is read)
ptmlink calibrate --links links-ctx --curated pairs_signor.csv --out cal --lambda-min 0.001 --lambda-max 1000 --lambda-n 7 --percentile-clip 0.001 --progress none
# calibrate, workload 2: STRING only, --mask-curated all (the walk and masking are recomputed), r = 0.3, no isotonic step
ptmlink context  --links links --out links-str03 --string-links ... --string-aliases ... --string-threshold 900 --string-known entities.csv --rwr-restart 0.3 --rwr-tol 1e-9 --rwr-max-iter 1000
ptmlink calibrate --links links-str03 --curated pairs_signor.csv --out cal --string-links ... --string-aliases ... --string-threshold 900 --string-known entities.csv --rwr-restart 0.3 --rwr-tol 1e-9 --rwr-max-iter 1000 --mask-curated all --isotonic off --lambda-min 0.001 --lambda-max 1000 --lambda-n 7 --percentile-clip 0.001 --progress none [--threads N]
```

Workload 2 is the fit of the candidate published calibration (owner settings of 2026-12-24); its output is not in git.

## Results

| command | threads | wall | user CPU | system CPU | max RSS |
|---|---:|---:|---:|---:|---:|
| `score`, 11,414 sites, all kinases | default (96) | 11.4 s | 16.9 s | 5.0 s | 818 MiB |
| `score` | 48 | 7.7 s | 11.3 s | 21.2 s | 838 MiB |
| `score` | 1 | 11.4 s | 9.2 s | 2.2 s | 810 MiB |
| `context`, both networks, 3.13 M links | default (96) | 22.7 s | 61.4 s | 0.8 s | 132 MiB |
| `context` | 48 | 23.3 s | 55.8 s | 0.7 s | 124 MiB |
| `context` | 1 | 48.4 s | 47.9 s | 0.5 s | 132 MiB |
| `context`, STRING only, r = 0.3 | default (96) | 19.5 s | 25.1 s | 0.5 s | 72 MiB |
| `calibrate`, workload 1 (both networks, no mask) | default (96) | 286 s (4 min 46 s) | 1,325 s | 46 s | 3.62 GiB |
| `calibrate`, workload 2 (STRING, mask `all`) | default (96) | 83.5 s | 349 s | 14.3 s | 2.69 GiB |
| `calibrate`, workload 2 | 48 | 83.1 s | 346 s | 13.1 s | 2.80 GiB |
| `calibrate`, workload 2 | 1 | 340 s (5 min 40 s) | 334 s | 5.1 s | 620 MiB |

What the numbers say:

- **`ptmlink calibrate` on the real SIGNOR labels (1.18 million rows) took 1.4 to 4.8 minutes at the default thread count and
  peaked at 2.7 to 3.6 GiB.** That is a quarter to a third of the memory of the benchmark harness on the same rows (10.4 GB,
  report of 2026-12-22), which evaluates every candidate configuration of the grids for four arms; `calibrate` takes the context as it
  comes from the bundle (or from the one walk it is told to run) and fits the two outer splits.
- **Threads help `calibrate` up to a point, and cost memory.** One thread took 340 s and 620 MiB; 48 and 96 threads took about
  83 s and 2.7 to 2.8 GiB: 4.1 times faster for 4.5 times the memory. 96 threads were not faster than 48 (83.5 s and 83.1 s;
  one run each, so a difference of a few percent is not resolved).
- **`context` is dominated by reading STRING** (13.7 million link rows from a gzip file, one thread) and by the walks; 48
  or 96 threads gave 2.1 times, not more. Its memory is small (130 MiB).
- **`score` is I/O and conversion bound at this size.** One thread was as fast in wall time as 96, and 96 threads spent
  more CPU time (user and system) than one. The 48-thread run spent 21 s of system CPU, which this report does not
  explain (it may be the thread pool or page faults on a many-NUMA-node machine; not investigated).
- The "default" `score` row was the first `score` run after `ptmlink fetch kinase-library` into a new cache folder; it
  may include the one-time conversion of the library into the compact cache, which was not separated from the scoring.
  The 48- and 1-thread rows ran with the cache warm.
- These workloads are links bundles with **all** 311 + 78 kinases per site (no `--top-k`, no `--min-percentile`), the
  setting `calibrate` needs; a bundle made with a limit is refused by `calibrate` without `--allow-truncated`.

## Caveats

- One machine (AMD EPYC, 8 NUMA nodes), one run of each figure, no isolation, no repeats: the third digit is noise.
- The network files were read from a local disk with a warm page cache after the first read of each.
- Windows, macOS, the Python route (`ptmlink.score`, `ptmlink.context`) and larger inputs than 11,414 sites were not
  measured. A site table of 10^6 sites, with all kinases, would hold about 3.4 x 10^8 links (36 bytes each in memory), which
  this report does not claim to handle.
- `calibrate` workload 1 reads precomputed context from the bundle; it measures the fit, not the walks. Workload 2 measures
  both (the walk, the masked network and the fit).
