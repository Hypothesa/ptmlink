# Curated-pair sources and their terms

**For the owner's open decision** (spec section 11: *which curated-pair resources go into the published calibration*).
**The benchmark harness does not decide this.** It measures. This file lists what can appear as a curated kinase-site
pair, what each resource's terms say as far as they could be read, and what could not be read. It is not legal advice.

Read on **2026-12-22** unless another date is given. "Verified" means: read on the resource's own page or licence text
on that date. "Per OmniPath" means: taken from OmniPath's own machine-readable resource table
(`https://omnipathdb.org/resources?format=json`, fetched 2026-12-22, 228 entries, server `omnipath-server 0.1.5` from
`https://omnipathdb.org/about`), not confirmed at the resource. "Not verified" means the page could not be read, or has
no licence text I could find. Nothing below is guessed: where I could not find it, it says so.

## Where a curated pair can come from

ptmweave marks an edge `evidence_class = curated` from two connectors only (read from `ptmweave/docs/sources/*.md` and
`src/ptmweave/connectors/*.py`, 2026-12-22):

| ptmweave source | edges | status in ptmweave | what makes an edge "curated" |
|---|---|---|---|
| OmniPath `enzsub` | `enzyme->site` | on, default | every OmniPath resource except `MIMP` and names ending `_MIMP` (predicted) and `PhosphoNetworks` (high-throughput); **this includes the text-mining resources**: ptmweave's rule is "every other resource: curated" |
| KiNet (Zenodo 10212986, 2023-11-28) | `enzyme->site` | opt-in, non-commercial | all rows, whatever their primary source |

Not curated pairs: Kinase Library (`predicted`), PTMcode 2 (PTM-PTM), dbPTM (sites, not pairs), ProteomicsDB
(expression), UniProt (mapping). `edge_type`, `sign` and `evidence_class` are columns of the ptmweave edges table: a
pairs file for `ptmlink calibrate` must be made from rows with `edge_type = enzyme->site`, `sign = +1` (a `-1` row is a
dephosphorylation, a phosphatase pair; OmniPath's human `enzsub` had 1,072 such rows of 41,506 on 2026-12-22) and
`evidence_class = curated`, and then reduced to the columns the strict reader accepts (`source_id, target_id,
evidence_class, source_db, reference`, optionally `licence`). `source_db` of an OmniPath edge is `omnipath`, **not** the
OmniPath resource. Since ptmweave 0.4.0 (2026-12-24) the per-resource names are in its opt-in `edge_resources.parquet`
(`ptmweave build --edge-resources`; one row per edge and resource), so the file must be made with it if the
per-resource choice below is to be applied (`docs/INTEGRATION.md`, P-curated-resources).

## OmniPath: the resources of the human enzyme-PTM table

Counts are rows of `https://omnipathdb.org/enzsub?organisms=9606&fields=sources,references,curation_effort` fetched
2026-12-22 (41,506 rows; 39,037 of them `phosphorylation`); a row lists all the resources that support it, so the counts
overlap. "Licence", "purpose" and "sharing" are **per OmniPath** unless the next column says verified.
`purpose` is OmniPath's word (`commercial`, `academic`, `non_profit`); `sharing` is `free`, `alike` (share-alike) or
`noderiv`.

| OmniPath resource | phospho rows | ptmweave class | licence (OmniPath) | purpose / sharing | checked at the resource | may a model derived from it be redistributed? (my reading) |
|---|---:|---|---|---|---|---|
| SIGNOR | 7,607 | curated | CC BY 4.0 | commercial / free | **verified**: `https://signor.uniroma2.it/about/` says "SIGNOR 4.0 is licensed under Creative Commons Attribution 4.0 International" | yes, with attribution; commercial use allowed |
| ProtMapper | 20,863 | curated | CC BY 4.0 | commercial / free | repository licence is BSD-2-Clause (`api.github.com/repos/indralab/protmapper/license`), but that is the code's licence; the licence of the compiled statements was **not verified** | yes per OmniPath; not verified at the source |
| Sparser_ProtMapper | 5,427 | curated | CC BY 4.0 | commercial / free | not verified (a text-mining reader's output) | yes per OmniPath; not verified |
| REACH_ProtMapper | 5,099 | curated | CC BY 4.0 | commercial / free | not verified (a text-mining reader's output) | yes per OmniPath; not verified |
| RLIMS-P_ProtMapper | 2,145 | curated | CC BY 4.0 | commercial / free | not verified (a text-mining reader's output) | yes per OmniPath; not verified |
| SIGNOR_ProtMapper | 7,280 | curated | CC BY 4.0 | commercial / free | not verified | yes per OmniPath; not verified |
| NCI-PID_ProtMapper | 1,671 | curated | BSD (3-clause) | commercial / alike | not verified | per OmniPath, share-alike; not verified |
| Reactome_ProtMapper | 989 | curated | CC0 1.0 | commercial / free | not verified (`reactome.org/license` needs JavaScript; its text could not be read) | yes per OmniPath; not verified |
| BEL-Large-Corpus_ProtMapper | 905 | curated | NAR Open Access | commercial / alike | not verified (no licence file found for the corpus) | per OmniPath, share-alike; not verified |
| dbPTM | 1,271 | curated | NAR Open Access | commercial / alike | **conflict**: ptmweave's own reading (2026-12-20, `docs/sources/dbptm.md`) is "no licence stated; free access for research", and its download page `biomics.lab.nycu.edu.tw/dbPTM/download.php` has no licence text I could find on 2026-12-22 | **not verified; the two readings disagree** |
| PhosphoSite (PhosphoSitePlus) | 12,889 | curated | CC BY-NC-SA 3.0 | academic / alike | not verified: `phosphosite.org` answers 403 to automated clients (Cloudflare); ptmweave's `kinet.md` also took the licence from OmniPath | non-commercial and share-alike: only under CC BY-NC-SA 3.0 terms, never commercially |
| PhosphoSite_ProtMapper | 9,206 | curated | CC BY-NC-SA 3.0 | academic / alike | not verified (as PhosphoSite) | as PhosphoSite |
| KEA | 10,999 | curated | "Unspecified NC-SA" | academic / alike | not verified: `https://maayanlab.cloud/kea3/` answers 200 but no licence text was found in it; OmniPath's own entry says "Unspecified" and has no URL | unclear; OmniPath calls it non-commercial share-alike |
| HPRD | 2,680 | curated | HPRD License | academic / free | not verified: `http://hprd.org/FAQ` and `https://www.hprd.org/` answer 503; ptmweave's `dbptm.md` quotes the HPRD portal "COMMERCIAL ENTITIES MAY NOT USE THIS SITE WITHOUT PRIOR LICENSING AUTHORIZATION" (read there 2026-12-20, not re-read) | treat as **no** (academic only) |
| phosphoELM | 1,788 | curated | ELM Software License Agreement | academic / free | **verified**: the agreement `http://elm.eu.org/media/Elm_academic_license.pdf` (read as text 2026-12-22) licenses public-funded academic institutions "for academic research projects" only, forbids to "redistribute, ... sublicense, or otherwise transfer rights to the Licensed Software" (which it defines to include "any data") and to "create any derivative works", and requires a commercial licence from EMBLEM otherwise | **no**, unless EMBLEM agrees; whether a fitted model is a derivative work is the owner's question |
| Li2012 | 322 | curated | CC BY-NC 3.0 | academic / free | not verified | non-commercial only (no share-alike) |
| PhosphoNetworks | 4,212 | **high-throughput** (not curated) | PhosphoNetworks License | non_profit / alike | **verified**: `https://phosphonetworks.org/about.html`: "The content in the database is free to academic and non-profit organizations. Users for commercial purpose please contact the authors before download the data sets." | non-commercial; and not a curated class in ptmweave anyway |
| MIMP, PhosphoSite_MIMP, HPRD_MIMP, phosphoELM_MIMP | 12,539 / 11,786 / 9,022 / 8,920 | **predicted** (not curated) | MIMP LGPLv3; the others carry the licence of the resource whose sites MIMP scored | | n/a | predictions, not labels: **not to be used** as curated pairs |
| DEPOD | (dephosphorylation only) | curated | CC BY-NC 4.0 | academic / free | not verified (`depod.bioss.uni-freiburg.de` did not answer) | phosphatase pairs (`sign -1`); not kinase pairs |

## KiNet (ptmweave, opt-in)

From ptmweave's `docs/sources/kinet.md` (read there 2026-12-20; the licence statements below that I re-read myself are
marked). Deposit: Zenodo record 10212986, CC BY 4.0 for the deposit; **a deposit's licence cannot lift the terms of what
it aggregates**. Rows by primary source (37,406 rows): EPSD 19,916, PhosphoSitePlus 13,135, iPTMNet 4,355.

| primary source | licence | checked | may a derived model be redistributed? (my reading) |
|---|---|---|---|
| PhosphoSitePlus | CC BY-NC-SA 3.0 (from OmniPath's record) | not verified (403) | non-commercial, share-alike 3.0 |
| iPTMNet | **CC BY-NC-SA 4.0** | **verified**: `https://research.bioinformatics.udel.edu/iptmnet/license`, 2026-12-22: "the iPTMnet database is protected under the CC BY-NC-SA 4.0 ... license" | non-commercial, share-alike **4.0**; see the incompatibility below |
| EPSD | none found | not verified: `https://epsd.biocuckoo.cn/` returned an empty body to my request on 2026-12-22; ptmweave read "All Rights Reserved" on 2026-12-20 | **no** (no licence): ptmweave leaves these rows out by default |

## What the choice changes (counts, 2026-12-22, human `phosphorylation` rows of `enzsub`)

The row counts are the pairs one would train on under each rule, before ptmlink's own mapping to the bundle's
kinases and sites. They are **aggregates only**, made from the table fetched on that date.

| rule | rows left |
|---|---:|
| any resource of the curated class (ptmweave's rule) | 31,707 |
| at least one resource whose OmniPath purpose is `commercial` (ptmweave's default `licence="commercial"`) | 21,951 |
| ... and that resource is not a ProtMapper-derived name (that is, SIGNOR, dbPTM and the other directly named resources) | 8,089 |
| SIGNOR alone | 7,607 |
| PhosphoSite family alone | 13,072 |

Reading the table: the commercial-purpose rule keeps 21,951 rows, but for 13,862 of them the only
commercial-purpose support is a ProtMapper-derived resource, that is, INDRA statements from text-mining readers (Sparser, REACH, RLIMS-P) and
pathway-database imports, whose own terms I could not verify. Whether such statements are "curated" is a question of
quality as well as of licence.

## Problems the owner should know before deciding

1. **Text mining is in the "curated" class.** ptmweave's rule puts the ProtMapper family, KEA and `dbPTM` in
   `curated`. A text-mined pair is a weaker label than a SIGNOR or PhosphoSitePlus one, and the benchmark's negatives
   are "not curated", so label quality enters every metric.
2. **Share-alike clash.** The Kinase Library is CC BY-NC-SA 3.0 (spec section 3). iPTMNet is CC BY-NC-SA **4.0**. A
   model that is an adaptation of both would have to be released under a licence that satisfies both share-alike clauses;
   CC does not list 3.0 as a compatible licence for adaptations of 4.0 material. Whether a set of fitted coefficients
   is an "adaptation" at all is a legal question this file cannot answer.
3. **Academic-only resources** (phosphoELM, HPRD, KEA as OmniPath records it, Li2012, PhosphoNetworks) have terms that
   either forbid redistribution of the data (verified for ELM) or restrict to academic use. The published calibration
   is non-commercial anyway (Kinase Library), so "non-commercial" alone is not what separates them: the question is
   "redistribution of derived work" and "sublicensing".
4. **Evidence of the network may repeat the labels.** The OmniPath network ptmlink reads is ptmweave's
   `protein-protein` edges, taken from OmniPath's `omnipath` dataset (`post_translational` interactions). That dataset
   draws on the same resources as `enzsub`, so a curated kinase-substrate pair is likely also a kinase-protein edge in the
   network. The benchmark does **not** remove a held-out pair's own edge from the network; the context arms may therefore
   look better than they would on unseen pairs. This is not measured; it is the main reason the report must say what the
   network was built from.
5. **Licence statements I could not read at the source:** PhosphoSitePlus (403), HPRD (503), DEPOD (no answer), EPSD (empty
   page), KEA (no licence text found), Reactome (JavaScript page), the text-mining readers and the BEL corpus (no licence
   page found), Li2012, NCI-PID. For these the only statement is OmniPath's.
6. **dbPTM**: OmniPath records "NAR Open Access / commercial / share-alike"; ptmweave's reading is "no licence stated".

## Questions for the owner

1. Which rule do you want for the published calibration: all curated-class resources, the `commercial`-purpose
   resources (ptmweave's default), only directly named resources (SIGNOR, dbPTM), or SIGNOR alone? The counts above are
   rows before mapping; the harness can report what each rule does to the benchmark once you choose (task 10.2).
2. Should text-mined, INDRA-derived pairs (the ProtMapper family, KEA) count as "curated" labels at all, or only be
   used as a sensitivity analysis?
3. Is OmniPath's own `license` field enough where the resource's page cannot be read (PhosphoSitePlus, HPRD, EPSD, KEA,
   Reactome, ...), or must each be confirmed with the resource (or its authors) before it is used?
4. Is a fitted logistic-regression model (coefficients only, no pairs) an adaptation of the resources it was trained
   on, for the purposes of their share-alike and no-derivatives terms? And is iPTMNet's CC BY-NC-SA 4.0 acceptable
   next to the Kinase Library's 3.0 in one release?
5. Do you accept excluding phosphoELM and HPRD (academic-only, no redistribution), EPSD (no licence) and every
   `sign = -1` phosphatase pair, as the default?
6. dbPTM: OmniPath's "NAR Open Access" or ptmweave's "no licence stated"?
7. Should the benchmark mask a held-out pair's own kinase-protein edge in the networks (a sensitivity run), given
   problem 4? It costs a graph rebuild per fold. *Status: both `ptmlink calibrate` and the harness now have an opt-in
   `--mask-curated held-out|all` (off by default, recorded in `calibration.json` and `results.json`), and the label
   leakage is documented (method, limitations, benchmarks). What stays open, and is yours to decide: whether the
   headline of the v0.2 benchmark is the unmasked run, `held-out` (evaluated pairs only), or `all` (training too), and
   whether the unmasked run is reported at all. Nothing is decided here.*
8. Should ptmweave write the OmniPath resource names into the pairs file (a `resources` or `source_db` per resource), so
   that the rule can be applied per resource? Today `source_db` is `omnipath` for all of them. This is a proposal for
   ptmweave, to go in `docs/INTEGRATION.md`; ptmlink does not change ptmweave.

## The owner's answers

The questions above are kept as they were asked. The owner's answers, with their dates:

| question | answer | date | where it is applied |
|---|---|---|---|
| 1. Which rule for the published calibration | Only directly named resources whose terms allow commercial use, verified at the source: **SIGNOR** today | 2026-12-22 | `docs/calibration-release.md` |
| 2. Text-mined and INDRA-derived pairs | Not labels of the published calibration; a sensitivity analysis only | 2026-12-22 | `BENCHMARK_v0.2.md` (sensitivity set) |
| 3. Is OmniPath's `license` field enough | **No.** A licence known only from OmniPath's field does not qualify a resource; it follows from the rule of question 1 (issue #8) | 2026-12-24 | `docs/calibration-release.md` |
| 4. Is a fitted model an adaptation; iPTMNet 4.0 next to the Kinase Library's 3.0 | The fitted coefficients are **treated as an adaptation** of the Kinase Library, so the calibration is released under CC BY-NC-SA 3.0 (spec section 5.4); iPTMNet (CC BY-NC-SA 4.0, non-commercial) does not meet the rule of question 1 and is **not used**, so the two share-alike licences never meet in one release (issue #9). Not legal advice | 2026-12-24 | `docs/calibration-release.md` |
| 5. Exclude phosphoELM, HPRD, EPSD and `sign = -1` pairs | Yes | 2026-12-22 | `benchmarks/prep/make_pairs.py`, `docs/calibration-release.md` |
| 6. dbPTM | **Left out:** no licence could be read at its source, so it does not meet the rule of question 1 whichever reading of OmniPath's field is right (issue #7). Reopen if the rule is widened | 2026-12-24 | `docs/calibration-release.md` |
| 7. Mask a held-out pair's own edges | Yes, in every reported run; the published fit uses `--mask-curated all` (issue #6) | 2026-12-22, 2026-12-24 | `BENCHMARK_v0.2.md`, `docs/calibration-release.md` |
| 8. Resource names in ptmweave's pairs | Answered by ptmweave 0.4.0 (its issue #16): an opt-in `edge_resources.parquet` beside the network names the resources of each edge; `source_db` stays `omnipath` and the format stays 1. ptmlink's proposal of a `resources` column with a format bump is superseded (issue #10) | 2026-12-24 | `docs/INTEGRATION.md` |
