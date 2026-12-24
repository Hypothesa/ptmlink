//! # ptmlink-bench
//!
//! The v0.2 benchmark harness of ptmlink (spec 5.4 and 5.5; task 10.1). It is development material: not published, not
//! packaged with `ptmlink`, never part of the wheels.
//!
//! * [`table`]: the rows (one per link of the used sites) from a links bundle and the curated pairs.
//! * [`context`]: the random-walk context of the rows for a restart probability and a STRING threshold.
//! * [`arms`]: arms A1 to A5 and the selection of their settings **inside each outer fold, on the training groups
//!   only**.
//! * [`pynetworkin`]: arm A6, a strict reader for pynetworkin's own output.
//! * [`bootstrap`]: a group bootstrap of pooled held-out metrics (kinases or substrate proteins are the unit).
//! * [`eval`]: AUPRC, AUROC, precision at k per site, coverage, per-family metrics, fold-wise summaries.
//! * [`run`]: one run and the `results.json` document (aggregates only).
//! * [`results`]: the aggregates-only check and the Markdown report generated from the document.
//! * [`invented`]: seeded INVENTED data for the tests (a planted signal, and noise).
//! * [`cli`]: the command line.
//!
//! The harness does not decide anything for the owner (which curated resources go into a published calibration, whether
//! pynetworkin can be archived): it measures, and says what it did not run.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod arms;
pub mod bootstrap;
pub mod cli;
pub mod context;
pub mod eval;
pub mod invented;
pub mod pynetworkin;
pub mod results;
pub mod run;
pub mod table;
