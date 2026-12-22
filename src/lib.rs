//! # ptmlink
//!
//! Link each PTM site to the enzymes likely to modify it: Kinase Library motif scores, percentiles and ranks
//! from sequence, optionally with network context (OmniPath, STRING), an expression gate and a calibration you fit
//! yourself (v0.2). No fitted calibration ships with the crate.
//!
//! The design is in `docs/superpowers/specs/2026-12-21-ptmlink-design.md`. This crate bundles no Kinase Library data;
//! each user fetches it (CC BY-NC-SA 3.0).

#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod calibrate;
pub mod context;
pub mod data;
pub mod expression;
#[cfg(feature = "fetch")]
pub mod fetch;
pub mod ids;
#[cfg(feature = "parquet")]
pub mod io;
pub mod links;
pub mod percentile;
#[cfg(feature = "parquet")]
pub mod pipeline;
pub mod progress;
#[cfg(feature = "cli")]
pub mod render;
pub mod score;
pub mod seq;
pub mod sites;
pub mod window;

/// Version of this crate, from `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
