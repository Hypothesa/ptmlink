//! Write a result bundle from the INVENTED fixtures (`tests/fixtures`), for tests of other tools (the schema test in
//! `tools/tests/test_bundle_schema.py`). No Kinase Library data is read.
//!
//! Usage: `cargo run --example write_fixture_bundle -- <output folder>`; the folder must be empty or missing.

use ptmlink::data::KinaseLibrary;
use ptmlink::data::cache::Cache;
use ptmlink::io::{BundleSpec, InputLicence, LibraryInfo, SequenceInfo, write_bundle};
use ptmlink::links::{ScoreControl, score};
use ptmlink::score::Options;
use ptmlink::seq::SequenceStore;
use ptmlink::sites::{self, SiteOptions};
use std::path::{Path, PathBuf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let out = PathBuf::from(
        std::env::args()
            .nth(1)
            .ok_or("usage: write_fixture_bundle <folder>")?,
    );
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let cache = Cache::compile(&KinaseLibrary::open(root.join("tests/fixtures/fake_kl"))?)?;
    let (store, report) =
        SequenceStore::read_fasta(&root.join("tests/fixtures/seq/invented.fasta"))?;
    let sites = sites::read(
        &root.join("tests/fixtures/sites/shape1.csv"),
        Some(&store),
        &SiteOptions::default(),
    )?;
    let options = Options::default();
    let (links, stats) = score(&cache, &sites, &options, &ScoreControl::default())?;
    let spec = BundleSpec {
        sites: &sites,
        sites_file: Some("tests/fixtures/sites/shape1.csv".into()),
        sequences: Some(SequenceInfo::from_read(
            "tests/fixtures/seq/invented.fasta",
            &store,
            &report,
        )),
        cache: &cache,
        library: LibraryInfo {
            source: Some("pypi-sdist".into()),
            version: Some("0.0.0-invented".into()),
            ..LibraryInfo::default()
        },
        options,
        input_licences: vec![InputLicence {
            name: "invented network".into(),
            licence: "CC BY 4.0".into(),
            note: None,
        }],
        csv: true,
        overwrite: false,
        created: ptmlink::io::utc_now(),
        deterministic: false,
    };
    let s = write_bundle(&out, spec, &links, &stats, &[("read".to_string(), 0.0)])?;
    println!(
        "{} links, {} edges, {} sites in {}",
        s.links,
        s.edges,
        s.sites,
        s.dir.display()
    );
    Ok(())
}
