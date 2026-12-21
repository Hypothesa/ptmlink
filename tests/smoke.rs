//! Smoke test: the crate builds and reports its own version.

#[test]
fn version_matches_manifest() {
    assert_eq!(ptmlink::VERSION, env!("CARGO_PKG_VERSION"));
}
