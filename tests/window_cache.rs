//! The window encoding agrees with the cache's residue and position layout (invented fixture library).

use ptmlink::data::cache::Cache;
use ptmlink::data::{KinaseLibrary, Kind};
use ptmlink::window::{Acceptor, WINDOW_LEN, encode, residue_index, slot_of_position};
use std::path::Path;

#[test]
fn encoded_window_gathers_the_matrix_cells_of_the_residues_it_names() {
    let lib =
        KinaseLibrary::open(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/fake_kl"))
            .unwrap();
    let cache = Cache::compile(&lib).unwrap();
    // Invented windows, one per acceptor, with every residue column used somewhere.
    for (window, kind) in [
        ("ACDEFGHSIKLMNPQ", Kind::SerThr),
        ("RSTVWYAtACDEFGH", Kind::SerThr),
        ("_____AWYAVKQRST", Kind::Tyrosine),
    ] {
        let window = if kind == Kind::Tyrosine {
            format!("{}Y{}", &window[..7], &window[8..])
        } else {
            window.to_string()
        };
        let w = encode(&window).unwrap();
        assert_eq!(w.len(), WINDOW_LEN);
        assert_eq!(Acceptor::of(&w).kind(), kind);
        let kc = cache.kind(kind).unwrap();
        let mats = lib.read_matrices(kind).unwrap();
        for (pi, &p) in kc.positions().iter().enumerate() {
            let slot = slot_of_position(p).expect("matrix position inside the window");
            assert_ne!(slot, 7, "no matrix has a column for position 0");
            let ch = window.chars().nth(slot).unwrap();
            if ch == '_' {
                continue;
            }
            let idx = residue_index(ch).unwrap();
            assert_eq!(w[slot], idx);
            for (k, m) in mats.iter().enumerate() {
                assert_eq!(kc.row(pi, idx as usize).unwrap()[k], m.get(p, ch).unwrap());
            }
        }
    }
}
