//! Compact cache tests on the invented fake library. Every number is an invented fixture value.

use ptmlink::data::cache::{
    Cache, CacheError, FORMAT_VERSION, Origin, cache_path, load_or_build, load_or_build_verified,
    load_or_build_with_progress, platform_cache_dir, resolve_cache_dir, source_sha256,
};
use ptmlink::data::{KinaseLibrary, Kind, RESIDUES};
use ptmlink::progress::{ProgressUpdate, Stage};
use std::path::{Path, PathBuf};

fn fake() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/fake_kl")
}

fn copy_fake() -> (tempfile::TempDir, PathBuf) {
    fn cp(from: &Path, to: &Path) {
        std::fs::create_dir_all(to).unwrap();
        for e in std::fs::read_dir(from).unwrap() {
            let e = e.unwrap();
            let t = to.join(e.file_name());
            if e.file_type().unwrap().is_dir() {
                cp(&e.path(), &t);
            } else {
                std::fs::copy(e.path(), t).unwrap();
            }
        }
    }
    let d = tempfile::tempdir().unwrap();
    let root = d.path().join("databases");
    cp(&fake(), &root);
    (d, root)
}

fn compiled() -> (KinaseLibrary, Cache) {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let c = Cache::compile(&lib).unwrap();
    (lib, c)
}

#[test]
fn matrix_matches_reader_in_internal_residue_order() {
    let (lib, c) = compiled();
    for kind in [Kind::SerThr, Kind::Tyrosine] {
        let kc = c.kind(kind).unwrap();
        let mats = lib.read_matrices(kind).unwrap();
        assert_eq!(kc.kinases().len(), mats.len());
        assert_eq!(kc.residues(), RESIDUES);
        for (k, m) in mats.iter().enumerate() {
            assert_eq!(kc.kinases()[k].matrix_name, m.name());
            for (pi, &p) in kc.positions().iter().enumerate() {
                for (ri, ch) in RESIDUES.chars().enumerate() {
                    let got = kc.row(pi, ri).unwrap()[k];
                    assert_eq!(got, m.get(p, ch).unwrap());
                }
            }
        }
    }
    assert!(c.kind(Kind::SerThr).unwrap().row(99, 0).is_none());
    assert!(c.kind(Kind::SerThr).unwrap().row(0, 23).is_none());
}

/// Review phase 1, I1: measured 2026-12-21, summing f32-rounded cells and adding log2(favorability) in f64
/// changes the 4-decimal result in about 1 of 7 000 real (site, kinase) pairs. The cache must therefore hold the
/// matrix cells at full f64 precision. 0.12345 and 0.00005 are invented values that f32 cannot hold exactly.
#[test]
fn matrix_cells_are_stored_as_exact_f64() {
    let (_g, root) = copy_fake();
    let f = root.join("matrices/ser_thr/log2/FAKA.tsv");
    let s = std::fs::read_to_string(&f).unwrap();
    let (head, rest) = s.split_once('\n').unwrap();
    let (first, tail) = rest.split_once('\n').unwrap();
    let mut cells: Vec<String> = first.split('\t').map(str::to_owned).collect();
    cells[1] = "0.12345".into();
    cells[2] = "0.00005".into();
    std::fs::write(&f, format!("{head}\n{}\n{tail}", cells.join("\t"))).unwrap();
    let lib = KinaseLibrary::open(&root).unwrap();
    let c = Cache::from_bytes(&Cache::compile(&lib).unwrap().to_bytes()).unwrap();
    let m = lib.read_matrix(Kind::SerThr, "FAKA").unwrap();
    let kc = c.kind(Kind::SerThr).unwrap();
    let p0 = kc.positions()[0];
    let hdr: Vec<&str> = head.split('\t').collect();
    for (col, want) in [(1, 0.12345f64), (2, 0.00005f64)] {
        let ch = hdr[col].chars().next().unwrap();
        let ri = RESIDUES.find(ch).unwrap();
        let k = kc
            .kinases()
            .iter()
            .position(|k| k.matrix_name == "FAKA")
            .unwrap();
        let got: f64 = kc.row(0, ri).unwrap()[k];
        assert_eq!(got, want, "residue {ch} at position {p0}");
        assert_eq!(got, m.get(p0, ch).unwrap());
        assert_ne!(
            want as f32 as f64, want,
            "the test value must not survive f32"
        );
    }
}

/// Review phase 1, I4: the kinome fields the spec still has open decisions on survive the cache, in memory and
/// through the file.
#[test]
fn kinome_fields_survive_the_cache() {
    let (lib, c) = compiled();
    let c = Cache::from_bytes(&c.to_bytes()).unwrap();
    let kinome = lib.read_kinome().unwrap();
    for kind in [Kind::SerThr, Kind::Tyrosine] {
        for m in c.kind(kind).unwrap().kinases() {
            let e = kinome
                .iter()
                .find(|e| e.matrix_name == m.matrix_name && e.kind == kind)
                .unwrap();
            assert_eq!(m.subtype, e.subtype);
            assert_eq!(m.kl_library, e.kl_library);
            assert_eq!(m.dual_specificity, e.dual_specificity);
            assert_eq!(m.display_name, e.display_name);
            assert_eq!(m.pdb_id, e.pdb_id);
            assert_eq!(m.uniprot_entry_name, e.uniprot_entry_name);
        }
    }
    let faka = &c.kind(Kind::SerThr).unwrap().kinases()[0];
    assert_eq!(faka.subtype, "STK");
    assert_eq!(faka.kl_library, "ser_thr");
    assert_eq!(faka.pdb_id.as_deref(), Some("9FA0"));
    assert_eq!(c.kind(Kind::SerThr).unwrap().kinases()[1].pdb_id, None);
}

#[cfg(feature = "parquet")]
#[test]
fn metadata_favorability_and_sorted_reference() {
    let (lib, c) = compiled();
    let st = c.kind(Kind::SerThr).unwrap();
    assert_eq!(st.kinases()[0].matrix_name, "FAKA");
    assert_eq!(st.kinases()[0].uniprot_id, "Q0FAK1");
    assert_eq!(st.kinases()[0].family, "FAKFAMS");
    let fav = lib.read_favorability().unwrap();
    assert_eq!(st.favorability().len(), st.kinases().len());
    assert_eq!(st.favorability()[0], (fav[0].s, fav[0].t));
    assert!(c.kind(Kind::Tyrosine).unwrap().favorability().is_empty());
    let refs = lib.read_reference_scores(Kind::SerThr, None).unwrap();
    assert_eq!(st.reference_len(), 400);
    for (k, m) in st.kinases().iter().enumerate() {
        let got = st.reference(k).unwrap();
        let mut want = refs.column(&m.matrix_name).unwrap().to_vec();
        want.sort_by(f64::total_cmp);
        assert_eq!(got, want.as_slice()); // exact f64, no rounding
    }
    assert!(st.reference(st.kinases().len()).is_none());
}

#[test]
fn bytes_round_trip_and_file_round_trip() {
    let (lib, c) = compiled();
    assert_eq!(Cache::from_bytes(&c.to_bytes()).unwrap(), c);
    let d = tempfile::tempdir().unwrap();
    let sha = source_sha256(&lib).unwrap();
    let p = cache_path(d.path(), &sha);
    c.save(&p).unwrap();
    assert_eq!(Cache::load(&p, &sha).unwrap(), c);
    assert_eq!(c.source_sha256(), &sha);
    // No temp file left behind.
    assert_eq!(std::fs::read_dir(d.path()).unwrap().count(), 1);
}

#[test]
fn cache_build_is_reported_once_and_a_warm_start_reports_nothing() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let seen = std::sync::Mutex::new(Vec::new());
    let cb = |u: &ProgressUpdate| seen.lock().unwrap().push((u.stage, u.done, u.total));
    let (_, o1) = load_or_build_with_progress(&lib, dir.path(), &cb).unwrap();
    assert!(matches!(o1, Origin::Rebuilt { reason: None }));
    assert_eq!(
        *seen.lock().unwrap(),
        vec![
            (Stage::BuildCache, 0, None),
            (Stage::BuildCache, 1, Some(1))
        ]
    );
    seen.lock().unwrap().clear();
    let (_, o2) = load_or_build_with_progress(&lib, dir.path(), &cb).unwrap();
    assert!(matches!(o2, Origin::Loaded));
    assert!(seen.lock().unwrap().is_empty());
}

#[test]
fn modified_source_changes_digest_and_rejects_old_cache() {
    let (_g, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let (c1, o1) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o1, Origin::Rebuilt { reason: None }));
    let old = *c1.source_sha256();
    let (_, o2) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o2, Origin::Loaded));

    let f = root.join("matrices/ser_thr/log2/FAKA.tsv");
    let s = std::fs::read_to_string(&f).unwrap();
    std::fs::write(&f, format!("{s}\n")).unwrap();
    let new = source_sha256(&lib).unwrap();
    assert_ne!(old, new);
    // The old file is not accepted for the new digest, even if put under its name.
    let old_path = cache_path(dir.path(), &old);
    assert!(matches!(
        Cache::load(&old_path, &new),
        Err(CacheError::SourceMismatch)
    ));
    let (c3, o3) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o3, Origin::Rebuilt { reason: None }));
    assert_eq!(c3.source_sha256(), &new);
}

#[test]
fn truncated_and_corrupt_files_are_errors_never_panics() {
    let (_, c) = compiled();
    let b = c.to_bytes();
    // Every prefix, sampled densely at the start and sparsely after.
    let cuts = (0..400)
        .chain((400..b.len()).step_by(997))
        .chain([b.len() - 1]);
    for n in cuts {
        assert!(Cache::from_bytes(&b[..n]).is_err(), "prefix {n} accepted");
    }
    // Flip one byte in the middle of the matrix: checksum catches it.
    let mut bad = b.clone();
    let mid = bad.len() / 2;
    bad[mid] ^= 0xff;
    assert!(matches!(Cache::from_bytes(&bad), Err(CacheError::Checksum)));
    // Wrong magic.
    let mut bad = b.clone();
    bad[0] = b'X';
    assert!(matches!(Cache::from_bytes(&bad), Err(CacheError::BadMagic)));
    assert!(matches!(Cache::from_bytes(b""), Err(CacheError::BadMagic)));
    // Size field claiming far more than the file holds, with a valid checksum.
    let mut huge = b.clone();
    let body = huge.len() - 4;
    // kind-0 header: magic 8, version 4, str(4+len), sha 32, count 1, tag 1, then n_pos...
    let vlen = u32::from_le_bytes(huge[12..16].try_into().unwrap()) as usize;
    let off = 16 + vlen + 32 + 1 + 1 + 8; // n_kin offset
    huge[off..off + 4].copy_from_slice(&u32::MAX.to_le_bytes());
    let sum = crc32fast::hash(&huge[..body]).to_le_bytes();
    huge[body..].copy_from_slice(&sum);
    assert!(matches!(
        Cache::from_bytes(&huge),
        Err(CacheError::Truncated)
    ));
}

#[test]
fn other_format_version_is_rejected_and_rebuilt() {
    let (_g, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let (c, _) = load_or_build(&lib, dir.path()).unwrap();
    let p = cache_path(dir.path(), c.source_sha256());
    let mut b = std::fs::read(&p).unwrap();
    b[8..12].copy_from_slice(&(FORMAT_VERSION + 1).to_le_bytes());
    assert!(matches!(
        Cache::from_bytes(&b),
        Err(CacheError::FormatVersion { found }) if found == FORMAT_VERSION + 1
    ));
    std::fs::write(&p, &b).unwrap();
    let (c2, o) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(
        o,
        Origin::Rebuilt {
            reason: Some(CacheError::FormatVersion { .. })
        }
    ));
    assert_eq!(c2, c);
    // And the rebuilt file is valid again.
    assert!(matches!(
        load_or_build(&lib, dir.path()).unwrap().1,
        Origin::Loaded
    ));
}

#[test]
fn corrupt_file_on_disk_is_rebuilt_with_reason() {
    let (_g, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let (c, _) = load_or_build(&lib, dir.path()).unwrap();
    let p = cache_path(dir.path(), c.source_sha256());
    let b = std::fs::read(&p).unwrap();
    std::fs::write(&p, &b[..b.len() / 3]).unwrap();
    let (c2, o) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o, Origin::Rebuilt { reason: Some(_) }));
    assert_eq!(c2, c);
}

#[test]
fn inconsistent_sources_are_errors_not_drops() {
    let (_g, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    // Remove a kinase from the kinome table: its matrix must not vanish silently.
    let k = root.join("kinase_data/kinome_information.tsv");
    let s = std::fs::read_to_string(&k).unwrap();
    let kept: String = s
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("FAKB\t"))
        .collect();
    std::fs::write(&k, kept).unwrap();
    let e = Cache::compile(&lib).unwrap_err();
    assert!(e.to_string().contains("FAKB"), "{e}");
}

#[test]
fn cache_dir_resolution() {
    let p = resolve_cache_dir(Some("/some/where".into())).unwrap();
    assert_eq!(p, PathBuf::from("/some/where"));
    // Empty value falls back to the platform default (the same as unset).
    assert_eq!(resolve_cache_dir(Some("".into())), resolve_cache_dir(None));
    if let Some(d) = resolve_cache_dir(None) {
        assert!(d.to_string_lossy().contains("ptmlink"));
    }
}

#[test]
fn a_loaded_fixture_cache_holds_its_data() {
    // Load the saved fixture cache and touch its data. Timing is not asserted (it is machine-dependent); the real-data
    // numbers are in the phase 1 fix report.
    let (lib, c) = compiled();
    let d = tempfile::tempdir().unwrap();
    let sha = source_sha256(&lib).unwrap();
    let p = cache_path(d.path(), &sha);
    c.save(&p).unwrap();
    let t = std::time::Instant::now();
    let l = Cache::load(&p, &sha).unwrap();
    eprintln!("fixture cache load: {:?}", t.elapsed());
    assert!(!l.kind(Kind::Tyrosine).unwrap().matrix().is_empty());
}

#[test]
fn platform_cache_dir_per_os() {
    let o = |s: &str| Some(std::ffi::OsString::from(s));
    let p = |os, x, h, l| platform_cache_dir(os, x, h, l);
    // Expected paths are built with the host's separator: the function is pure, so the "linux" and "macos"
    // cases also run on Windows, where `PathBuf::join` adds a backslash. The leading "/" is kept as a root.
    let joined = |parts: &[&str]| {
        let mut path = PathBuf::from("/");
        path.extend(parts);
        path
    };
    assert_eq!(
        p("linux", o("/x"), o("/h"), None),
        Some(joined(&["x", "ptmlink"]))
    );
    assert_eq!(
        p("linux", None, o("/h"), None),
        Some(joined(&["h", ".cache", "ptmlink"]))
    );
    // A relative XDG value is ignored, as the XDG spec says.
    assert_eq!(
        p("linux", o("rel"), o("/h"), None),
        Some(joined(&["h", ".cache", "ptmlink"]))
    );
    assert_eq!(p("linux", o(""), None, None), None);
    assert_eq!(
        p("macos", None, o("/Users/u"), None),
        Some(joined(&["Users", "u", "Library", "Caches", "ptmlink"]))
    );
    assert_eq!(
        p("windows", None, None, o("C:\\L")),
        Some(PathBuf::from("C:\\L").join("ptmlink"))
    );
    assert_eq!(p("windows", None, o("/h"), None), None);
}

/// Review phase 1, I3: nothing the cache leaves out is left out silently.
#[test]
fn kinome_row_without_matrix_is_counted_with_a_reason() {
    let (_g, root) = copy_fake();
    std::fs::remove_file(root.join("matrices/tyrosine/log2/FAKY2.tsv")).unwrap();
    let lib = KinaseLibrary::open(&root).unwrap();
    let c = Cache::compile(&lib).unwrap();
    let w: Vec<_> = c
        .warnings()
        .iter()
        .filter(|w| w.subject == "FAKY2" && w.kind == Some(Kind::Tyrosine))
        .collect();
    assert!(
        w.iter()
            .any(|w| w.reason.contains("kinome") && w.reason.contains("no matrix")),
        "{:?}",
        c.warnings()
    );
    assert_eq!(c.kind(Kind::Tyrosine).unwrap().kinases().len(), 1);
    // The warnings are part of the cache file, so they survive a load.
    let back = Cache::from_bytes(&c.to_bytes()).unwrap();
    assert_eq!(back.warnings(), c.warnings());
}

#[test]
fn a_clean_library_has_no_warnings() {
    let (_, c) = compiled();
    assert!(c.warnings().is_empty(), "{:?}", c.warnings());
}

#[test]
fn duplicate_matrix_name_in_the_kinome_is_an_error() {
    let (_g, root) = copy_fake();
    let k = root.join("kinase_data/kinome_information.tsv");
    let s = std::fs::read_to_string(&k).unwrap();
    let dup = s
        .lines()
        .find(|l| l.starts_with("FAKA\t"))
        .unwrap()
        .to_owned();
    std::fs::write(&k, format!("{s}{dup}\n")).unwrap();
    let lib = KinaseLibrary::open(&root).unwrap();
    let e = Cache::compile(&lib).unwrap_err();
    assert!(
        e.to_string().contains("FAKA") && e.to_string().contains("twice"),
        "{e}"
    );
}

#[cfg(feature = "parquet")]
#[test]
fn unusable_reference_columns_are_counted_with_a_reason() {
    use arrow_array::{ArrayRef, Float64Array, Int64Array, RecordBatch, StringArray};
    use std::sync::Arc;
    let (_g, root) = copy_fake();
    let n = 4usize;
    let f = |v: f64| -> ArrayRef { Arc::new(Float64Array::from(vec![v; n])) };
    let cols: Vec<(&str, ArrayRef)> = vec![
        (
            "Sequence",
            Arc::new(StringArray::from(vec!["AAAAAAAAAAAAAAA"; n])),
        ),
        ("FAKY1", f(1.0)),
        ("FAKY2", f(2.0)),
        ("EXTRA", f(3.0)),
        ("COUNT", Arc::new(Int64Array::from(vec![1i64; n]))),
    ];
    let batch = RecordBatch::try_from_iter(cols).unwrap();
    let p = root.join("substrates/ochoa/scored_phosprots/tyrosine_phosphoproteome_scored.parquet");
    let mut w = parquet::arrow::ArrowWriter::try_new(
        std::fs::File::create(&p).unwrap(),
        batch.schema(),
        None,
    )
    .unwrap();
    w.write(&batch).unwrap();
    w.close().unwrap();
    let lib = KinaseLibrary::open(&root).unwrap();
    let c = Cache::compile(&lib).unwrap();
    let why = |name: &str| {
        c.warnings()
            .iter()
            .find(|w| w.subject == name && w.kind == Some(Kind::Tyrosine))
            .map(|w| w.reason.clone())
    };
    assert!(
        why("EXTRA").unwrap().contains("no matrix"),
        "{:?}",
        c.warnings()
    );
    assert!(
        why("COUNT").unwrap().contains("not float64"),
        "{:?}",
        c.warnings()
    );
    assert!(why("FAKY1").is_none());
}

/// Review phase 1, I2: reference scores are stored as scaled i32 (score x 1e4) when, and only when, every value
/// of a family is exactly `k / 1e4` for an integer `k`; otherwise as f64. Either way the loaded values equal the
/// source exactly (measured on the real 1.8.0 file 2026-12-21: 0 of 26 235 668 values were not lossless).
#[cfg(feature = "parquet")]
fn tyrosine_with_scores(values: &[f64]) -> (tempfile::TempDir, KinaseLibrary) {
    use arrow_array::{ArrayRef, Float64Array, RecordBatch, StringArray};
    use std::sync::Arc;
    let (g, root) = copy_fake();
    let n = values.len();
    let col = |off: f64| -> ArrayRef {
        Arc::new(Float64Array::from(
            values.iter().map(|v| v + off).collect::<Vec<_>>(),
        ))
    };
    let cols: Vec<(&str, ArrayRef)> = vec![
        (
            "Sequence",
            Arc::new(StringArray::from(vec!["AAAAAAAAAAAAAAA"; n])),
        ),
        ("FAKY1", col(0.0)),
        ("FAKY2", col(1.0)),
    ];
    let batch = RecordBatch::try_from_iter(cols).unwrap();
    let p = root.join("substrates/ochoa/scored_phosprots/tyrosine_phosphoproteome_scored.parquet");
    let mut w = parquet::arrow::ArrowWriter::try_new(
        std::fs::File::create(&p).unwrap(),
        batch.schema(),
        None,
    )
    .unwrap();
    w.write(&batch).unwrap();
    w.close().unwrap();
    let lib = KinaseLibrary::open(&root).unwrap();
    (g, lib)
}

#[cfg(feature = "parquet")]
#[test]
fn reference_scores_are_scaled_i32_only_when_lossless() {
    // 4-decimal values, including negatives, and the 4-decimal numbers f64 cannot hold exactly.
    let exact = [-20.05, -0.0001, 0.0, 0.1234, 0.3, 13.718, 9.24, -0.0];
    let (_g1, lib1) = tyrosine_with_scores(&exact);
    let c1 = Cache::compile(&lib1).unwrap();
    // One value with a fifth decimal: not representable as k / 1e4.
    let mut inexact = exact.to_vec();
    inexact[3] = 0.12345;
    let (_g2, lib2) = tyrosine_with_scores(&inexact);
    let c2 = Cache::compile(&lib2).unwrap();
    let (b1, b2) = (c1.to_bytes(), c2.to_bytes());
    // 2 kinases x 8 scores: 4 bytes each smaller when scaled.
    assert_eq!(b2.len() - b1.len(), 2 * 8 * 4);
    for (c, b) in [(&c1, &b1), (&c2, &b2)] {
        let back = Cache::from_bytes(b).unwrap();
        assert_eq!(&back, c);
    }
    // Exact f64 equality with the source, for both encodings.
    for (lib, c) in [(&lib1, &c1), (&lib2, &c2)] {
        let refs = lib.read_reference_scores(Kind::Tyrosine, None).unwrap();
        let t = Cache::from_bytes(&c.to_bytes()).unwrap();
        let t = t.kind(Kind::Tyrosine).unwrap();
        for (k, m) in t.kinases().iter().enumerate() {
            let mut want = refs.column(&m.matrix_name).unwrap().to_vec();
            want.sort_by(f64::total_cmp);
            assert_eq!(t.reference(k).unwrap(), want.as_slice());
            let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(
                bits(t.reference(k).unwrap()),
                bits(&want),
                "bit-exact incl. -0.0"
            );
        }
    }
}

/// Review phase 1, I2: a warm start must not re-hash the 63 MB parquet. `load_or_build` keys a sidecar on the
/// size and modification time of the source files and takes the digest from it; `load_or_build_verified`
/// always re-hashes the files. A size-preserving edit that also keeps the modification time is the one change
/// the quick path cannot see; the verified path does.
#[test]
fn quick_start_trusts_size_and_mtime_and_verified_start_does_not() {
    let (_g, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let (c1, o) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o, Origin::Rebuilt { reason: None }));
    assert!(matches!(
        load_or_build(&lib, dir.path()).unwrap().1,
        Origin::Loaded
    ));

    // Same size, same mtime, different content (one digit changed).
    let f = root.join("matrices/ser_thr/log2/FAKA.tsv");
    let mtime = std::fs::metadata(&f).unwrap().modified().unwrap();
    let mut b = std::fs::read(&f).unwrap();
    let i = b.iter().rposition(u8::is_ascii_digit).unwrap();
    b[i] = if b[i] == b'1' { b'2' } else { b'1' };
    std::fs::write(&f, &b).unwrap();
    std::fs::File::options()
        .write(true)
        .open(&f)
        .unwrap()
        .set_modified(mtime)
        .unwrap();
    assert!(matches!(
        load_or_build(&lib, dir.path()).unwrap().1,
        Origin::Loaded
    ));
    let (c2, o) = load_or_build_verified(&lib, dir.path()).unwrap();
    assert!(matches!(o, Origin::Rebuilt { reason: None }), "{o:?}");
    assert_ne!(c2.source_sha256(), c1.source_sha256());
    // And the quick path now finds the right file for the new content.
    let (c3, o) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o, Origin::Loaded));
    assert_eq!(c3.source_sha256(), c2.source_sha256());
}

#[test]
fn quick_start_sees_a_changed_size_and_survives_a_lost_sidecar() {
    let (_g, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let (c1, _) = load_or_build(&lib, dir.path()).unwrap();
    let f = root.join("kinase_data/kinome_information.tsv");
    let s = std::fs::read_to_string(&f).unwrap();
    std::fs::write(&f, format!("{s}\n")).unwrap();
    let (c2, o) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o, Origin::Rebuilt { .. }));
    assert_ne!(c2.source_sha256(), c1.source_sha256());
    for e in std::fs::read_dir(dir.path()).unwrap() {
        let p = e.unwrap().path();
        if p.extension().is_some_and(|x| x == "digest") {
            std::fs::remove_file(p).unwrap();
        }
    }
    let (c3, o) = load_or_build(&lib, dir.path()).unwrap();
    assert!(matches!(o, Origin::Loaded), "{o:?}");
    assert_eq!(c3, c2);
}

/// Review phase 1, I6: every file the cache is built from is part of its key.
#[test]
fn every_source_file_kind_changes_the_digest() {
    #[cfg_attr(not(feature = "parquet"), allow(unused_mut))]
    let mut files = vec![
        "matrices/ser_thr/st_favorability.tsv",
        "kinase_data/kinome_information.tsv",
        "matrices/tyrosine/log2/FAKY1.tsv",
    ];
    #[cfg(feature = "parquet")]
    files.push("substrates/ochoa/scored_phosprots/ser_thr_phosphoproteome_scored.parquet");
    for rel in files {
        let (_g, root) = copy_fake();
        let lib = KinaseLibrary::open(&root).unwrap();
        let before = source_sha256(&lib).unwrap();
        let f = root.join(rel);
        let mut b = std::fs::read(&f).unwrap();
        let last = b.len() - 1;
        b[last] ^= 0x01;
        std::fs::write(&f, b).unwrap();
        assert_ne!(
            before,
            source_sha256(&lib).unwrap(),
            "{rel} is not in the digest"
        );
    }
}

/// A checksum-valid file whose size fields claim far more than it holds is `Truncated`, not an allocation.
#[test]
fn absurd_size_claims_with_a_valid_trailer_are_truncated() {
    let (_, c) = compiled();
    let b = c.to_bytes();
    let vlen = u32::from_le_bytes(b[12..16].try_into().unwrap()) as usize;
    let kind0 = 16 + vlen + 32 + 1; // tag at kind0, n_pos at kind0 + 1, n_res + 5, n_kin + 9, n_ref + 13
    for (off, bytes) in [
        (kind0 + 1, u32::MAX.to_le_bytes().to_vec()),
        (kind0 + 9, u32::MAX.to_le_bytes().to_vec()),
        (kind0 + 13, u64::MAX.to_le_bytes().to_vec()),
        (kind0 + 13, (u64::MAX / 8).to_le_bytes().to_vec()),
    ] {
        let mut bad = b.clone();
        bad[off..off + bytes.len()].copy_from_slice(&bytes);
        let body = bad.len() - 4;
        let sum = crc32fast::hash(&bad[..body]).to_le_bytes();
        bad[body..].copy_from_slice(&sum);
        assert!(
            matches!(Cache::from_bytes(&bad), Err(CacheError::Truncated)),
            "offset {off}"
        );
    }
}

/// A failed save leaves neither a partial file nor a temp file behind, and a reader never sees a partial cache.
#[test]
fn failed_save_leaves_no_temp_file() {
    let (lib, c) = compiled();
    let d = tempfile::tempdir().unwrap();
    let sha = source_sha256(&lib).unwrap();
    let p = cache_path(d.path(), &sha);
    // The target is a non-empty directory, so the final rename cannot succeed.
    std::fs::create_dir_all(p.join("x")).unwrap();
    assert!(matches!(c.save(&p), Err(CacheError::Io { .. })));
    let names: Vec<_> = std::fs::read_dir(d.path())
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect();
    assert_eq!(names.len(), 1, "{names:?}");
}
