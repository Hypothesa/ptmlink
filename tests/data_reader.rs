//! Reader tests on the invented fake library (`tests/fixtures/fake_kl`) and on malformed copies of it.
//! Every number below is an invented fixture value, not Kinase Library data.

use ptmlink::data::{DataError, KinaseLibrary, Kind};
use std::path::{Path, PathBuf};

fn fake() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/fake_kl")
}

/// Copy the fixture to a temp dir, return (guard, databases dir).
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

fn edit(path: &Path, f: impl FnOnce(String) -> String) {
    let s = std::fs::read_to_string(path).unwrap();
    std::fs::write(path, f(s)).unwrap();
}

fn faka(root: &Path) -> PathBuf {
    root.join("matrices/ser_thr/log2/FAKA.tsv")
}

#[test]
fn opens_databases_dir_sdist_root_and_package_dir() {
    assert!(KinaseLibrary::open(fake()).is_ok());
    let (_d, root) = copy_fake();
    let sdist = root.parent().unwrap().join("sdist/kinase_library-1.8.0");
    let pkg = sdist.join("kinase_library");
    std::fs::create_dir_all(&pkg).unwrap();
    std::fs::rename(&root, pkg.join("databases")).unwrap();
    assert!(KinaseLibrary::open(&pkg).is_ok());
    assert!(KinaseLibrary::open(&sdist).is_ok());
    assert!(KinaseLibrary::open(pkg.join("databases")).is_ok());
}

#[test]
fn open_without_databases_is_an_error_naming_the_path() {
    let d = tempfile::tempdir().unwrap();
    let e = KinaseLibrary::open(d.path()).unwrap_err();
    assert!(matches!(e, DataError::NotFound { .. }), "{e}");
    assert!(e.to_string().contains(d.path().to_str().unwrap()));
    let e = KinaseLibrary::open(d.path().join("nope")).unwrap_err();
    assert!(matches!(e, DataError::NotFound { .. }), "{e}");
}

#[test]
fn matrix_values_come_from_headers_in_file_order_independent_way() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let m = lib.read_matrix(Kind::SerThr, "FAKA").unwrap();
    assert_eq!(m.name(), "FAKA");
    assert_eq!(m.kind(), Kind::SerThr);
    assert_eq!(m.positions(), &[-5, -4, -3, -2, -1, 1, 2, 3, 4]);
    assert_eq!(m.residues().len(), 23);
    // The file's first residue column is N (shuffled on purpose); look up by header.
    assert_eq!(m.get(-5, 'N'), Some(-1.6955));
    assert_eq!(m.get(-4, 'E'), Some(-0.0458));
    assert_eq!(m.get(0, 'E'), None);
    assert_eq!(m.get(-5, 'Z'), None);
}

#[test]
fn tyrosine_matrices_have_ten_positions() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let m = lib.read_matrix(Kind::Tyrosine, "FAKY1").unwrap();
    assert_eq!(m.positions(), &[-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]);
    assert_eq!(m.get(-5, 'A'), Some(-0.8437));
    assert_eq!(m.get(-5, 's'), Some(-0.2429));
    assert_eq!(m.get(-5, 'T'), Some(0.7512));
}

#[test]
fn lists_and_reads_all_matrices_sorted() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    assert_eq!(
        lib.matrix_names(Kind::SerThr).unwrap(),
        ["FAKA", "FAKB", "FAKC"]
    );
    assert_eq!(
        lib.matrix_names(Kind::Tyrosine).unwrap(),
        ["FAKY1", "FAKY2"]
    );
    assert_eq!(lib.read_matrices(Kind::SerThr).unwrap().len(), 3);
}

#[test]
fn favorability_by_header() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let f = lib.read_favorability().unwrap();
    assert_eq!(f.len(), 3);
    let a = f.iter().find(|r| r.name == "FAKA").unwrap();
    assert_eq!((a.s, a.t), (0.0545, 1.0));
}

#[test]
fn kinome_table() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let k = lib.read_kinome().unwrap();
    assert_eq!(k.len(), 5);
    let b = k.iter().find(|e| e.matrix_name == "FAKB").unwrap();
    assert_eq!(b.kind, Kind::SerThr);
    assert_eq!(b.uniprot_id, "Q0FAK2");
    assert_eq!(b.pdb_id, None);
    assert!(!b.dual_specificity);
    let y = k.iter().find(|e| e.matrix_name == "FAKY2").unwrap();
    assert_eq!(y.kind, Kind::Tyrosine);
    assert_eq!(y.pdb_id.as_deref(), Some("9FA4"));
    assert_eq!(y.kl_library, "tyr");
}

#[cfg(feature = "parquet")]
#[test]
fn reference_scores_by_column() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    let r = lib
        .read_reference_scores(Kind::SerThr, Some(&["FAKB"]))
        .unwrap();
    assert_eq!(r.sequences().len(), 400);
    assert_eq!(r.kinases(), ["FAKB"]);
    assert_eq!(r.column("FAKB").unwrap().len(), 400);
    assert!(r.column("FAKA").is_none());
    let all = lib.read_reference_scores(Kind::SerThr, None).unwrap();
    assert_eq!(all.kinases().len(), 3);
    let t = lib.read_reference_scores(Kind::Tyrosine, None).unwrap();
    assert_eq!(t.sequences().len(), 120);
    assert!(t.sequences().iter().all(|s| s.len() == 15));
    let e = lib
        .read_reference_scores(Kind::SerThr, Some(&["NOPE"]))
        .unwrap_err();
    assert!(matches!(e, DataError::MissingColumn { .. }), "{e}");
}

#[cfg(feature = "parquet")]
#[test]
fn reference_missing_or_garbage_file() {
    let (_d, root) = copy_fake();
    let p = root.join("substrates/ochoa/scored_phosprots/tyrosine_phosphoproteome_scored.parquet");
    std::fs::write(&p, b"not parquet").unwrap();
    let lib = KinaseLibrary::open(&root).unwrap();
    assert!(matches!(
        lib.read_reference_scores(Kind::Tyrosine, None).unwrap_err(),
        DataError::Parquet { .. }
    ));
    std::fs::remove_file(&p).unwrap();
    assert!(matches!(
        lib.read_reference_scores(Kind::Tyrosine, None).unwrap_err(),
        DataError::NotFound { .. }
    ));
}

// ---- malformed copies of the matrix file ----

#[test]
fn matrix_missing_residue_column() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| {
        s.lines()
            .map(|l| {
                let mut c: Vec<&str> = l.split('\t').collect();
                c.remove(3);
                c.join("\t")
            })
            .collect::<Vec<_>>()
            .join("\n")
            + "\n"
    });
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    assert!(matches!(e, DataError::MissingColumn { .. }), "{e}");
    assert!(e.to_string().contains("FAKA.tsv"), "{e}");
}

#[test]
fn matrix_duplicated_position() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| s.replacen("\n-4\t", "\n-5\t", 1));
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    match &e {
        DataError::DuplicatePosition { line, position, .. } => {
            assert_eq!((*line, *position), (3, -5))
        }
        _ => panic!("{e}"),
    }
}

#[test]
fn matrix_non_numeric_cell_names_line_and_column() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| s.replacen("-1.6955", "abc", 1));
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    match &e {
        DataError::Parse { line, column, .. } => assert_eq!((*line, *column), (2, 2)),
        _ => panic!("{e}"),
    }
    assert!(e.to_string().contains("abc"));
}

#[test]
fn matrix_nan_and_inf_are_rejected() {
    for bad in ["NaN", "inf"] {
        let (_d, root) = copy_fake();
        edit(&faka(&root), |s| s.replacen("-1.6955", bad, 1));
        let e = KinaseLibrary::open(&root)
            .unwrap()
            .read_matrix(Kind::SerThr, "FAKA")
            .unwrap_err();
        assert!(matches!(e, DataError::Parse { .. }), "{bad}: {e}");
    }
}

#[test]
fn matrix_wrong_residue_header() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| s.replacen("\tN\t", "\tZ\t", 1));
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    match &e {
        DataError::BadResidueHeader {
            line,
            column,
            found,
            ..
        } => {
            assert_eq!((*line, *column, found.as_str()), (1, 2, "Z"));
        }
        _ => panic!("{e}"),
    }
}

#[test]
fn matrix_duplicate_residue_header() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| s.replacen("\tN\t", "\tE\t", 1));
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    assert!(matches!(e, DataError::BadResidueHeader { .. }), "{e}");
}

#[test]
fn matrix_ragged_row() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| {
        let mut it = s.splitn(3, '\n');
        let (h, r1, rest) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
        let cut = r1.rsplit_once('\t').unwrap().0;
        format!("{h}\n{cut}\n{rest}")
    });
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    match &e {
        DataError::Parse { line, .. } => assert_eq!(*line, 2),
        _ => panic!("{e}"),
    }
}

#[test]
fn matrix_non_integer_position() {
    let (_d, root) = copy_fake();
    edit(&faka(&root), |s| s.replacen("\n-3\t", "\nx\t", 1));
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_matrix(Kind::SerThr, "FAKA")
        .unwrap_err();
    match &e {
        DataError::Parse { line, column, .. } => assert_eq!((*line, *column), (4, 1)),
        _ => panic!("{e}"),
    }
}

#[test]
fn matrix_missing_file_and_empty_file() {
    let (_d, root) = copy_fake();
    let lib = KinaseLibrary::open(&root).unwrap();
    assert!(matches!(
        lib.read_matrix(Kind::SerThr, "NOPE").unwrap_err(),
        DataError::NotFound { .. }
    ));
    std::fs::write(faka(&root), "").unwrap();
    assert!(matches!(
        lib.read_matrix(Kind::SerThr, "FAKA").unwrap_err(),
        DataError::Empty { .. }
    ));
    std::fs::write(faka(&root), "\tA\n").unwrap();
    assert!(matches!(
        lib.read_matrix(Kind::SerThr, "FAKA").unwrap_err(),
        DataError::Empty { .. } | DataError::MissingColumn { .. }
    ));
}

#[test]
fn matrix_name_cannot_escape_the_folder() {
    let lib = KinaseLibrary::open(fake()).unwrap();
    for n in ["../x", "a/b", "", ".."] {
        assert!(lib.read_matrix(Kind::SerThr, n).is_err(), "{n}");
    }
    // Names that would resolve to REAL files if the guard were absent (review phase 1, I6): the error must be
    // the name guard, not a missing file.
    for n in [
        "../log2/FAKA",
        "../../tyrosine/log2/FAKY1",
        "FAKA/../FAKB",
        "..\\log2\\FAKA",
    ] {
        let e = lib.read_matrix(Kind::SerThr, n).unwrap_err();
        assert!(matches!(e, DataError::InvalidName { .. }), "{n}: {e}");
    }
    assert!(lib.read_matrix(Kind::SerThr, "FAKA").is_ok());
}

#[test]
fn kinome_missing_column_and_bad_value() {
    let (_d, root) = copy_fake();
    let p = root.join("kinase_data/kinome_information.tsv");
    let orig = std::fs::read_to_string(&p).unwrap();
    std::fs::write(&p, orig.replacen("UNIPROT_ID", "UNIPROT_IDX", 1)).unwrap();
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_kinome()
        .unwrap_err();
    assert!(matches!(e, DataError::MissingColumn { .. }), "{e}");
    std::fs::write(&p, orig.replacen("FALSE", "maybe", 1)).unwrap();
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_kinome()
        .unwrap_err();
    assert!(matches!(e, DataError::Parse { .. }), "{e}");
    std::fs::write(&p, "").unwrap();
    assert!(matches!(
        KinaseLibrary::open(&root)
            .unwrap()
            .read_kinome()
            .unwrap_err(),
        DataError::Empty { .. }
    ));
}

#[test]
fn favorability_missing_column_and_bad_number() {
    let (_d, root) = copy_fake();
    let p = root.join("matrices/ser_thr/st_favorability.tsv");
    let orig = std::fs::read_to_string(&p).unwrap();
    std::fs::write(&p, orig.replacen("\tt", "\tq", 1)).unwrap();
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_favorability()
        .unwrap_err();
    assert!(matches!(e, DataError::MissingColumn { .. }), "{e}");
    std::fs::write(&p, orig.replacen("0.0545", "zz", 1)).unwrap();
    let e = KinaseLibrary::open(&root)
        .unwrap()
        .read_favorability()
        .unwrap_err();
    assert!(matches!(e, DataError::Parse { .. }), "{e}");
}
