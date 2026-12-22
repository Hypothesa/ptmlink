//! The pynetworkin reader and mapping on an INVENTED file of the verified shape
//! (`tests/fixtures/pynetworkin_invented.tsv`: pynetworkin's 18 columns, made-up values) and an invented table.

use ptmlink_bench::invented::{Signal, generate};
use ptmlink_bench::pynetworkin::{COLUMNS, map_to_table, read_pynetworkin};
use std::path::PathBuf;

fn fixture() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pynetworkin_invented.tsv")
}

#[test]
fn the_fixture_has_the_verified_columns() {
    let f = read_pynetworkin(&fixture()).unwrap();
    assert_eq!((f.columns, f.rows.len(), f.bad_rows), (18, 12, 0));
    let head = std::fs::read_to_string(fixture()).unwrap();
    assert_eq!(head.lines().next().unwrap(), COLUMNS.join("\t"));
    assert_eq!(f.sha256.len(), 64);
    // the quoted field with doubled quotes was read as one cell
    assert_eq!(f.rows[3].enzyme, "GENE3");
}

#[test]
fn every_row_is_mapped_or_counted_with_its_reason() {
    let inv = generate(4, 10, Signal::Noise, 1);
    let f = read_pynetworkin(&fixture()).unwrap();
    let m = map_to_table(&f, &inv.table);
    let c = &m.counts;
    assert_eq!(c.rows_read, 12);
    let expect = [
        ("recovered_no_position", 1),
        ("no_position", 1),
        ("tree_not_kin", 1),
        ("name_not_uniprot_accession", 1),
        ("bad_score", 1),
        ("bad_position", 1),
        ("site_not_in_rows", 1),
        ("kinase_name_not_in_rows", 1),
    ];
    for (k, n) in expect {
        assert_eq!(c.unmapped.get(k), Some(&n), "{k}: {:?}", c.unmapped);
    }
    let unmapped: usize = c.unmapped.values().sum();
    assert_eq!(c.pairs_mapped, 3);
    assert_eq!(c.duplicate_pairs_merged, 1);
    assert_eq!(
        unmapped + c.pairs_mapped + c.duplicate_pairs_merged,
        c.rows_read,
        "no row is lost"
    );
    // the duplicate keeps the larger score; scores land on the right rows
    let find = |kin: usize, site: &str| {
        (0..inv.table.n())
            .find(|i| {
                inv.table.kinase[*i] as usize == kin
                    && inv.table.sites[inv.table.site[*i] as usize] == site
            })
            .unwrap()
    };
    assert_eq!(m.score[find(1, "Q0P000-S-10-phospho")], Some(0.7));
    assert_eq!(m.score[find(2, "Q0P000-S-20-phospho")], Some(0.3));
    assert_eq!(m.score[find(3, "Q0P001-S-10-phospho")], Some(0.04));
    assert_eq!(c.rows_scored, 3);
    assert_eq!(
        c.rows_not_reported,
        inv.table.n() - 3,
        "a pair that is not in the file is not scored 0"
    );
    assert!(
        m.pairs
            .iter()
            .any(|p| p.0 == "Q0K001" && (p.2 - 0.7).abs() < 1e-12)
    );
}

#[test]
fn a_file_of_another_shape_is_refused() {
    let d = tempfile::tempdir().unwrap();
    let p = d.path().join("x.tsv");
    // the generic three-column shape is not pynetworkin's: refused, never half-read
    std::fs::write(
        &p,
        "kinase_uniprot\tsite_id\tscore\nQ0K001\tQ0P000-S-10-phospho\t0.5\n",
    )
    .unwrap();
    let e = read_pynetworkin(&p).unwrap_err().to_string();
    assert!(e.contains("not a pynetworkin result file"), "{e}");
}
