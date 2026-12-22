//! Task 8.1: network readers and the sparse graph, on the invented fixtures of tests/fixtures/networks/.

use ptmlink::context::{
    EdgeListOptions, Graph, NetworkError, NetworkKind, STRING_THRESHOLD_UNSET, StringOptions,
    read_edge_list, read_ptmweave_network, read_string,
};
use ptmlink::ids::Accession;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/networks")
}

fn acc(s: &str) -> Accession {
    Accession::parse(s).unwrap()
}

fn skipped(g: &Graph, reason: &str) -> usize {
    g.report()
        .skipped
        .iter()
        .find(|(r, _)| r == reason)
        .map_or(0, |(_, n)| *n)
}

fn adjusted(g: &Graph, reason: &str) -> usize {
    g.report()
        .adjusted
        .iter()
        .find(|(r, _)| r == reason)
        .map_or(0, |(_, n)| *n)
}

fn weight(g: &Graph, a: &str, b: &str) -> Option<f64> {
    let (i, j) = (g.index_of(&acc(a))?, g.index_of(&acc(b))?);
    let (cols, vals) = g.neighbours(i);
    cols.iter().position(|&c| c as usize == j).map(|p| vals[p])
}

/// The sum identity of every reader: each row read is kept, merged into a kept edge, or skipped with a reason.
fn assert_identity(g: &Graph) {
    let r = g.report();
    let skipped: usize = r.skipped.iter().map(|(_, n)| n).sum();
    assert_eq!(r.rows_read, r.edges + r.duplicates_merged + skipped);
    assert_eq!(r.nodes, g.n_nodes());
    assert_eq!(r.edges, g.n_edges());
}

// ---------------------------------------------------------------- ptmweave directory

#[test]
fn ptmweave_fixture_counts_every_row() {
    let g = read_ptmweave_network(&fixtures().join("ptmweave_v1")).unwrap();
    assert_identity(&g);
    let r = g.report();
    assert_eq!(r.rows_read, 12);
    assert_eq!(g.n_edges(), 5);
    assert_eq!(r.duplicates_merged, 1);
    assert_eq!(skipped(&g, "edge_type:enzyme->site"), 1);
    assert_eq!(skipped(&g, "edge_type:tf->gene"), 1);
    assert_eq!(skipped(&g, "self_loop"), 1);
    assert_eq!(skipped(&g, "bad_weight"), 1);
    assert_eq!(skipped(&g, "endpoint_not_a_node"), 1);
    assert_eq!(skipped(&g, "endpoint_not_accession"), 1);
    assert_eq!(r.skipped.len(), 6);
    assert_eq!(adjusted(&g, "weight_1_no_score"), 1);
    assert_eq!(adjusted(&g, "weight_1_score_above_1"), 1);
    // nodes: seven protein nodes of the table; the site node is counted, not used
    assert_eq!(r.node_rows_read, 8);
    assert_eq!(r.node_skipped, vec![("node_not_protein".to_string(), 1)]);
    assert_eq!(g.n_nodes(), 7);
    assert_eq!(r.isolated_nodes, 1);
    assert!(g.index_of(&acc("Q0NET9")).is_some());
}

#[test]
fn ptmweave_weights_are_undirected_and_merged_with_max() {
    let g = read_ptmweave_network(&fixtures().join("ptmweave_v1")).unwrap();
    assert_eq!(weight(&g, "Q0NET1", "Q0NET2"), Some(0.9));
    assert_eq!(weight(&g, "Q0NET2", "Q0NET1"), Some(0.9));
    assert_eq!(weight(&g, "Q0NET2", "Q0NET3"), Some(1.0));
    assert_eq!(weight(&g, "Q0NET1", "Q0NET5"), Some(1.0));
    assert_eq!(weight(&g, "Q0NET2", "Q0NET6"), Some(0.4));
    assert_eq!(weight(&g, "Q0NET5", "Q0NET6"), None);
}

#[test]
fn ptmweave_provenance_carries_licences_and_hashes() {
    let g = read_ptmweave_network(&fixtures().join("ptmweave_v1")).unwrap();
    let p = g.provenance();
    assert_eq!(p.kind, NetworkKind::PtmweaveNetwork);
    assert_eq!(p.files.len(), 3);
    assert!(p.files.iter().all(|f| f.sha256.len() == 64));
    let licences = p.licences_json.as_deref().unwrap();
    assert!(
        licences.contains("\"licences\":[\"invented\"]"),
        "{licences}"
    );
    assert_eq!(p.format.as_deref(), Some("ptmweave-network/1"));
}

fn copy_dir(from: &Path, to: &Path) {
    for entry in std::fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        std::fs::copy(entry.path(), to.join(entry.file_name())).unwrap();
    }
}

#[test]
fn ptmweave_wrong_format_is_refused() {
    let tmp = tempfile::tempdir().unwrap();
    copy_dir(&fixtures().join("ptmweave_v1"), tmp.path());
    let m = std::fs::read_to_string(tmp.path().join("manifest.json")).unwrap();
    std::fs::write(
        tmp.path().join("manifest.json"),
        m.replace("ptmweave-network/1", "ptmweave-network/2"),
    )
    .unwrap();
    let err = read_ptmweave_network(tmp.path()).unwrap_err();
    assert!(
        matches!(err, NetworkError::UnknownFormat { ref found, .. } if found == "ptmweave-network/2"),
        "{err}"
    );
}

#[test]
fn ptmweave_missing_manifest_or_tables_is_an_error() {
    let tmp = tempfile::tempdir().unwrap();
    assert!(matches!(
        read_ptmweave_network(tmp.path()).unwrap_err(),
        NetworkError::Io { .. }
    ));
}

fn csv_network(dir: &Path, nodes: &str, edges: &str) {
    std::fs::write(
        dir.join("manifest.json"),
        r#"{"format": "ptmweave-network/1", "licences": {"licences": ["x"]}}"#,
    )
    .unwrap();
    std::fs::write(dir.join("nodes.csv"), nodes).unwrap();
    std::fs::write(dir.join("edges.csv"), edges).unwrap();
}

#[test]
fn ptmweave_csv_fallback_and_node_kind_checks() {
    let tmp = tempfile::tempdir().unwrap();
    csv_network(
        tmp.path(),
        "id,kind\nQ0NET1,protein\nQ0NET2,protein\nQ0NET3,site\nQ0NET2,protein\nbad id,protein\n",
        "source_id,target_id,edge_type,score\nQ0NET1,Q0NET2,protein-protein,0.5\nQ0NET1,Q0NET3,protein-protein,0.5\n\
         Q0NET1,Q0NET2,protein-protein,nan\n",
    );
    let g = read_ptmweave_network(tmp.path()).unwrap();
    assert_identity(&g);
    // a repeated node row and a node row with a bad id are counted, a kind=site node is not a protein
    assert_eq!(g.report().node_rows_read, 5);
    let nodes_skipped: Vec<_> = g.report().node_skipped.clone();
    assert_eq!(
        nodes_skipped,
        vec![
            ("node_duplicate".to_string(), 1),
            ("node_id_not_accession".to_string(), 1),
            ("node_not_protein".to_string(), 1)
        ]
    );
    assert_eq!(skipped(&g, "endpoint_not_protein_node"), 1);
    // a missing (NaN) score counts as no score: weight 1, merged with max against 0.5
    assert_eq!(weight(&g, "Q0NET1", "Q0NET2"), Some(1.0));
    assert_eq!(g.report().duplicates_merged, 1);
}

#[test]
fn ptmweave_missing_column_is_an_error() {
    let tmp = tempfile::tempdir().unwrap();
    csv_network(
        tmp.path(),
        "id,kind\nQ0NET1,protein\n",
        "source_id,target_id,score\nQ0NET1,Q0NET2,0.5\n",
    );
    let err = read_ptmweave_network(tmp.path()).unwrap_err();
    assert!(
        matches!(err, NetworkError::MissingColumn { ref column, .. } if column == "edge_type"),
        "{err}"
    );
}

// ---------------------------------------------------------------- STRING

fn string_files() -> (PathBuf, PathBuf) {
    let d = fixtures().join("string_like");
    (
        d.join("9606.protein.links.v12.0.txt"),
        d.join("9606.protein.aliases.v12.0.txt"),
    )
}

fn opts(threshold: u32) -> StringOptions {
    StringOptions {
        threshold: Some(threshold),
        ..StringOptions::default()
    }
}

#[test]
fn string_threshold_has_no_default() {
    assert_eq!(STRING_THRESHOLD_UNSET, None);
    let (links, aliases) = string_files();
    let err = read_string(&links, &aliases, &StringOptions::default()).unwrap_err();
    assert!(matches!(err, NetworkError::StringThresholdUnset), "{err}");
    let err = read_string(&links, &aliases, &opts(1001)).unwrap_err();
    assert!(
        matches!(err, NetworkError::StringThresholdRange { value: 1001 }),
        "{err}"
    );
}

#[test]
fn string_counts_every_row_with_a_reason() {
    let (links, aliases) = string_files();
    let g = read_string(&links, &aliases, &opts(400)).unwrap();
    assert_identity(&g);
    assert_eq!(g.report().rows_read, 20);
    assert_eq!(skipped(&g, "bad_row"), 1);
    assert_eq!(skipped(&g, "bad_score"), 2);
    assert_eq!(skipped(&g, "zero_score"), 1);
    assert_eq!(skipped(&g, "below_threshold"), 2);
    assert_eq!(skipped(&g, "self_loop"), 2);
    assert_eq!(skipped(&g, "endpoint_unmapped"), 4);
    assert_eq!(skipped(&g, "endpoint_ambiguous"), 4);
    assert_eq!(g.n_edges(), 2);
    assert_eq!(g.report().duplicates_merged, 2);
    assert_eq!(weight(&g, "Q0STR1", "Q0STR2"), Some(0.9));
    assert_eq!(weight(&g, "Q0STR2", "Q0STR4"), Some(0.45));
    assert_eq!(g.n_nodes(), 3);
    assert_eq!(g.report().isolated_nodes, 0);
}

#[test]
fn string_mapping_report() {
    let (links, aliases) = string_files();
    let g = read_string(&links, &aliases, &opts(400)).unwrap();
    let m = g.report().mapping.as_ref().unwrap();
    assert_eq!(m.alias_rows_read, 11);
    assert_eq!(m.alias_rows_uniprot_ac, 8); // p1 twice, p2, p3 twice, p4, p6, p7
    assert_eq!(m.alias_rows_not_accession, 1);
    assert_eq!(m.string_ids_with_uniprot_ac, 5);
    assert_eq!(m.ids_mapped, 4);
    assert_eq!(m.ids_ambiguous, 1);
    assert_eq!(m.ids_not_in_known_set, 0);
    assert_eq!(m.ids_sharing_accession, 2);
}

#[test]
fn string_known_set_resolves_ambiguity_and_nothing_else() {
    let (links, aliases) = string_files();
    let known: BTreeSet<Accession> = ["Q0STR1", "Q0STR2", "Q0STR3", "Q0STR4"]
        .iter()
        .map(|s| acc(s))
        .collect();
    let o = StringOptions {
        threshold: Some(400),
        known: Some(known),
        ..StringOptions::default()
    };
    let g = read_string(&links, &aliases, &o).unwrap();
    assert_identity(&g);
    assert_eq!(skipped(&g, "endpoint_ambiguous"), 0);
    assert_eq!(skipped(&g, "endpoint_unmapped"), 4);
    assert_eq!(g.n_edges(), 4);
    assert_eq!(weight(&g, "Q0STR3", "Q0STR4"), Some(0.999));
    assert!(g.index_of(&acc("Q0STR8")).is_none());
}

#[test]
fn string_known_set_only_chooses_between_several_accessions_and_never_removes_a_single_one() {
    let (links, aliases) = string_files();
    let o = StringOptions {
        threshold: Some(400),
        known: Some(BTreeSet::from([acc("Q0STR1"), acc("Q0STR2")])),
        ..StringOptions::default()
    };
    let g = read_string(&links, &aliases, &o).unwrap();
    assert_identity(&g);
    let m = g.report().mapping.as_ref().unwrap();
    // p3 has two accessions and none of them is known: not mapped, counted. p4 and p6 have one accession each (Q0STR4,
    // not in the known set): mapped all the same (the known set once removed them, which cut the graph down to the
    // user's proteins).
    assert_eq!(m.ids_not_in_known_set, 1);
    assert_eq!(m.ids_mapped, 4);
    assert_eq!(m.ids_single_accession, 4);
    assert_eq!(m.ids_resolved_by_known, 0);
    assert!(g.index_of(&acc("Q0STR4")).is_some());
    let k = m.known_set.as_ref().unwrap();
    assert_eq!(
        (k.source.as_str(), k.size),
        ("accessions given by the caller", 2)
    );
}

#[test]
fn string_known_set_that_resolves_an_id_with_several_accessions_is_counted_as_resolved() {
    let (links, aliases) = string_files();
    let o = StringOptions {
        threshold: Some(400),
        known: Some(BTreeSet::from([acc("Q0STR3")])),
        known_source: Some("a test list".into()),
        ..StringOptions::default()
    };
    let g = read_string(&links, &aliases, &o).unwrap();
    let m = g.report().mapping.as_ref().unwrap();
    assert_eq!(m.ids_resolved_by_known, 1);
    assert_eq!(m.ids_ambiguous, 0);
    assert_eq!(
        m.ids_mapped,
        m.ids_single_accession + m.ids_resolved_by_known
    );
    let k = m.known_set.as_ref().unwrap();
    assert_eq!((k.source.as_str(), k.size), ("a test list", 1));
}

#[test]
fn string_provenance_states_licence_and_changes() {
    let (links, aliases) = string_files();
    let g = read_string(&links, &aliases, &opts(400)).unwrap();
    let p = g.provenance();
    assert_eq!(p.kind, NetworkKind::String);
    assert_eq!(p.licence.as_deref(), Some("CC BY 4.0"));
    assert_eq!(p.source_version.as_deref(), Some("v12.0"));
    assert_eq!(p.files.len(), 2);
    let changes = p.changes.join(" | ");
    for needle in ["thresholded", "mapped to UniProt", "random-walk"] {
        assert!(changes.contains(needle), "{changes}");
    }
    assert!(changes.contains("combined_score >= 400"), "{changes}");
}

#[test]
fn string_version_other_than_12_is_refused() {
    let tmp = tempfile::tempdir().unwrap();
    let (links, aliases) = string_files();
    let l11 = tmp.path().join("9606.protein.links.v11.5.txt");
    std::fs::copy(&links, &l11).unwrap();
    let err = read_string(&l11, &aliases, &opts(400)).unwrap_err();
    assert!(matches!(err, NetworkError::StringVersion { .. }), "{err}");
}

#[test]
fn string_wrong_header_is_refused() {
    let tmp = tempfile::tempdir().unwrap();
    let (_, aliases) = string_files();
    let l = tmp.path().join("links.txt");
    std::fs::write(&l, "protein1\tprotein2\tscore\n").unwrap();
    let err = read_string(&l, &aliases, &opts(400)).unwrap_err();
    assert!(matches!(err, NetworkError::StringHeader { .. }), "{err}");
    let (links, _) = string_files();
    let a = tmp.path().join("aliases.txt");
    std::fs::write(&a, "#string_protein_id\talias\n").unwrap();
    let err = read_string(&links, &a, &opts(400)).unwrap_err();
    assert!(
        matches!(err, NetworkError::MissingColumn { ref column, .. } if column == "source"),
        "{err}"
    );
}

#[cfg(feature = "gzip")]
#[test]
fn string_gzip_reads_like_plain_text_and_hashes_the_file_as_given() {
    use std::io::Write;
    let tmp = tempfile::tempdir().unwrap();
    let (links, aliases) = string_files();
    let gz = |src: &Path, name: &str| {
        let out = tmp.path().join(name);
        let mut e = flate2::write::GzEncoder::new(
            std::fs::File::create(&out).unwrap(),
            flate2::Compression::fast(),
        );
        e.write_all(&std::fs::read(src).unwrap()).unwrap();
        e.finish().unwrap();
        out
    };
    let (lgz, agz) = (
        gz(&links, "9606.protein.links.v12.0.txt.gz"),
        gz(&aliases, "9606.protein.aliases.v12.0.txt.gz"),
    );
    let plain = read_string(&links, &aliases, &opts(400)).unwrap();
    let zipped = read_string(&lgz, &agz, &opts(400)).unwrap();
    assert_eq!(plain.report(), zipped.report());
    assert_eq!(plain.accessions(), zipped.accessions());
    assert_ne!(
        plain.provenance().files[0].sha256,
        zipped.provenance().files[0].sha256
    );
}

#[test]
fn string_is_deterministic_and_independent_of_row_order() {
    let (links, aliases) = string_files();
    let a = read_string(&links, &aliases, &opts(400)).unwrap();
    let b = read_string(&links, &aliases, &opts(400)).unwrap();
    assert_eq!(a.edges().collect::<Vec<_>>(), b.edges().collect::<Vec<_>>());
    let tmp = tempfile::tempdir().unwrap();
    let text = std::fs::read_to_string(&links).unwrap();
    let mut lines: Vec<&str> = text.lines().collect();
    let header = lines.remove(0);
    lines.reverse();
    let l2 = tmp.path().join("9606.protein.links.v12.0.txt");
    std::fs::write(&l2, format!("{header}\n{}\n", lines.join("\n"))).unwrap();
    let c = read_string(&l2, &aliases, &opts(400)).unwrap();
    assert_eq!(a.accessions(), c.accessions());
    assert_eq!(a.edges().collect::<Vec<_>>(), c.edges().collect::<Vec<_>>());
}

// ---------------------------------------------------------------- generic edge list

#[test]
fn edge_list_csv_counts_every_row() {
    let g = read_edge_list(
        &fixtures().join("edgelist/edges.csv"),
        &EdgeListOptions::default(),
    )
    .unwrap();
    assert_identity(&g);
    assert_eq!(g.report().rows_read, 9);
    assert_eq!(skipped(&g, "bad_weight"), 2);
    assert_eq!(skipped(&g, "self_loop"), 1);
    assert_eq!(skipped(&g, "endpoint_not_accession"), 1);
    assert_eq!(skipped(&g, "bad_row"), 1);
    assert_eq!(g.report().duplicates_merged, 1);
    assert_eq!(g.n_edges(), 3);
    assert_eq!(g.n_nodes(), 5);
    assert_eq!(weight(&g, "Q0LST1", "Q0LST2"), Some(0.8));
    assert_eq!(weight(&g, "Q0LST2", "Q0LST3"), Some(1.0));
    assert_eq!(weight(&g, "Q0LST5", "Q0LST6"), Some(1.0));
    assert_eq!(adjusted(&g, "weight_1_no_score"), 1);
    assert_eq!(adjusted(&g, "weight_1_score_above_1"), 1);
    assert_eq!(g.provenance().kind, NetworkKind::EdgeList);
}

#[test]
fn edge_list_without_weight_column_and_parquet() {
    let tsv = read_edge_list(
        &fixtures().join("edgelist/edges.tsv"),
        &EdgeListOptions::default(),
    )
    .unwrap();
    assert_eq!(tsv.n_edges(), 3);
    assert_eq!(weight(&tsv, "Q0LST1", "Q0LST3"), Some(1.0));
    assert_eq!(adjusted(&tsv, "weight_1_no_score"), 3);
    let pq = read_edge_list(
        &fixtures().join("edgelist/edges.parquet"),
        &EdgeListOptions::default(),
    )
    .unwrap();
    assert_identity(&pq);
    assert_eq!(weight(&pq, "Q0LST1", "Q0LST2"), Some(0.25));
    assert_eq!(weight(&pq, "Q0LST2", "Q0LST3"), Some(1.0));
}

#[test]
fn edge_list_missing_column_is_an_error() {
    let err = read_edge_list(
        &fixtures().join("edgelist/no_b.csv"),
        &EdgeListOptions::default(),
    )
    .unwrap_err();
    assert!(
        matches!(err, NetworkError::MissingColumn { ref column, .. } if column == "b"),
        "{err}"
    );
}

// ---------------------------------------------------------------- column normalisation

#[test]
fn column_normalisation_on_a_fixture_graph() {
    let g = read_ptmweave_network(&fixtures().join("ptmweave_v1")).unwrap();
    let m = g.column_stochastic();
    assert_eq!(m.dangling(), &[g.index_of(&acc("Q0NET9")).unwrap()]);
    let sums = m.column_sums();
    for (j, s) in sums.iter().enumerate() {
        if m.dangling().contains(&j) {
            assert_eq!(*s, 0.0);
        } else {
            assert!((s - 1.0).abs() < 1e-12, "column {j}: {s}");
        }
    }
}
