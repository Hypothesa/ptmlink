//! Reader of a ptmweave network directory (format `ptmweave-network/1`), the OmniPath network of the spec.
//!
//! Checked 2026-12-21 against `docs/format.md`, `src/ptmweave/network.py` and `schema/network-v1.schema.json` of the
//! ptmweave checkout (read only): a directory with `manifest.json`, `nodes.parquet` and `edges.parquet` (`nodes.csv`,
//! `edges.csv` when there is no parquet, as ptmweave's own reader falls back); node columns `id, kind, uniprot, ...`
//! with `kind` in `protein`, `site` and a protein's `id` the UniProt accession; edge columns `source_id, target_id,
//! edge_type, ..., score, ...`; `edge_type` in `enzyme->site`, `tf->gene`, `ptm<->ptm`, `protein-protein`;
//! `protein-protein` edges "are stored once, in one direction"; `score` "the source's own score, on that source's
//! scale", null where the source gives none. The manifest's `format` must be `ptmweave-network/1`; any other string is
//! refused.
//!
//! Used: the `protein` rows of the node table (every one is a node of the graph, so a protein without a usable edge is
//! an isolated node, counted) and the `protein-protein` rows of the edge table, undirected, with the weight rule of
//! [`super`]. Reasons of an edge row not used: `edge_type:<type>` (another edge type), `bad_weight`,
//! `endpoint_<code>` (an end that is not a canonical accession, which includes site ids), `endpoint_not_a_node` (not in
//! the node table), `endpoint_not_protein_node` (a node whose `kind` is not `protein`), `self_loop`. Reasons of a
//! node row not used: `node_not_protein`, `node_id_<code>`, `node_duplicate`.
//!
//! The manifest's `licences` block is carried unchanged into [`Provenance::licences_json`].

use super::graph::{GraphBuilder, GraphReport, tally, tally_vec};
use super::{
    NetworkError, NetworkKind, Provenance, Weight, column, endpoint_reason, input_file, read_table,
    weight_of,
};
use crate::context::Graph;
use crate::ids::Accession;
use std::collections::BTreeMap;
use std::path::Path;

/// The manifest `format` this reader accepts.
pub const PTMWEAVE_NETWORK_FORMAT: &str = "ptmweave-network/1";

const EDGE_TYPE: &str = "protein-protein";

fn table_path(dir: &Path, stem: &str) -> std::path::PathBuf {
    let parquet = dir.join(format!("{stem}.parquet"));
    if parquet.exists() {
        parquet
    } else {
        dir.join(format!("{stem}.csv"))
    }
}

/// Read the `protein-protein` network of a ptmweave directory into a [`Graph`].
pub fn read_ptmweave_network(dir: &Path) -> Result<Graph, NetworkError> {
    let manifest_path = dir.join("manifest.json");
    let text =
        std::fs::read_to_string(&manifest_path).map_err(|e| NetworkError::io(&manifest_path, e))?;
    let manifest: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| NetworkError::Manifest {
            path: manifest_path.clone(),
            message: e.to_string(),
        })?;
    let Some(object) = manifest.as_object() else {
        return Err(NetworkError::Manifest {
            path: manifest_path,
            message: "not a JSON object".into(),
        });
    };
    let format = object.get("format").and_then(|v| v.as_str()).unwrap_or("");
    if format != PTMWEAVE_NETWORK_FORMAT {
        return Err(NetworkError::UnknownFormat {
            path: manifest_path,
            found: format.to_string(),
            expected: PTMWEAVE_NETWORK_FORMAT,
        });
    }

    let (nodes_path, edges_path) = (table_path(dir, "nodes"), table_path(dir, "edges"));
    let nodes = read_table(&nodes_path, &["id", "kind"], None)?;
    let (n_id, n_kind) = (
        column(&nodes.header, &nodes_path, "id")?,
        column(&nodes.header, &nodes_path, "kind")?,
    );
    let edges = read_table(
        &edges_path,
        &["source_id", "target_id", "edge_type", "score"],
        None,
    )?;
    let (e_src, e_dst, e_type) = (
        column(&edges.header, &edges_path, "source_id")?,
        column(&edges.header, &edges_path, "target_id")?,
        column(&edges.header, &edges_path, "edge_type")?,
    );
    let e_score = column(&edges.header, &edges_path, "score").ok();

    let mut builder = GraphBuilder::new();
    // node id text -> true when a protein node
    let mut node_kind: BTreeMap<String, bool> = BTreeMap::new();
    let mut node_skipped = BTreeMap::new();
    for row in &nodes.rows {
        let Some(row) = row else {
            tally(&mut node_skipped, "bad_row");
            continue;
        };
        let (id, kind) = (row[n_id].as_str(), row[n_kind].as_str());
        if node_kind.contains_key(id) {
            tally(&mut node_skipped, "node_duplicate");
            continue;
        }
        node_kind.insert(id.to_string(), kind == "protein");
        if kind != "protein" {
            tally(&mut node_skipped, "node_not_protein");
            continue;
        }
        match Accession::parse_protein(id) {
            Ok(a) => {
                builder.node(&a);
            }
            Err(e) => {
                node_kind.insert(id.to_string(), false);
                tally(&mut node_skipped, format!("node_id_{}", e.reason_code()));
            }
        }
    }

    let mut skipped = BTreeMap::new();
    let mut adjusted = BTreeMap::new();
    for row in &edges.rows {
        let Some(row) = row else {
            tally(&mut skipped, "bad_row");
            continue;
        };
        if row[e_type] != EDGE_TYPE {
            tally(&mut skipped, format!("edge_type:{}", row[e_type]));
            continue;
        }
        let (a, b) = match (
            Accession::parse_protein(&row[e_src]),
            Accession::parse_protein(&row[e_dst]),
        ) {
            (Ok(a), Ok(b)) => (a, b),
            (Err(e), _) | (_, Err(e)) => {
                tally(&mut skipped, endpoint_reason(&e));
                continue;
            }
        };
        let mut missing = false;
        let mut not_protein = false;
        for text in [&row[e_src], &row[e_dst]] {
            match node_kind.get(text.as_str()) {
                None => missing = true,
                Some(false) => not_protein = true,
                Some(true) => {}
            }
        }
        if missing {
            tally(&mut skipped, "endpoint_not_a_node");
            continue;
        }
        if not_protein {
            tally(&mut skipped, "endpoint_not_protein_node");
            continue;
        }
        if a == b {
            tally(&mut skipped, "self_loop");
            continue;
        }
        let w = match weight_of(e_score.map(|i| row[i].as_str())) {
            Weight::Use(w) => w,
            Weight::One(reason) => {
                tally(&mut adjusted, reason);
                1.0
            }
            Weight::Bad => {
                tally(&mut skipped, "bad_weight");
                continue;
            }
        };
        builder.edge(&a, &b, w);
    }

    let report = GraphReport {
        rows_read: edges.rows.len(),
        skipped: tally_vec(skipped),
        adjusted: tally_vec(adjusted),
        node_rows_read: nodes.rows.len(),
        node_skipped: tally_vec(node_skipped),
        ..GraphReport::default()
    };
    let mut provenance = Provenance::new(NetworkKind::PtmweaveNetwork);
    provenance.format = Some(format.to_string());
    provenance.files = vec![
        input_file("manifest", &dir.join("manifest.json"))?,
        input_file("nodes", &nodes_path)?,
        input_file("edges", &edges_path)?,
    ];
    provenance.licences_json = object
        .get("licences")
        .map(|v| serde_json::to_string(v).expect("a JSON value serialises"));
    provenance
        .parameters
        .push(("edge_type".into(), EDGE_TYPE.into()));
    provenance.changes.push(
        "protein-protein edges only, treated as undirected; weight = score when in (0, 1], else 1; repeated pairs merged \
         with the largest weight; used as random-walk-with-restart features"
            .into(),
    );
    Ok(builder.build(report, NetworkKind::PtmweaveNetwork, provenance))
}
