//! Generic edge list: a CSV, TSV or parquet table with columns `a`, `b` and optionally `weight`.
//!
//! The columns `source`, `target` are accepted as `a`, `b`. The header row is required. Rows are counted by reason
//! (see the module documentation of [`super`] for the weight rule): `bad_row` (wrong number of cells), `bad_weight`,
//! `self_loop`, `endpoint_<code>` (an endpoint that is not a canonical UniProt accession; `<code>` is
//! [`IdError::reason_code`](crate::ids::IdError::reason_code)).

use super::graph::{GraphBuilder, GraphReport, tally, tally_vec};
use super::{
    NetworkError, NetworkKind, Provenance, Weight, column, endpoint_reason, input_file, read_table,
    weight_of,
};
use crate::context::Graph;
use crate::ids::Accession;
use crate::sites::Delimiter;
use std::collections::BTreeMap;
use std::path::Path;

/// Options for [`read_edge_list`].
#[derive(Debug, Clone, Copy, Default)]
pub struct EdgeListOptions {
    /// Field delimiter of a text table; `None`: tab for `.tsv`/`.tab`, comma for `.csv`, else decided from the header.
    pub delimiter: Option<Delimiter>,
}

/// Read an edge list into a [`Graph`].
pub fn read_edge_list(path: &Path, options: &EdgeListOptions) -> Result<Graph, NetworkError> {
    let table = read_table(
        path,
        &["a", "b", "weight", "source", "target"],
        options.delimiter,
    )?;
    let pick = |names: [&str; 2]| -> Result<usize, NetworkError> {
        column(&table.header, path, names[0])
            .or_else(|_| column(&table.header, path, names[1]))
            .map_err(|_| NetworkError::MissingColumn {
                path: path.to_path_buf(),
                column: names[0].to_string(),
            })
    };
    let (ia, ib) = (pick(["a", "source"])?, pick(["b", "target"])?);
    let iw = column(&table.header, path, "weight").ok();

    let mut builder = GraphBuilder::new();
    let mut skipped = BTreeMap::new();
    let mut adjusted = BTreeMap::new();
    for row in &table.rows {
        let Some(row) = row else {
            tally(&mut skipped, "bad_row");
            continue;
        };
        let (a, b) = match (
            Accession::parse_protein(&row[ia]),
            Accession::parse_protein(&row[ib]),
        ) {
            (Ok(a), Ok(b)) => (a, b),
            (Err(e), _) | (_, Err(e)) => {
                tally(&mut skipped, endpoint_reason(&e));
                continue;
            }
        };
        if a == b {
            tally(&mut skipped, "self_loop");
            continue;
        }
        let w = match weight_of(iw.map(|i| row[i].as_str())) {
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
        rows_read: table.rows.len(),
        skipped: tally_vec(skipped),
        adjusted: tally_vec(adjusted),
        ..GraphReport::default()
    };
    let mut provenance = Provenance::new(NetworkKind::EdgeList);
    provenance.files.push(input_file("edges", path)?);
    Ok(builder.build(report, NetworkKind::EdgeList, provenance))
}
