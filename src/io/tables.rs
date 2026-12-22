//! Column names and Arrow schemas of `links.parquet` and `edges.parquet`.

use arrow_schema::{DataType, Field, Schema};
use std::sync::Arc;

/// Columns of `links.parquet` and `links.csv`, in file order (`schema/links.schema.json`).
pub const LINKS_COLUMNS: [&str; 10] = [
    "site_id",
    "enzyme_id",
    "enzyme_gene",
    "matrix",
    "kin_type",
    "log2_score",
    "percentile",
    "rank_percentile",
    "rank_score",
    "input_row",
];

/// Columns of `edges.parquet`, in file order: the ten of ptmweave network format v1 (`EDGE_COLUMNS` in ptmweave
/// `src/ptmweave/network.py`, read 2026-12-21), then `score_kind` (ptmlink's addition: what `score` is).
pub const EDGE_COLUMNS: [&str; 11] = [
    "source_id",
    "target_id",
    "edge_type",
    "sign",
    "score",
    "evidence_class",
    "source_db",
    "db_version",
    "reference",
    "licence",
    "score_kind",
];

/// Columns of `sites.csv`, in file order (every input row, used or not).
pub(crate) const SITES_COLUMNS: [&str; 10] = [
    "input_row",
    "site_id",
    "uniprot",
    "residue",
    "position",
    "ptm",
    "status",
    "reason",
    "detail",
    "links",
];

/// The optional column of `links.parquet` that the expression gate adds (v0.2): last, after the context columns.
pub const GATE_COLUMN: &str = "gate";

/// The optional column of `links.parquet` that a calibration adds (v0.2): the calibrated probability, last.
pub const PROBABILITY_COLUMN: &str = "probability";

/// The schema of `links.parquet`; with `context` the four nullable context columns of
/// [`CONTEXT_COLUMNS`](crate::context::CONTEXT_COLUMNS) follow `input_row`, and with `gate` the nullable boolean
/// [`GATE_COLUMN`] comes last.
pub(crate) fn links_schema(context: bool, gate: bool, probability: bool) -> Arc<Schema> {
    let f = |n: &str, t: DataType, nullable: bool| Field::new(n, t, nullable);
    let mut fields = vec![
        f("site_id", DataType::Utf8, true),
        f("enzyme_id", DataType::Utf8, true),
        f("enzyme_gene", DataType::Utf8, true),
        f("matrix", DataType::Utf8, false),
        f("kin_type", DataType::Utf8, false),
        f("log2_score", DataType::Float64, true),
        f("percentile", DataType::Float64, true),
        f("rank_percentile", DataType::UInt32, true),
        f("rank_score", DataType::UInt32, true),
        f("input_row", DataType::UInt32, false),
    ];
    if context {
        fields.extend(
            crate::context::CONTEXT_COLUMNS
                .iter()
                .map(|n| f(n, DataType::Float64, true)),
        );
    }
    if gate {
        fields.push(f(GATE_COLUMN, DataType::Boolean, true));
    }
    if probability {
        fields.push(f(PROBABILITY_COLUMN, DataType::Float64, true));
    }
    Arc::new(Schema::new(fields))
}

/// ptmweave writes `sign` as int8, `score` as float64 and the rest as strings, with nulls only in `score`,
/// `db_version` and `reference`; `score_kind` is a string without nulls.
pub(crate) fn edges_schema() -> Arc<Schema> {
    let f = |n: &str, t: DataType, nullable: bool| Field::new(n, t, nullable);
    Arc::new(Schema::new(vec![
        f("source_id", DataType::Utf8, false),
        f("target_id", DataType::Utf8, false),
        f("edge_type", DataType::Utf8, false),
        f("sign", DataType::Int8, false),
        f("score", DataType::Float64, true),
        f("evidence_class", DataType::Utf8, false),
        f("source_db", DataType::Utf8, false),
        f("db_version", DataType::Utf8, true),
        f("reference", DataType::Utf8, true),
        f("licence", DataType::Utf8, false),
        f("score_kind", DataType::Utf8, false),
    ]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schemas_match_the_column_lists() {
        let names = |s: Arc<Schema>| {
            s.fields()
                .iter()
                .map(|f| f.name().clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(names(links_schema(false, false, false)), LINKS_COLUMNS);
        let with: Vec<String> = LINKS_COLUMNS
            .iter()
            .chain(crate::context::CONTEXT_COLUMNS.iter())
            .map(|s| (*s).to_string())
            .collect();
        assert_eq!(names(links_schema(true, false, false)), with);
        let mut with_gate = with.clone();
        with_gate.push("gate".to_string());
        assert_eq!(names(links_schema(true, true, false)), with_gate);
        let mut only_gate: Vec<String> = LINKS_COLUMNS.iter().map(|s| (*s).to_string()).collect();
        only_gate.push("gate".to_string());
        assert_eq!(names(links_schema(false, true, false)), only_gate);
        let mut with_prob = with_gate.clone();
        with_prob.push("probability".to_string());
        assert_eq!(names(links_schema(true, true, true)), with_prob);
        let mut only_prob: Vec<String> = LINKS_COLUMNS.iter().map(|s| (*s).to_string()).collect();
        only_prob.push("probability".to_string());
        assert_eq!(names(links_schema(false, false, true)), only_prob);
        assert_eq!(names(edges_schema()), EDGE_COLUMNS);
    }
}
