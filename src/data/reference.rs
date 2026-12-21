use super::DataError;
use arrow_array::{
    Array, Float64Array, LargeStringArray, RecordBatch, StringArray, StringViewArray,
};
use arrow_schema::DataType;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use std::path::Path;

/// Scored reference phosphoproteome: one score column per kinase matrix, one row per reference site.
///
/// Held column-wise (one `Vec<f64>` per requested kinase) so a caller can ask for only the matrices it needs.
/// Rows follow the file; the sequences repeat when a window repeats.
#[derive(Debug, Clone, PartialEq)]
pub struct ReferenceScores {
    sequences: Vec<String>,
    kinases: Vec<String>,
    columns: Vec<Vec<f64>>,
    skipped: Vec<(String, String)>,
}

impl ReferenceScores {
    /// The window (`Sequence`) of each row.
    pub fn sequences(&self) -> &[String] {
        &self.sequences
    }
    /// Kinase (matrix) names of the loaded columns, in file order.
    pub fn kinases(&self) -> &[String] {
        &self.kinases
    }
    /// Columns of the file that are not scores and were not read, each with the reason (`(name, reason)`): a
    /// non-float64 column is never silently ignored.
    pub fn skipped_columns(&self) -> &[(String, String)] {
        &self.skipped
    }
    /// The scores of one kinase, one per row, or `None` if that column was not loaded.
    pub fn column(&self, kinase: &str) -> Option<&[f64]> {
        let i = self.kinases.iter().position(|k| k == kinase)?;
        Some(&self.columns[i])
    }
}

const SEQUENCE: &str = "Sequence";

fn perr(path: &Path, message: impl Into<String>) -> DataError {
    DataError::Parquet {
        path: path.to_path_buf(),
        message: message.into(),
    }
}

pub(crate) fn read(path: &Path, only: Option<&[&str]>) -> Result<ReferenceScores, DataError> {
    let file = std::fs::File::open(path).map_err(|source| {
        if source.kind() == std::io::ErrorKind::NotFound {
            DataError::NotFound {
                path: path.to_path_buf(),
                what: "scored reference parquet".into(),
            }
        } else {
            DataError::Io {
                path: path.to_path_buf(),
                source,
            }
        }
    })?;
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(file).map_err(|e| perr(path, e.to_string()))?;
    let schema = builder.schema().clone();
    let rows = usize::try_from(builder.metadata().file_metadata().num_rows()).unwrap_or(0);
    if schema.field_with_name(SEQUENCE).is_err() {
        return Err(DataError::MissingColumn {
            path: path.to_path_buf(),
            column: SEQUENCE.into(),
        });
    }
    let skipped: Vec<(String, String)> = schema
        .fields()
        .iter()
        .filter(|f| f.name() != SEQUENCE && *f.data_type() != DataType::Float64)
        .map(|f| {
            (
                f.name().clone(),
                format!("not float64 (is {}), not read", f.data_type()),
            )
        })
        .collect();
    let all: Vec<String> = schema
        .fields()
        .iter()
        .filter(|f| f.name() != SEQUENCE && *f.data_type() == DataType::Float64)
        .map(|f| f.name().clone())
        .collect();
    let wanted: Vec<String> = match only {
        None => all.clone(),
        Some(names) => {
            for n in names {
                if !all.iter().any(|a| a == n) {
                    return Err(DataError::MissingColumn {
                        path: path.to_path_buf(),
                        column: (*n).to_owned(),
                    });
                }
            }
            // File order, each once.
            all.iter()
                .filter(|a| names.contains(&a.as_str()))
                .cloned()
                .collect()
        }
    };
    let mask = ProjectionMask::columns(
        builder.parquet_schema(),
        wanted.iter().map(String::as_str).chain([SEQUENCE]),
    );
    let reader = builder
        .with_projection(mask)
        .build()
        .map_err(|e| perr(path, e.to_string()))?;
    let mut sequences = Vec::with_capacity(rows);
    let mut columns: Vec<Vec<f64>> = wanted.iter().map(|_| Vec::with_capacity(rows)).collect();
    for batch in reader {
        let batch: RecordBatch = batch.map_err(|e| perr(path, e.to_string()))?;
        let base = sequences.len();
        push_sequences(path, &batch, &mut sequences)?;
        for (name, out) in wanted.iter().zip(columns.iter_mut()) {
            let idx = batch
                .schema()
                .index_of(name)
                .map_err(|e| perr(path, e.to_string()))?;
            let arr = batch
                .column(idx)
                .as_any()
                .downcast_ref::<Float64Array>()
                .ok_or_else(|| perr(path, format!("column {name} is not float64")))?;
            if let Some(i) = (0..arr.len()).find(|&i| arr.is_null(i)) {
                return Err(perr(
                    path,
                    format!("column {name}: null at row {}", base + i),
                ));
            }
            out.extend_from_slice(arr.values());
        }
    }
    Ok(ReferenceScores {
        sequences,
        kinases: wanted,
        columns,
        skipped,
    })
}

fn push_sequences(
    path: &Path,
    batch: &RecordBatch,
    out: &mut Vec<String>,
) -> Result<(), DataError> {
    let idx = batch
        .schema()
        .index_of(SEQUENCE)
        .map_err(|e| perr(path, e.to_string()))?;
    let col = batch.column(idx);
    let any = col.as_any();
    macro_rules! take {
        ($t:ty) => {
            if let Some(a) = any.downcast_ref::<$t>() {
                if let Some(i) = (0..a.len()).find(|&i| a.is_null(i)) {
                    return Err(perr(
                        path,
                        format!("column {SEQUENCE}: null at row {}", out.len() + i),
                    ));
                }
                out.extend(a.iter().flatten().map(str::to_owned));
                return Ok(());
            }
        };
    }
    take!(StringArray);
    take!(LargeStringArray);
    take!(StringViewArray);
    Err(perr(
        path,
        format!(
            "column {SEQUENCE} is {}, expected a string",
            col.data_type()
        ),
    ))
}
