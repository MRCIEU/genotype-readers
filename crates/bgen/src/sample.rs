//! `.sample` files (Oxford format): a header line of column names, a line of column types
//! (`0` for each identifier column), then one line per sample. Files with one identifier
//! column (e.g. `ID_1` or `id`) or two (`ID_1 ID_2`) are accepted.

use crate::error::{format_err, Result};
use std::io::BufRead;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct SampleFile {
    /// Column names (normally `ID_1` and `ID_2`, or a single identifier column).
    pub columns: Vec<String>,
    /// Column types from the second line (`0` for the ID columns, then `D`, `C`, `P`, `B`).
    pub types: Vec<String>,
    /// One row of whitespace-separated fields per sample.
    pub rows: Vec<Vec<String>>,
    /// Number of identifier columns (1 or 2).
    pub n_id_columns: usize,
}

impl SampleFile {
    pub fn read(path: impl AsRef<Path>) -> Result<SampleFile> {
        let f = std::fs::File::open(path.as_ref())?;
        Self::from_reader(std::io::BufReader::new(f))
    }

    pub fn from_reader(r: impl BufRead) -> Result<SampleFile> {
        let mut lines = r.lines();
        let split = |s: &str| s.split_whitespace().map(String::from).collect::<Vec<_>>();
        let columns = match lines.next() {
            Some(l) => split(&l?),
            None => return format_err("empty sample file"),
        };
        let types = match lines.next() {
            Some(l) => split(&l?),
            None => return format_err("sample file has no column-type line"),
        };
        if columns.is_empty() || types.is_empty() || types[0] != "0" {
            return format_err("sample file must start with an identifier column, with type `0` on the second line");
        }
        let n_id_columns = if types.len() >= 2 && types[1] == "0" && columns.len() >= 2 { 2 } else { 1 };
        let mut rows = Vec::new();
        for l in lines {
            let l = l?;
            if l.trim().is_empty() {
                continue;
            }
            let row = split(&l);
            if row.len() < n_id_columns {
                return format_err(format!("sample file line {} has too few fields", rows.len() + 3));
            }
            rows.push(row);
        }
        Ok(SampleFile { columns, types, rows, n_id_columns })
    }

    /// (first identifier, second identifier if the file has two) for each sample.
    pub fn ids(&self) -> impl Iterator<Item = (&str, Option<&str>)> {
        let two = self.n_id_columns == 2;
        self.rows.iter().map(move |r| (r[0].as_str(), if two { Some(r[1].as_str()) } else { None }))
    }
}
