//! `.bgi` index files (an SQLite database with a `Variant` table), as written by bgenix.

use crate::error::Result;
use std::path::Path;

/// One row of the index's `Variant` table.
#[derive(Debug, Clone, PartialEq)]
pub struct IndexEntry {
    pub chrom: String,
    pub position: u32,
    pub rsid: String,
    pub n_alleles: u32,
    pub allele1: String,
    pub allele2: String,
    /// Byte offset of the variant in the BGEN file (pass to `BgenReader::variant_at`).
    pub file_start_position: u64,
    pub size_in_bytes: u64,
}

/// Reads all index entries, in file order.
pub fn read_index(path: impl AsRef<Path>) -> Result<Vec<IndexEntry>> {
    let conn = rusqlite::Connection::open_with_flags(path.as_ref(), rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let mut stmt = conn.prepare(
        "SELECT chromosome, position, rsid, number_of_alleles, allele1, allele2, file_start_position, size_in_bytes \
         FROM Variant ORDER BY file_start_position",
    )?;
    let rows = stmt.query_map([], |r| {
        Ok(IndexEntry {
            chrom: r.get(0)?,
            position: r.get::<_, i64>(1)? as u32,
            rsid: r.get(2)?,
            n_alleles: r.get::<_, i64>(3)? as u32,
            allele1: r.get(4)?,
            allele2: r.get::<_, Option<String>>(5)?.unwrap_or_default(),
            file_start_position: r.get::<_, i64>(6)? as u64,
            size_in_bytes: r.get::<_, i64>(7)? as u64,
        })
    })?;
    Ok(rows.collect::<rusqlite::Result<Vec<_>>>()?)
}
