//! Reading BGEN files: header, sample identifiers, variants and genotype blocks.

use crate::error::{format_err, Error, Result};
use crate::genotypes::Genotypes;
use std::fs::File;
use std::path::Path;

/// How genotype blocks are compressed (header flag bits 0–1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    None,
    Zlib,
    Zstd,
}

/// The header block.
#[derive(Clone, Debug)]
pub struct Header {
    /// Number of variant data blocks, as stated in the header.
    pub n_variants: u32,
    /// Number of samples.
    pub n_samples: u32,
    pub compression: Compression,
    /// Layout of the variant data blocks (only 2 is supported).
    pub layout: u8,
    /// Whether a sample identifier block is present.
    pub has_sample_ids: bool,
    /// The header's free data area.
    pub free_data: Vec<u8>,
    /// Byte offset of the first variant data block.
    pub first_variant_offset: u64,
}

/// A variant's identifying data and the location of its genotype block.
#[derive(Clone, Debug, PartialEq)]
pub struct Variant {
    pub id: String,
    pub rsid: String,
    pub chrom: String,
    pub position: u32,
    pub alleles: Vec<String>,
    /// Byte offset of this variant's data block (as in a `.bgi` index).
    pub offset: u64,
    /// Byte offset of the next variant's data block.
    pub next_offset: u64,
    /// Offset and length of the stored (possibly compressed) genotype data.
    pub(crate) data_offset: u64,
    pub(crate) stored_len: usize,
    /// Length of the genotype data once decompressed.
    pub(crate) uncompressed_len: usize,
}

impl Variant {
    /// Size in bytes of the genotype data once decompressed.
    pub fn uncompressed_len(&self) -> usize {
        self.uncompressed_len
    }
}

/// Reads exactly `buf.len()` bytes at `offset`, without moving any shared file position, so
/// several threads can read the same file.
fn read_exact_at(file: &File, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileExt;
        file.read_exact_at(buf, offset)
    }
    #[cfg(windows)]
    {
        use std::os::windows::fs::FileExt;
        let (mut done, mut off) = (0usize, offset);
        while done < buf.len() {
            let n = file.seek_read(&mut buf[done..], off)?;
            if n == 0 {
                return Err(std::io::ErrorKind::UnexpectedEof.into());
            }
            done += n;
            off += n as u64;
        }
        Ok(())
    }
}

/// Little-endian field reader over a byte slice that reports truncation.
pub(crate) struct Cursor<'a> {
    pub b: &'a [u8],
    pub pos: usize,
}

#[derive(Debug)]
pub(crate) struct Truncated;

impl<'a> Cursor<'a> {
    pub fn new(b: &'a [u8]) -> Self {
        Cursor { b, pos: 0 }
    }
    pub fn bytes(&mut self, n: usize) -> std::result::Result<&'a [u8], Truncated> {
        let s = self.b.get(self.pos..self.pos + n).ok_or(Truncated)?;
        self.pos += n;
        Ok(s)
    }
    pub fn u8(&mut self) -> std::result::Result<u8, Truncated> {
        Ok(self.bytes(1)?[0])
    }
    pub fn u16(&mut self) -> std::result::Result<u16, Truncated> {
        Ok(u16::from_le_bytes(self.bytes(2)?.try_into().unwrap()))
    }
    pub fn u32(&mut self) -> std::result::Result<u32, Truncated> {
        Ok(u32::from_le_bytes(self.bytes(4)?.try_into().unwrap()))
    }
    pub fn string(&mut self, n: usize) -> std::result::Result<String, Truncated> {
        Ok(String::from_utf8_lossy(self.bytes(n)?).into_owned())
    }
}

/// A BGEN file opened for reading.
///
/// The file is read with positioned reads, so a `&BgenReader` can be shared between threads,
/// each with its own [`GenotypeBuffer`].
pub struct BgenReader {
    file: File,
    len: u64,
    header: Header,
    sample_ids: Option<Vec<String>>,
}

impl BgenReader {
    pub fn open(path: impl AsRef<Path>) -> Result<BgenReader> {
        let file = File::open(path.as_ref())?;
        let len = file.metadata()?.len();
        let mut first = [0u8; 4];
        read_exact_at(&file, &mut first, 0).map_err(|_| Error::Format("file shorter than 4 bytes".into()))?;
        let offset = u32::from_le_bytes(first) as u64;
        if offset + 4 > len {
            return format_err("offset to the first variant is past the end of the file");
        }
        let mut b = vec![0u8; (offset + 4) as usize];
        read_exact_at(&file, &mut b, 0)?;
        let (header, sample_ids) = parse_header(&b).map_err(|e| match e {
            Error::Format(m) => Error::Format(format!("{}: {m}", path.as_ref().display())),
            other => other,
        })?;
        Ok(BgenReader { file, len, header, sample_ids })
    }

    pub fn header(&self) -> &Header {
        &self.header
    }

    pub fn n_samples(&self) -> usize {
        self.header.n_samples as usize
    }

    /// Sample identifiers stored in the file, if it has a sample identifier block.
    pub fn sample_ids(&self) -> Option<&[String]> {
        self.sample_ids.as_deref()
    }

    /// Iterates over all variants in file order, reading their identifying data only.
    pub fn variants(&self) -> Variants<'_> {
        Variants { reader: self, offset: self.header.first_variant_offset, remaining: self.header.n_variants }
    }

    /// Reads the variant whose data block starts at `offset` (as given by a `.bgi` index or by
    /// [`Variant::next_offset`]).
    pub fn variant_at(&self, offset: u64) -> Result<Variant> {
        if self.header.layout != 2 {
            return Err(Error::Unsupported(format!("layout {} (only layout 2 is supported)", self.header.layout)));
        }
        let mut win = Vec::new();
        let mut size = 4096usize;
        loop {
            let avail = self.len.saturating_sub(offset) as usize;
            let want = size.min(avail);
            win.resize(want, 0);
            read_exact_at(&self.file, &mut win, offset)?;
            match parse_variant(&win, offset, self.header.compression) {
                Ok(v) => {
                    if v.next_offset > self.len {
                        return format_err(format!("variant {} at offset {offset} runs past the end of the file", v.rsid));
                    }
                    return Ok(v);
                }
                Err(Truncated) if want == size => size *= 4, // a field ran past the window: read more
                Err(Truncated) => return format_err(format!("truncated variant at offset {offset}")),
            }
        }
    }

    /// Reads and decompresses a variant's genotype block into `buf` and returns a view of it.
    pub fn read_genotypes<'b>(&self, v: &Variant, buf: &'b mut GenotypeBuffer) -> Result<Genotypes<'b>> {
        buf.stored.resize(v.stored_len, 0);
        read_exact_at(&self.file, &mut buf.stored, v.data_offset)?;
        buf.data.resize(v.uncompressed_len, 0);
        match self.header.compression {
            Compression::None => buf.data.copy_from_slice(&buf.stored),
            Compression::Zlib => buf.inflate(v)?,
            Compression::Zstd => buf.unzstd(v)?,
        }
        Genotypes::parse(&buf.data, self.header.n_samples, v.alleles.len())
            .map_err(|e| match e {
                Error::Format(m) => Error::Format(format!("variant {}: {m}", v.rsid)),
                other => other,
            })
    }
}

/// Iterator over a file's variants (identifying data only).
pub struct Variants<'a> {
    reader: &'a BgenReader,
    offset: u64,
    remaining: u32,
}

impl Iterator for Variants<'_> {
    type Item = Result<Variant>;
    fn next(&mut self) -> Option<Result<Variant>> {
        if self.remaining == 0 {
            return None;
        }
        self.remaining -= 1;
        match self.reader.variant_at(self.offset) {
            Ok(v) => {
                self.offset = v.next_offset;
                Some(Ok(v))
            }
            Err(e) => {
                self.remaining = 0;
                Some(Err(e))
            }
        }
    }
}

/// Reusable buffers (and decompressor state) for reading genotype blocks; one per thread.
pub struct GenotypeBuffer {
    stored: Vec<u8>,
    data: Vec<u8>,
    #[cfg(feature = "zlib")]
    inflater: Option<libdeflater::Decompressor>,
    #[cfg(feature = "zstd")]
    zstd: Option<zstd::bulk::Decompressor<'static>>,
}

impl Default for GenotypeBuffer {
    fn default() -> Self {
        Self::new()
    }
}

impl GenotypeBuffer {
    pub fn new() -> Self {
        GenotypeBuffer {
            stored: Vec::new(),
            data: Vec::new(),
            #[cfg(feature = "zlib")]
            inflater: None,
            #[cfg(feature = "zstd")]
            zstd: None,
        }
    }

    #[allow(unused_variables)]
    fn inflate(&mut self, v: &Variant) -> Result<()> {
        #[cfg(feature = "zlib")]
        {
            let d = self.inflater.get_or_insert_with(libdeflater::Decompressor::new);
            let got = d
                .zlib_decompress(&self.stored, &mut self.data)
                .map_err(|e| Error::Compression(format!("variant {}: {e:?}", v.rsid)))?;
            if got != v.uncompressed_len {
                return Err(Error::Compression(format!("variant {}: decompressed size differs from the stated size", v.rsid)));
            }
            Ok(())
        }
        #[cfg(not(feature = "zlib"))]
        Err(Error::Compression("zlib-compressed BGEN, but the `zlib` feature is not enabled".into()))
    }

    #[allow(unused_variables)]
    fn unzstd(&mut self, v: &Variant) -> Result<()> {
        #[cfg(feature = "zstd")]
        {
            if self.zstd.is_none() {
                self.zstd = Some(zstd::bulk::Decompressor::new().map_err(|e| Error::Compression(e.to_string()))?);
            }
            let d = self.zstd.as_mut().unwrap();
            let got = d
                .decompress_to_buffer(&self.stored[..], &mut self.data[..])
                .map_err(|e| Error::Compression(format!("variant {}: {e}", v.rsid)))?;
            if got != v.uncompressed_len {
                return Err(Error::Compression(format!("variant {}: decompressed size differs from the stated size", v.rsid)));
            }
            Ok(())
        }
        #[cfg(not(feature = "zstd"))]
        Err(Error::Compression("zstd-compressed BGEN, but the `zstd` feature is not enabled".into()))
    }
}

fn parse_header(b: &[u8]) -> Result<(Header, Option<Vec<String>>)> {
    let trunc = |_| Error::Format("truncated header".into());
    let mut c = Cursor::new(b);
    let offset = c.u32().map_err(trunc)? as u64;
    let lh = c.u32().map_err(trunc)? as usize;
    if lh < 20 || 4 + lh > b.len() {
        return format_err("invalid header length");
    }
    let n_variants = c.u32().map_err(trunc)?;
    let n_samples = c.u32().map_err(trunc)?;
    let magic = c.bytes(4).map_err(trunc)?;
    if magic != b"bgen" && magic != [0u8; 4] {
        return format_err("not a BGEN file (bad magic number)");
    }
    let free_data = c.bytes(lh - 20).map_err(trunc)?.to_vec();
    let flags = c.u32().map_err(trunc)?;
    let compression = match flags & 3 {
        0 => Compression::None,
        1 => Compression::Zlib,
        2 => Compression::Zstd,
        x => return format_err(format!("unknown compression flag {x}")),
    };
    let layout = ((flags >> 2) & 0xF) as u8;
    let has_sample_ids = flags >> 31 == 1;
    let sample_ids = if has_sample_ids {
        let lsi = c.u32().map_err(trunc)? as usize;
        let ns = c.u32().map_err(trunc)?;
        if ns != n_samples {
            return format_err("sample identifier block has a different number of samples from the header");
        }
        if 4 + lh + lsi > b.len() {
            return format_err("sample identifier block runs past the first variant");
        }
        let mut ids = Vec::with_capacity(ns as usize);
        for _ in 0..ns {
            let l = c.u16().map_err(trunc)? as usize;
            ids.push(c.string(l).map_err(trunc)?);
        }
        Some(ids)
    } else {
        None
    };
    let header = Header {
        n_variants,
        n_samples,
        compression,
        layout,
        has_sample_ids,
        free_data,
        first_variant_offset: offset + 4,
    };
    Ok((header, sample_ids))
}

/// Parses a layout-2 variant from `b`, the file's bytes from `offset` on.
fn parse_variant(b: &[u8], offset: u64, compression: Compression) -> std::result::Result<Variant, Truncated> {
    let mut c = Cursor::new(b);
    let l = c.u16()? as usize;
    let id = c.string(l)?;
    let l = c.u16()? as usize;
    let rsid = c.string(l)?;
    let l = c.u16()? as usize;
    let chrom = c.string(l)?;
    let position = c.u32()?;
    let k = c.u16()? as usize;
    let mut alleles = Vec::with_capacity(k);
    for _ in 0..k {
        let l = c.u32()? as usize;
        alleles.push(c.string(l)?);
    }
    let total = c.u32()? as usize; // C: bytes of genotype data (including D if compressed)
    let (data_rel, stored_len, uncompressed_len) = if compression == Compression::None {
        (c.pos, total, total)
    } else {
        let d = c.u32()? as usize;
        (c.pos, total.saturating_sub(4), d)
    };
    let next_offset = offset + (data_rel + stored_len) as u64;
    Ok(Variant {
        id,
        rsid,
        chrom,
        position,
        alleles,
        offset,
        next_offset,
        data_offset: offset + data_rel as u64,
        stored_len,
        uncompressed_len,
    })
}
