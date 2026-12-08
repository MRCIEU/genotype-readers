use std::fmt;

/// Errors from reading or writing BGEN files.
#[derive(Debug)]
pub enum Error {
    /// An I/O error.
    Io(std::io::Error),
    /// The file does not follow the BGEN format (truncated, inconsistent lengths, …).
    Format(String),
    /// A valid BGEN feature this crate does not support (layout 1, …).
    Unsupported(String),
    /// A genotype block could not be decompressed, or the compression is not enabled.
    Compression(String),
    /// Invalid input given to the writer or to a decoding function.
    Invalid(String),
    /// An error reading a `.bgi` index.
    #[cfg(feature = "bgi")]
    Index(rusqlite::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(e) => write!(f, "I/O error: {e}"),
            Error::Format(m) => write!(f, "invalid BGEN file: {m}"),
            Error::Unsupported(m) => write!(f, "unsupported BGEN feature: {m}"),
            Error::Compression(m) => write!(f, "compression error: {m}"),
            Error::Invalid(m) => write!(f, "invalid input: {m}"),
            #[cfg(feature = "bgi")]
            Error::Index(e) => write!(f, "bgi index error: {e}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Error::Io(e) => Some(e),
            #[cfg(feature = "bgi")]
            Error::Index(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}

#[cfg(feature = "bgi")]
impl From<rusqlite::Error> for Error {
    fn from(e: rusqlite::Error) -> Self {
        Error::Index(e)
    }
}

pub(crate) fn format_err<T>(msg: impl Into<String>) -> Result<T> {
    Err(Error::Format(msg.into()))
}
