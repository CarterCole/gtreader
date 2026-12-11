use std::io;

/// Errors returned by this crate.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// An I/O error, including decompression and BCF decoding errors.
    #[error("{context}: {source}")]
    Io {
        /// What was being done (usually names the file).
        context: String,
        /// The underlying error.
        #[source]
        source: io::Error,
    },
    /// The header is malformed.
    #[error("bad header: {0}")]
    Header(String),
    /// A record line is malformed.
    #[error("bad record: {0}")]
    Record(String),
    /// A region string could not be parsed.
    #[error("bad region '{region}': {reason}")]
    Region {
        /// The input string.
        region: String,
        /// Why it was rejected.
        reason: String,
    },
    /// The input uses something this crate does not read (uncompressed BCF, polyploid GT, ...).
    #[error("unsupported input: {0}")]
    Unsupported(String),
}

impl From<io::Error> for Error {
    fn from(source: io::Error) -> Self {
        Error::Io { context: "I/O error".into(), source }
    }
}

/// `Result` with this crate's [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

pub(crate) trait IoContext<T> {
    fn ctx(self, what: impl FnOnce() -> String) -> Result<T>;
}

impl<T> IoContext<T> for io::Result<T> {
    fn ctx(self, what: impl FnOnce() -> String) -> Result<T> {
        self.map_err(|source| Error::Io { context: what(), source })
    }
}
