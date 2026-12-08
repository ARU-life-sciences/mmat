use std::path::PathBuf;

/// Everything that can go wrong in mmat, with the file or value at fault.
/// More kinds may come, so a `match` needs a `_` arm.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// An operating-system error on a file.
    #[error("{}: {source}", path.display())]
    Io {
        /// The file.
        path: PathBuf,
        /// What the system said.
        #[source]
        source: std::io::Error,
    },

    /// A sequence file that could not be read or parsed.
    #[error("reading {}: {source:#}", path.display())]
    Input {
        /// The file.
        path: PathBuf,
        /// What the reader said.
        source: anyhow::Error,
    },

    /// Text that should be in a known format (PAF, BLAST tabular, a CIGAR)
    /// but is not; `what` says which and where.
    #[error("{what}: {msg}")]
    Format {
        /// What was being read, and where.
        what: String,
        /// What is wrong with it.
        msg: String,
    },

    /// An argument or combination of options that cannot work.
    #[error("{0}")]
    Invalid(String),

    /// Writing output failed.
    #[error("writing output: {0}")]
    Write(
        /// What the system said.
        #[source]
        std::io::Error,
    ),
}

/// `Result` with mmat's [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;

impl Error {
    #[allow(dead_code)] // for the index files of stage 5
    pub(crate) fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Error {
        Error::Io { path: path.into(), source }
    }

    pub(crate) fn format(what: impl Into<String>, msg: impl Into<String>) -> Error {
        Error::Format { what: what.into(), msg: msg.into() }
    }

    pub(crate) fn invalid(msg: impl Into<String>) -> Error {
        Error::Invalid(msg.into())
    }
}

impl From<std::io::Error> for Error {
    /// An I/O error with no file named is an error writing output.
    fn from(e: std::io::Error) -> Error {
        Error::Write(e)
    }
}
