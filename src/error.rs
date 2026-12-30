// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

use crate::format::FormatKind;
use std::path::{Path, PathBuf};

/// The error type for reading and writing files with molio.
///
/// More variants can be added, so a `match` on an error needs an arm for the
/// other variants:
///
#[cfg_attr(feature = "xyz", doc = "```")]
#[cfg_attr(not(feature = "xyz"), doc = "```ignore")]
/// use molio::{Error, TrajectoryReader};
///
/// let mut reader = TrajectoryReader::open("./src/tests-data/xyz/bad_extended.xyz")?;
/// match reader.read() {
///     Err(Error::Decode { frame, message, .. }) => {
///         assert_eq!(frame, Some(0));
///         assert_eq!(message, "missing value for the atomic property 'bad'");
///     }
///     other => panic!("expected an invalid frame, got {other:?}"),
/// }
/// # Ok::<(), molio::Error>(())
/// ```
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum Error {
    /// The format does not support an operation: `"writing"` or
    /// `"appending"`.
    #[error("the {} format does not support {operation}", format.name())]
    UnsupportedOperation {
        format: FormatKind,
        operation: &'static str,
    },
    #[error("`{}`: {error}", path.display())]
    Io {
        path: PathBuf,
        error: std::io::Error,
    },
    /// The content of the file at `path` is not valid for its format.
    ///
    /// `frame` is the index of the frame with the invalid content. It is
    /// `None` if the file as a whole is invalid, which is found when it is
    /// opened.
    #[error(
        "can not read {}`{}` as {}: {message}",
        frame_of(*frame),
        path.display(),
        format.name()
    )]
    Decode {
        path: PathBuf,
        format: FormatKind,
        frame: Option<usize>,
        message: String,
    },
    /// A frame can not be written to the file at `path`, because the format
    /// can not store it: for example a value that is too large for the
    /// columns of a PDB file.
    ///
    /// `frame` is the index that the frame would have in the file. It is
    /// `None` if creating or finishing the file is what failed.
    #[error(
        "can not write {}`{}` as {}: {message}",
        frame_to(*frame),
        path.display(),
        format.name()
    )]
    Encode {
        path: PathBuf,
        format: FormatKind,
        frame: Option<usize>,
        message: String,
    },
    /// The format of the file at `path` could not be guessed from its
    /// extension.
    #[error("can not guess the format of `{}` from its extension", path.display())]
    UnknownExtension { path: PathBuf },
    /// The extension of the file at `path` is the one of a format that molio
    /// was built without. Enabling the cargo feature `feature` adds the
    /// format.
    #[error(
        "can not guess the format of `{}`: its extension needs the `{feature}` feature of molio, which is not enabled",
        path.display()
    )]
    FeatureDisabled {
        path: PathBuf,
        feature: &'static str,
    },
    /// A frame index is past the end of a trajectory with `len` frames.
    #[error("frame index {index} is out of bounds for a trajectory with {len} frames")]
    FrameOutOfBounds { index: usize, len: usize },
    /// An atom index is past the end of a frame or a topology with `len`
    /// atoms.
    #[error("atom index {index} is out of bounds for {len} atoms")]
    AtomOutOfBounds { index: usize, len: usize },
    /// A change to a frame or a topology was refused, because it would not be
    /// valid afterwards: for example with a bond between an atom and itself,
    /// or with an atom in two residues.
    #[error("{message}")]
    InvalidTopology { message: String },
    /// Lengths, angles or a matrix do not describe a unit cell.
    #[error("invalid unit cell: {message}")]
    InvalidUnitCell { message: String },
}

/// The words for the frame in the message of [`Error::Decode`].
fn frame_of(frame: Option<usize>) -> String {
    frame.map_or_else(String::new, |frame| format!("frame {frame} of "))
}

/// The words for the frame in the message of [`Error::Encode`].
fn frame_to(frame: Option<usize>) -> String {
    frame.map_or_else(String::new, |frame| format!("frame {frame} to "))
}

/// A [`Result`](std::result::Result) whose error type defaults to [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;

/// The error of a format.
///
/// A format does not know which file it reads or writes, nor at which frame it
/// is. [`TrajectoryReader`](crate::TrajectoryReader) and
/// [`TrajectoryWriter`](crate::TrajectoryWriter) do, and turn this error into
/// an [`Error`] with [`Self::decode`] and [`Self::encode`].
#[derive(Debug)]
pub(crate) enum FormatError {
    Io(std::io::Error),
    /// What is wrong with the content of the file, or why the frame can not be
    /// written.
    Message(String),
    /// The format does not support this operation.
    // only the formats that can not write use this
    #[cfg_attr(not(any(feature = "tng", feature = "ase")), allow(dead_code))]
    Unsupported(&'static str),
}

impl std::fmt::Display for FormatError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io(error) => error.fmt(f),
            Self::Message(message) => f.write_str(message),
            Self::Unsupported(operation) => write!(f, "{operation} is not supported"),
        }
    }
}

/// A [`Result`](std::result::Result) with the error of a format.
pub(crate) type FormatResult<T> = std::result::Result<T, FormatError>;

impl FormatError {
    /// Turns the error of a format that was reading the file at `path` into
    /// an [`Error`]. `frame` is the index of the frame that it was reading, if
    /// any.
    pub(crate) fn decode(self, path: &Path, format: FormatKind, frame: Option<usize>) -> Error {
        match self {
            Self::Io(error) => Error::Io {
                path: path.to_path_buf(),
                error,
            },
            Self::Message(message) => Error::Decode {
                path: path.to_path_buf(),
                format,
                frame,
                message,
            },
            Self::Unsupported(operation) => Error::UnsupportedOperation { format, operation },
        }
    }

    /// Turns the error of a format that was writing the file at `path` into
    /// an [`Error`]. `frame` is the index of the frame that it was writing, if
    /// any.
    pub(crate) fn encode(self, path: &Path, format: FormatKind, frame: Option<usize>) -> Error {
        match self {
            Self::Io(error) => Error::Io {
                path: path.to_path_buf(),
                error,
            },
            Self::Message(message) => Error::Encode {
                path: path.to_path_buf(),
                format,
                frame,
                message,
            },
            Self::Unsupported(operation) => Error::UnsupportedOperation { format, operation },
        }
    }
}

impl From<std::io::Error> for FormatError {
    fn from(error: std::io::Error) -> Self {
        Self::Io(error)
    }
}

impl From<std::num::ParseFloatError> for FormatError {
    fn from(error: std::num::ParseFloatError) -> Self {
        Self::Message(format!("failed to parse float: {error}"))
    }
}

impl From<std::num::ParseIntError> for FormatError {
    fn from(error: std::num::ParseIntError) -> Self {
        Self::Message(format!("failed to parse integer: {error}"))
    }
}

/// The formats build frames with the public API, whose errors are then about
/// the content of the file.
impl From<Error> for FormatError {
    fn from(error: Error) -> Self {
        Self::Message(error.to_string())
    }
}

// The errors of `netcdf3` only keep the kind of an I/O error.

#[cfg(feature = "amber")]
impl From<netcdf3::ReadError> for FormatError {
    fn from(error: netcdf3::ReadError) -> Self {
        match error {
            netcdf3::ReadError::IOErrorKind(kind) => Self::Io(kind.into()),
            error => Self::Message(format!("netcdf read error: {error}")),
        }
    }
}

#[cfg(feature = "amber")]
impl From<netcdf3::error::InvalidDataSet> for FormatError {
    fn from(error: netcdf3::error::InvalidDataSet) -> Self {
        Self::Message(format!("invalid netcdf data set: {error}"))
    }
}

#[cfg(feature = "amber")]
impl From<netcdf3::WriteError> for FormatError {
    fn from(error: netcdf3::WriteError) -> Self {
        match error {
            netcdf3::WriteError::IOErrorKind(kind) => Self::Io(kind.into()),
            // `WriteError` has no other message than its debug representation
            error => Self::Message(format!("netcdf write error: {error:?}")),
        }
    }
}

#[cfg(test)]
impl Error {
    /// The message of an [`Error::Decode`] or an [`Error::Encode`], without
    /// the path of the file, which is a temporary one in most tests.
    // only the tests of the formats use this
    #[allow(dead_code)]
    pub(crate) fn message(&self) -> &str {
        match self {
            Self::Decode { message, .. } | Self::Encode { message, .. } => message,
            other => panic!("expected an error with a message, got {other:?}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn error_is_send_and_sync() {
        fn assert_send_sync<T: std::error::Error + Send + Sync + 'static>() {}
        assert_send_sync::<Error>();
    }

    #[cfg(feature = "xyz")]
    #[test]
    fn io_errors_get_the_file() {
        let error = || FormatError::from(std::io::Error::from(std::io::ErrorKind::NotFound));
        for error in [
            error().decode(Path::new("water.xyz"), FormatKind::Xyz, None),
            error().encode(Path::new("water.xyz"), FormatKind::Xyz, Some(2)),
        ] {
            assert!(matches!(
                &error,
                Error::Io { path, error }
                    if path == Path::new("water.xyz") && error.kind() == std::io::ErrorKind::NotFound
            ));
            assert_eq!(error.to_string(), "`water.xyz`: entity not found");
            // the message has the I/O error, so it is not also the source
            assert!(std::error::Error::source(&error).is_none());
        }
    }

    #[cfg(feature = "xyz")]
    #[test]
    fn format_errors_get_the_file_and_the_frame() {
        let path = Path::new("water.xyz");
        let message = || FormatError::Message("missing atom".to_string());

        let error = message().decode(path, FormatKind::Xyz, Some(2));
        assert!(matches!(
            &error,
            Error::Decode { path, format: FormatKind::Xyz, frame: Some(2), message }
                if path == Path::new("water.xyz") && message == "missing atom"
        ));
        assert_eq!(
            error.to_string(),
            "can not read frame 2 of `water.xyz` as XYZ: missing atom"
        );
        assert_eq!(
            message().decode(path, FormatKind::Xyz, None).to_string(),
            "can not read `water.xyz` as XYZ: missing atom"
        );

        let error = message().encode(path, FormatKind::Xyz, Some(0));
        assert!(matches!(error, Error::Encode { frame: Some(0), .. }));
        assert_eq!(
            error.to_string(),
            "can not write frame 0 to `water.xyz` as XYZ: missing atom"
        );
        assert_eq!(
            message().encode(path, FormatKind::Xyz, None).to_string(),
            "can not write `water.xyz` as XYZ: missing atom"
        );

        let error = FormatError::Unsupported("writing").encode(path, FormatKind::Xyz, None);
        assert_eq!(error.to_string(), "the XYZ format does not support writing");
    }

    #[test]
    fn public_errors_become_messages() {
        let error = FormatError::from(Error::AtomOutOfBounds { index: 3, len: 2 });
        assert_eq!(
            error.to_string(),
            "atom index 3 is out of bounds for 2 atoms"
        );
        assert!(matches!(error, FormatError::Message(_)));
    }

    #[cfg(feature = "amber")]
    #[test]
    fn netcdf_read_error_keeps_message() {
        let file = tempfile::Builder::new().suffix(".nc").tempfile().unwrap();
        std::fs::write(file.path(), "not a netcdf file").unwrap();
        let Err(netcdf_error) = netcdf3::FileReader::open(file.path()) else {
            panic!("a text file should not open as NetCDF");
        };
        let message = netcdf_error.to_string();

        let error = FormatError::from(netcdf_error);
        assert!(matches!(error, FormatError::Message(_)));
        assert_eq!(error.to_string(), format!("netcdf read error: {message}"));
    }

    #[cfg(feature = "amber")]
    #[test]
    fn netcdf_data_set_error_keeps_message() {
        let mut data_set = netcdf3::DataSet::new();
        data_set.add_fixed_dim("atom", 1).unwrap();
        let netcdf_error = data_set.add_fixed_dim("atom", 1).unwrap_err();
        let message = netcdf_error.to_string();

        let error = FormatError::from(netcdf_error);
        assert!(matches!(error, FormatError::Message(_)));
        assert_eq!(
            error.to_string(),
            format!("invalid netcdf data set: {message}")
        );
    }

    #[cfg(feature = "amber")]
    #[test]
    fn netcdf_write_error_keeps_message() {
        let netcdf_error = netcdf3::WriteError::VariableNotDefined("coordinates".to_string());

        let error = FormatError::from(netcdf_error);
        assert!(matches!(error, FormatError::Message(_)));
        assert_eq!(
            error.to_string(),
            "netcdf write error: VariableNotDefined(\"coordinates\")"
        );
    }

    #[cfg(feature = "amber")]
    #[test]
    fn netcdf_io_errors_are_io_errors() {
        let kind = std::io::ErrorKind::PermissionDenied;
        for error in [
            FormatError::from(netcdf3::ReadError::IOErrorKind(kind)),
            FormatError::from(netcdf3::WriteError::IOErrorKind(kind)),
        ] {
            assert!(matches!(error, FormatError::Io(error) if error.kind() == kind));
        }
    }
}
