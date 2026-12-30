// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

use crate::format::FormatKind;
use std::path::PathBuf;

/// The error type for reading and writing files with molio.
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
    #[error("{0}")]
    Io(#[from] std::io::Error),
    #[error("generic error: {0}")]
    Generic(String),
    #[error("{format} format: not enough lines (expected {expected}, got {got})")]
    UnexpectedEof {
        format: String,
        expected: usize,
        got: usize,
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
    #[error("missing or unexpected atom symbol")]
    UnexpectedSymbol,
    #[error("failed to parse float: {0}")]
    ParseFloat(#[from] std::num::ParseFloatError),
    #[error("failed to parse integer: {0}")]
    ParseInt(#[from] std::num::ParseIntError),
    #[error("missing token")]
    MissingToken,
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
    #[error("{expected_record_type} record '{actual_record_type}': {reason}")]
    InvalidRecord {
        expected_record_type: String,
        actual_record_type: String,
        reason: String,
    },
    /// Reading a `NetCDF` file failed. Holds the message of the
    /// [`netcdf3::ReadError`].
    #[cfg(feature = "amber")]
    #[error("netcdf read error: {0}")]
    NetcdfRead(String),
    /// A `NetCDF` data set is invalid. Holds the message of the
    /// [`netcdf3::error::InvalidDataSet`].
    #[cfg(feature = "amber")]
    #[error("invalid netcdf data set: {0}")]
    NetcdfDataSet(String),
    /// Writing a `NetCDF` file failed. Holds the debug representation of the
    /// [`netcdf3::WriteError`], which has no other message.
    #[cfg(feature = "amber")]
    #[error("netcdf write error: {0}")]
    NetcdfWrite(String),
}

// `netcdf3::ReadError` and `InvalidDataSet` contain `Rc`s, so they are neither
// `Send` nor `Sync`. Storing them would make `Error` lose both, so only their
// message is kept. This also keeps the types of `netcdf3` out of the public
// API, which is why `WriteError` is stored the same way.
#[cfg(feature = "amber")]
impl From<netcdf3::ReadError> for Error {
    fn from(err: netcdf3::ReadError) -> Self {
        Self::NetcdfRead(err.to_string())
    }
}

#[cfg(feature = "amber")]
impl From<netcdf3::error::InvalidDataSet> for Error {
    fn from(err: netcdf3::error::InvalidDataSet) -> Self {
        Self::NetcdfDataSet(err.to_string())
    }
}

#[cfg(feature = "amber")]
impl From<netcdf3::WriteError> for Error {
    fn from(err: netcdf3::WriteError) -> Self {
        Self::NetcdfWrite(format!("{err:?}"))
    }
}

/// A [`Result`](std::result::Result) whose error type defaults to [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn error_is_send_and_sync() {
        fn assert_send_sync<T: std::error::Error + Send + Sync + 'static>() {}
        assert_send_sync::<Error>();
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

        let error = Error::from(netcdf_error);
        assert_eq!(error.to_string(), format!("netcdf read error: {message}"));
        assert!(std::error::Error::source(&error).is_none());
    }

    #[cfg(feature = "amber")]
    #[test]
    fn netcdf_data_set_error_keeps_message() {
        let mut data_set = netcdf3::DataSet::new();
        data_set.add_fixed_dim("atom", 1).unwrap();
        let netcdf_error = data_set.add_fixed_dim("atom", 1).unwrap_err();
        let message = netcdf_error.to_string();

        let error = Error::from(netcdf_error);
        assert_eq!(
            error.to_string(),
            format!("invalid netcdf data set: {message}")
        );
        assert!(std::error::Error::source(&error).is_none());
    }

    #[cfg(feature = "amber")]
    #[test]
    fn netcdf_write_error_keeps_message() {
        let netcdf_error = netcdf3::WriteError::VariableNotDefined("coordinates".to_string());

        let error = Error::from(netcdf_error);
        assert_eq!(
            error.to_string(),
            "netcdf write error: VariableNotDefined(\"coordinates\")"
        );
        assert!(std::error::Error::source(&error).is_none());
    }
}
