// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

/// The error type for reading and writing files with molio.
#[derive(thiserror::Error, Debug)]
#[non_exhaustive]
pub enum Error {
    #[error("unsupported file format: `{0}`")]
    UnsupportedFileFormat(String),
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
    #[error("unknown format: {0}")]
    UnknownFormat(String),
    #[error("missing or unexpected atom symbol")]
    UnexpectedSymbol,
    #[error("failed to parse float: {0}")]
    ParseFloat(#[from] std::num::ParseFloatError),
    #[error("failed to parse integer: {0}")]
    ParseInt(#[from] std::num::ParseIntError),
    #[error("missing token")]
    MissingToken,
    #[error("{expected_record_type} record '{actual_record_type}': {reason}")]
    InvalidRecord {
        expected_record_type: String,
        actual_record_type: String,
        reason: String,
    },
    #[cfg(feature = "amber")]
    #[error("netcdf read error: {0}")]
    NetcdfRead(#[from] netcdf3::ReadError),
    #[cfg(feature = "amber")]
    #[error("invalid netcdf data set: {0}")]
    NetcdfDataSet(#[from] netcdf3::error::InvalidDataSet),
    #[cfg(feature = "amber")]
    #[error("netcdf write error: {0:?}")]
    NetcdfWrite(netcdf3::WriteError),
}

#[cfg(feature = "amber")]
impl From<netcdf3::WriteError> for Error {
    fn from(err: netcdf3::WriteError) -> Self {
        Self::NetcdfWrite(err)
    }
}

/// A [`Result`](std::result::Result) whose error type defaults to [`Error`].
pub type Result<T, E = Error> = std::result::Result<T, E>;
