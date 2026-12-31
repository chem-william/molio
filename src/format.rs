// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

// Some of the shared code is only used by some of the formats, and the enum sizes
// depend on which formats are enabled. Builds with all features still get these lints.
#![cfg_attr(
    not(all(
        feature = "xyz",
        feature = "pdb",
        feature = "sdf",
        feature = "smi",
        feature = "amber",
        feature = "tng",
        feature = "ase"
    )),
    allow(dead_code, unused_variables, clippy::large_enum_variant)
)]

use crate::error::{Error, FormatError, FormatResult, Result};
#[cfg(feature = "amber")]
use crate::formats::amber::{AMBERTrajFormat, Convention, FileMode};
#[cfg(feature = "ase")]
use crate::formats::ase_traj::ASETrajFormat;
#[cfg(feature = "pdb")]
use crate::formats::pdb::PDBFormat;
#[cfg(feature = "sdf")]
use crate::formats::sdf::SDFFormat;
#[cfg(feature = "smi")]
use crate::formats::smi::SMIFormat;
#[cfg(feature = "tng")]
use crate::formats::tng::TNGFormat;
#[cfg(feature = "xyz")]
use crate::formats::xyz::XYZFormat;
use crate::frame::Frame;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Supported trajectory file formats.
///
/// `FormatKind` is only responsible for format selection and guessing. The
/// actual format machinery lives in `FormatReader` and `FormatWriter`.
///
/// The variants depend on which cargo features are enabled, and new formats can be
/// added in minor releases, so `FormatKind` is non-exhaustive.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum FormatKind {
    /// XYZ file format, with the properties of extended XYZ. A string value
    /// with both a single and a double quote can not be written, see the
    /// [format specific notes](crate#format-specific-notes).
    #[cfg(feature = "xyz")]
    Xyz,
    /// PDB file format.
    #[cfg(feature = "pdb")]
    Pdb,
    /// SMILES file format.
    #[cfg(feature = "smi")]
    Smi,
    /// SDF file format, with V2000 records of at most 999 atoms and 999 bonds.
    /// V3000 records are not supported.
    #[cfg(feature = "sdf")]
    Sdf,
    /// AMBER `NetCDF` binary format.
    #[cfg(feature = "amber")]
    Amber,
    /// AMBER `NetCDF` restart format.
    #[cfg(feature = "amber")]
    AmberRestart,
    /// Trajectory Next Generation binary format.
    #[cfg(feature = "tng")]
    Tng,
    /// Atomic Simulation Environment (ASE) trajectory binary format.
    #[cfg(feature = "ase")]
    AseTraj,
}

impl FormatKind {
    /// The name of the format, for error messages.
    pub(crate) fn name(self) -> &'static str {
        match self {
            #[cfg(feature = "xyz")]
            Self::Xyz => "XYZ",
            #[cfg(feature = "pdb")]
            Self::Pdb => "PDB",
            #[cfg(feature = "smi")]
            Self::Smi => "SMILES",
            #[cfg(feature = "sdf")]
            Self::Sdf => "SDF",
            #[cfg(feature = "amber")]
            Self::Amber => "AMBER",
            #[cfg(feature = "amber")]
            Self::AmberRestart => "AMBER restart",
            #[cfg(feature = "tng")]
            Self::Tng => "TNG",
            #[cfg(feature = "ase")]
            Self::AseTraj => "ASE trajectory",
        }
    }

    /// Guess a format from a file extension.
    ///
    #[cfg_attr(feature = "xyz", doc = "```")]
    #[cfg_attr(not(feature = "xyz"), doc = "```ignore")]
    /// use molio::FormatKind;
    ///
    /// assert_eq!(FormatKind::from_path("water.XYZ")?, FormatKind::Xyz);
    /// assert!(FormatKind::from_path("water.txt").is_err());
    /// # Ok::<(), molio::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`Error::UnknownExtension`] if the extension is unknown, or
    /// [`Error::FeatureDisabled`] if it is the extension of a format whose
    /// cargo feature is not enabled.
    pub fn from_path(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let unknown = || Error::UnknownExtension { path: path.clone() };
        let ext = path
            .extension()
            .and_then(|value| value.to_str())
            .ok_or_else(unknown)?;

        match ext.to_ascii_lowercase().as_str() {
            #[cfg(feature = "xyz")]
            "xyz" => Ok(Self::Xyz),
            #[cfg(feature = "pdb")]
            "pdb" => Ok(Self::Pdb),
            #[cfg(feature = "smi")]
            "smi" => Ok(Self::Smi),
            #[cfg(feature = "sdf")]
            "sdf" => Ok(Self::Sdf),
            #[cfg(feature = "amber")]
            "ncrst" => Ok(Self::AmberRestart),
            #[cfg(feature = "amber")]
            "nc" => Ok(Self::Amber),
            #[cfg(feature = "tng")]
            "tng" => Ok(Self::Tng),
            #[cfg(feature = "ase")]
            "traj" => Ok(Self::AseTraj),
            // the extensions of the enabled formats matched above
            extension => Err(
                match FEATURES.iter().find(|(known, _)| *known == extension) {
                    Some(&(_, feature)) => Error::FeatureDisabled { path, feature },
                    None => unknown(),
                },
            ),
        }
    }
}

/// The extensions of all formats, with the cargo feature that enables them.
const FEATURES: [(&str, &str); 8] = [
    ("xyz", "xyz"),
    ("pdb", "pdb"),
    ("smi", "smi"),
    ("sdf", "sdf"),
    ("ncrst", "amber"),
    ("nc", "amber"),
    ("tng", "tng"),
    ("traj", "ase"),
];

/// A file that keeps track of its position.
///
/// Asking a [`File`] for its position is a system call, and the text formats
/// ask for it after every frame to index them.
pub(crate) struct TrackedFile {
    file: File,
    position: u64,
}

impl Read for TrackedFile {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let count = self.file.read(buf)?;
        self.position += count as u64;
        Ok(count)
    }
}

impl Seek for TrackedFile {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.position = self.file.seek(pos)?;
        Ok(self.position)
    }

    fn stream_position(&mut self) -> io::Result<u64> {
        Ok(self.position)
    }
}

/// The buffered file that the text formats read from.
pub(crate) type TextFile = BufReader<TrackedFile>;

/// Low-level codec trait for text-based formats.
///
/// Text formats implement this trait with the minimal hooks needed to
/// parse/write individual frames. `TextReader` and `TextWriter` handle
/// frame indexing, seeking, and buffered I/O on top of this.
pub(crate) trait Codec {
    /// Reads the next [`Frame`] from `reader`.
    ///
    /// # Errors
    /// Returns an error if reading or parsing the frame fails.
    fn read_next(&mut self, reader: &mut TextFile) -> FormatResult<Frame>;

    /// Advances past the current frame, returning the byte offset of the next
    /// frame start. Returns `None` at end-of-file.
    ///
    /// # Errors
    ///
    /// Returns an error if an I/O or parsing error occurs.
    fn forward(&mut self, reader: &mut TextFile) -> FormatResult<Option<u64>>;

    /// Writes the next [`Frame`] to `writer`.
    ///
    /// # Errors
    ///
    /// Returns an error if writing fails.
    fn write_next(&mut self, writer: &mut BufWriter<File>, frame: &Frame) -> FormatResult<()>;

    /// Finalizes the file output, performing any necessary cleanup.
    ///
    /// # Errors
    ///
    /// Returns an error if finalization fails.
    fn finalize(&self, _writer: &mut BufWriter<File>) -> FormatResult<()> {
        Ok(())
    }
}

/// Text-format reader with frame indexing via byte offset scanning.
/// Generic over the codec type — each text format implements [`Codec`].
pub(crate) struct TextReader<C: Codec> {
    codec: C,
    reader: TextFile,
    frame_positions: Vec<u64>,
}

impl<C: Codec> TextReader<C> {
    /// Opens the file at `path` and finds where its frames start.
    ///
    /// This is the one function of the formats that returns an [`Error`], as
    /// only it knows which frame is the invalid one in the file.
    pub(crate) fn open(path: &Path, kind: FormatKind, mut codec: C) -> Result<Self> {
        let io = |error: io::Error| FormatError::from(error).decode(path, kind, None);
        let file = TrackedFile {
            file: File::open(path).map_err(io)?,
            position: 0,
        };
        let mut reader = BufReader::with_capacity(64 * 1024, file);

        let mut frame_positions = vec![0];
        loop {
            // the frame that `forward` goes over
            let frame = frame_positions.len() - 1;
            match codec.forward(&mut reader) {
                Ok(Some(position)) => frame_positions.push(position),
                Ok(None) => break,
                Err(error) => return Err(error.decode(path, kind, Some(frame))),
            }
        }
        reader.rewind().map_err(io)?;

        Ok(Self {
            codec,
            reader,
            frame_positions,
        })
    }

    pub(crate) fn read(&mut self) -> FormatResult<Frame> {
        self.codec.read_next(&mut self.reader)
    }

    pub(crate) fn read_at(&mut self, index: usize) -> FormatResult<Frame> {
        let position = *self
            .frame_positions
            .get(index)
            .ok_or_else(|| FormatError::Message("frame index out of bounds".to_string()))?;
        // A relative seek keeps the buffer when the frame starts inside of it.
        let current = self.reader.stream_position()?;
        self.reader
            .seek_relative(position.cast_signed() - current.cast_signed())?;
        self.codec.read_next(&mut self.reader)
    }

    pub(crate) fn len(&self) -> FormatResult<usize> {
        Ok(self.frame_positions.len().saturating_sub(1))
    }
}

/// Text-format writer. Generic over the codec type.
pub(crate) struct TextWriter<C: Codec> {
    codec: C,
    writer: BufWriter<File>,
}

impl<C: Codec> TextWriter<C> {
    pub(crate) fn create(path: &Path, codec: C) -> FormatResult<Self> {
        Ok(Self {
            codec,
            writer: BufWriter::new(File::create(path)?),
        })
    }

    pub(crate) fn write(&mut self, frame: &Frame) -> FormatResult<()> {
        self.codec.write_next(&mut self.writer, frame)?;
        self.writer.flush()?;
        Ok(())
    }

    pub(crate) fn finish(&mut self) -> FormatResult<()> {
        self.codec.finalize(&mut self.writer)?;
        self.writer.flush()?;
        Ok(())
    }
}

// Dispatches a method call across all variants of a format enum.
macro_rules! format_dispatch {
    ($self:expr, $method:ident $(, $arg:expr)*) => {
        match $self {
            #[cfg(feature = "xyz")]
            Self::Xyz(inner) => inner.$method($($arg),*),
            #[cfg(feature = "pdb")]
            Self::Pdb(inner) => inner.$method($($arg),*),
            #[cfg(feature = "smi")]
            Self::Smi(inner) => inner.$method($($arg),*),
            #[cfg(feature = "sdf")]
            Self::Sdf(inner) => inner.$method($($arg),*),
            #[cfg(feature = "amber")]
            Self::Amber(inner) => inner.$method($($arg),*),
            #[cfg(feature = "tng")]
            Self::Tng(inner) => inner.$method($($arg),*),
            #[cfg(feature = "ase")]
            Self::AseTraj(inner) => inner.$method($($arg),*),
            // References to empty enums still need an arm.
            #[cfg(not(any(
                feature = "xyz",
                feature = "pdb",
                feature = "sdf",
                feature = "smi",
                feature = "amber",
                feature = "tng",
                feature = "ase"
            )))]
            _ => unreachable!("no formats are enabled"),
        }
    };
}

/// Format reader — one variant per supported format.
/// Text formats are wrapped in [`TextReader`], binary formats appear directly.
pub(crate) enum FormatReader {
    #[cfg(feature = "xyz")]
    Xyz(TextReader<XYZFormat>),
    #[cfg(feature = "pdb")]
    Pdb(TextReader<PDBFormat>),
    #[cfg(feature = "smi")]
    Smi(TextReader<SMIFormat>),
    #[cfg(feature = "sdf")]
    Sdf(TextReader<SDFFormat>),
    #[cfg(feature = "amber")]
    Amber(AMBERTrajFormat),
    #[cfg(feature = "tng")]
    Tng(TNGFormat),
    #[cfg(feature = "ase")]
    AseTraj(ASETrajFormat),
}

impl FormatReader {
    pub(crate) fn open(path: &Path, kind: FormatKind) -> Result<Self> {
        let invalid = |error: FormatError| error.decode(path, kind, None);
        match kind {
            #[cfg(feature = "xyz")]
            FormatKind::Xyz => Ok(Self::Xyz(TextReader::open(path, kind, XYZFormat)?)),
            #[cfg(feature = "pdb")]
            FormatKind::Pdb => Ok(Self::Pdb(TextReader::open(
                path,
                kind,
                PDBFormat::default(),
            )?)),
            #[cfg(feature = "smi")]
            FormatKind::Smi => Ok(Self::Smi(TextReader::open(path, kind, SMIFormat)?)),
            #[cfg(feature = "sdf")]
            FormatKind::Sdf => Ok(Self::Sdf(TextReader::open(path, kind, SDFFormat)?)),
            #[cfg(feature = "amber")]
            FormatKind::Amber => AMBERTrajFormat::open(path, FileMode::Read, Convention::Amber)
                .map(Self::Amber)
                .map_err(invalid),
            #[cfg(feature = "amber")]
            FormatKind::AmberRestart => {
                AMBERTrajFormat::open(path, FileMode::Read, Convention::Restart)
                    .map(Self::Amber)
                    .map_err(invalid)
            }
            #[cfg(feature = "tng")]
            FormatKind::Tng => TNGFormat::open(path).map(Self::Tng).map_err(invalid),
            #[cfg(feature = "ase")]
            FormatKind::AseTraj => ASETrajFormat::open(path)
                .map(Self::AseTraj)
                .map_err(invalid),
        }
    }

    pub(crate) fn read(&mut self) -> FormatResult<Frame> {
        format_dispatch!(self, read)
    }

    pub(crate) fn read_at(&mut self, index: usize) -> FormatResult<Frame> {
        format_dispatch!(self, read_at, index)
    }

    pub(crate) fn len(&self) -> FormatResult<usize> {
        format_dispatch!(self, len)
    }
}

/// Format writer — one variant per supported format.
/// Text formats are wrapped in [`TextWriter`], binary formats appear directly.
pub(crate) enum FormatWriter {
    #[cfg(feature = "xyz")]
    Xyz(TextWriter<XYZFormat>),
    #[cfg(feature = "pdb")]
    Pdb(TextWriter<PDBFormat>),
    #[cfg(feature = "smi")]
    Smi(TextWriter<SMIFormat>),
    #[cfg(feature = "sdf")]
    Sdf(TextWriter<SDFFormat>),
    #[cfg(feature = "amber")]
    Amber(AMBERTrajFormat),
    #[cfg(feature = "tng")]
    Tng(TNGFormat),
    #[cfg(feature = "ase")]
    AseTraj(ASETrajFormat),
}

fn unsupported(format: FormatKind, operation: &'static str) -> Error {
    Error::UnsupportedOperation { format, operation }
}

impl FormatWriter {
    pub(crate) fn open(path: &Path, kind: FormatKind) -> Result<Self> {
        match kind {
            #[cfg(feature = "xyz")]
            FormatKind::Xyz => Err(unsupported(kind, "appending")),
            #[cfg(feature = "pdb")]
            FormatKind::Pdb => Err(unsupported(kind, "appending")),
            #[cfg(feature = "smi")]
            FormatKind::Smi => Err(unsupported(kind, "appending")),
            #[cfg(feature = "sdf")]
            FormatKind::Sdf => Err(unsupported(kind, "appending")),
            #[cfg(feature = "amber")]
            FormatKind::AmberRestart => Err(unsupported(kind, "appending")),
            #[cfg(feature = "tng")]
            FormatKind::Tng => Err(unsupported(kind, "appending")),
            #[cfg(feature = "ase")]
            FormatKind::AseTraj => Err(unsupported(kind, "appending")),
            #[cfg(feature = "amber")]
            FormatKind::Amber => {
                AMBERTrajFormat::open(path, FileMode::Append, Convention::Amber)
                    .map(Self::Amber)
                    // an existing file is read first, to append to its frames
                    .map_err(|error| error.decode(path, kind, None))
            }
        }
    }

    pub(crate) fn create(path: &Path, kind: FormatKind) -> Result<Self> {
        let invalid = |error: FormatError| error.encode(path, kind, None);
        match kind {
            #[cfg(feature = "xyz")]
            FormatKind::Xyz => TextWriter::create(path, XYZFormat)
                .map(Self::Xyz)
                .map_err(invalid),
            #[cfg(feature = "pdb")]
            FormatKind::Pdb => TextWriter::create(path, PDBFormat::default())
                .map(Self::Pdb)
                .map_err(invalid),
            #[cfg(feature = "smi")]
            FormatKind::Smi => TextWriter::create(path, SMIFormat)
                .map(Self::Smi)
                .map_err(invalid),
            #[cfg(feature = "sdf")]
            FormatKind::Sdf => TextWriter::create(path, SDFFormat)
                .map(Self::Sdf)
                .map_err(invalid),
            #[cfg(feature = "amber")]
            FormatKind::Amber => AMBERTrajFormat::create(path)
                .map(Self::Amber)
                .map_err(invalid),
            #[cfg(feature = "amber")]
            FormatKind::AmberRestart => Err(unsupported(kind, "writing")),
            #[cfg(feature = "tng")]
            FormatKind::Tng => TNGFormat::create(path).map(Self::Tng).map_err(invalid),
            #[cfg(feature = "ase")]
            FormatKind::AseTraj => ASETrajFormat::create(path)
                .map(Self::AseTraj)
                .map_err(invalid),
        }
    }

    pub(crate) fn write(&mut self, frame: &Frame) -> FormatResult<()> {
        format_dispatch!(self, write, frame)
    }

    pub(crate) fn finish(&mut self) -> FormatResult<()> {
        format_dispatch!(self, finish)
    }
}
