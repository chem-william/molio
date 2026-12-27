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

use crate::error::{Error, Result};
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
use std::io::{BufReader, BufWriter, Seek, SeekFrom, Write};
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
    /// XYZ file format.
    #[cfg(feature = "xyz")]
    XYZ,
    /// PDB file format.
    #[cfg(feature = "pdb")]
    PDB,
    /// SMILES file format.
    #[cfg(feature = "smi")]
    SMI,
    /// SDF file format, with V2000 records of at most 999 atoms and 999 bonds.
    /// V3000 records are not supported.
    #[cfg(feature = "sdf")]
    SDF,
    /// AMBER `NetCDF` binary format.
    #[cfg(feature = "amber")]
    AMBER,
    /// AMBER `NetCDF` restart format.
    #[cfg(feature = "amber")]
    AMBERRestart,
    /// Trajectory Next Generation binary format.
    #[cfg(feature = "tng")]
    TNG,
    /// Atomic Simulation Environment (ASE) trajectory binary format.
    #[cfg(feature = "ase")]
    ASETraj,
    /// Automatically detect format from file extension.
    Guess,
}

impl FormatKind {
    /// Guess a format from a file extension.
    ///
    /// # Errors
    ///
    /// Returns an error if the extension is unknown.
    pub fn from_path(path: &Path) -> Result<Self> {
        let unknown = || Error::UnknownExtension(path.display().to_string());
        let ext = path
            .extension()
            .and_then(|value| value.to_str())
            .ok_or_else(unknown)?;

        match ext.to_ascii_lowercase().as_str() {
            #[cfg(feature = "xyz")]
            "xyz" => Ok(Self::XYZ),
            #[cfg(feature = "pdb")]
            "pdb" => Ok(Self::PDB),
            #[cfg(feature = "smi")]
            "smi" => Ok(Self::SMI),
            #[cfg(feature = "sdf")]
            "sdf" => Ok(Self::SDF),
            #[cfg(feature = "amber")]
            "ncrst" => Ok(Self::AMBERRestart),
            #[cfg(feature = "amber")]
            "nc" => Ok(Self::AMBER),
            #[cfg(feature = "tng")]
            "tng" => Ok(Self::TNG),
            #[cfg(feature = "ase")]
            "traj" => Ok(Self::ASETraj),
            _ => Err(unknown()),
        }
    }

    pub(crate) fn resolve(self, path: &Path) -> Result<Self> {
        if self == Self::Guess {
            Self::from_path(path)
        } else {
            Ok(self)
        }
    }
}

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
    fn read_next(&mut self, reader: &mut BufReader<File>) -> Result<Frame>;

    /// Advances past the current frame, returning the byte offset of the next
    /// frame start. Returns `None` at end-of-file.
    ///
    /// # Errors
    ///
    /// Returns an error if an I/O or parsing error occurs.
    fn forward(&self, reader: &mut BufReader<File>) -> Result<Option<u64>>;

    /// Writes the next [`Frame`] to `writer`.
    ///
    /// # Errors
    ///
    /// Returns an error if writing fails.
    fn write_next(&mut self, writer: &mut BufWriter<File>, frame: &Frame) -> Result<()>;

    /// Finalizes the file output, performing any necessary cleanup.
    ///
    /// # Errors
    ///
    /// Returns an error if finalization fails.
    fn finalize(&self, writer: &mut BufWriter<File>) -> Result<()>;
}

/// Text-format reader with frame indexing via byte offset scanning.
/// Generic over the codec type — each text format implements [`Codec`].
pub(crate) struct TextReader<C: Codec> {
    codec: C,
    reader: BufReader<File>,
    frame_positions: Vec<u64>,
}

impl<C: Codec> TextReader<C> {
    pub(crate) fn open(path: &Path, codec: C) -> Result<Self> {
        let mut reader = BufReader::with_capacity(64 * 1024, File::open(path)?);

        let mut frame_positions = vec![0];
        while let Some(pos) = codec.forward(&mut reader)? {
            frame_positions.push(pos);
        }
        reader.rewind()?;

        Ok(Self {
            codec,
            reader,
            frame_positions,
        })
    }

    pub(crate) fn read(&mut self) -> Result<Frame> {
        self.codec.read_next(&mut self.reader)
    }

    pub(crate) fn read_at(&mut self, index: usize) -> Result<Frame> {
        let position = *self
            .frame_positions
            .get(index)
            .ok_or_else(|| Error::Generic("frame index out of bounds".to_string()))?;
        self.reader.seek(SeekFrom::Start(position))?;
        self.codec.read_next(&mut self.reader)
    }

    pub(crate) fn len(&self) -> Result<usize> {
        Ok(self.frame_positions.len().saturating_sub(1))
    }
}

/// Text-format writer. Generic over the codec type.
pub(crate) struct TextWriter<C: Codec> {
    codec: C,
    writer: BufWriter<File>,
}

impl<C: Codec> TextWriter<C> {
    pub(crate) fn create(path: &Path, codec: C) -> Result<Self> {
        Ok(Self {
            codec,
            writer: BufWriter::new(File::create(path)?),
        })
    }

    pub(crate) fn write(&mut self, frame: &Frame) -> Result<()> {
        self.codec.write_next(&mut self.writer, frame)?;
        self.writer.flush()?;
        Ok(())
    }

    pub(crate) fn finish(&mut self) -> Result<()> {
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
        match kind {
            #[cfg(feature = "xyz")]
            FormatKind::XYZ => Ok(Self::Xyz(TextReader::open(path, XYZFormat)?)),
            #[cfg(feature = "pdb")]
            FormatKind::PDB => Ok(Self::Pdb(TextReader::open(path, PDBFormat::new())?)),
            #[cfg(feature = "smi")]
            FormatKind::SMI => Ok(Self::Smi(TextReader::open(path, SMIFormat::default())?)),
            #[cfg(feature = "sdf")]
            FormatKind::SDF => Ok(Self::Sdf(TextReader::open(path, SDFFormat)?)),
            #[cfg(feature = "amber")]
            FormatKind::AMBER => Ok(Self::Amber(AMBERTrajFormat::open(
                path,
                FileMode::Read,
                Convention::Amber,
            )?)),
            #[cfg(feature = "amber")]
            FormatKind::AMBERRestart => Ok(Self::Amber(AMBERTrajFormat::open(
                path,
                FileMode::Read,
                Convention::Restart,
            )?)),
            #[cfg(feature = "tng")]
            FormatKind::TNG => Ok(Self::Tng(TNGFormat::open(path)?)),
            #[cfg(feature = "ase")]
            FormatKind::ASETraj => Ok(Self::AseTraj(ASETrajFormat::open(path)?)),
            FormatKind::Guess => {
                unreachable!("Guess should be resolved before reaching FormatReader")
            }
        }
    }

    pub(crate) fn read(&mut self) -> Result<Frame> {
        format_dispatch!(self, read)
    }

    pub(crate) fn read_at(&mut self, index: usize) -> Result<Frame> {
        format_dispatch!(self, read_at, index)
    }

    pub(crate) fn len(&self) -> Result<usize> {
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

fn unsupported(kind: FormatKind, operation: &str) -> Error {
    Error::UnsupportedOperation {
        format: format!("{kind:?}"),
        operation: operation.to_string(),
    }
}

impl FormatWriter {
    pub(crate) fn open(path: &Path, kind: FormatKind) -> Result<Self> {
        match kind {
            #[cfg(feature = "xyz")]
            FormatKind::XYZ => Err(unsupported(kind, "appending")),
            #[cfg(feature = "pdb")]
            FormatKind::PDB => Err(unsupported(kind, "appending")),
            #[cfg(feature = "smi")]
            FormatKind::SMI => Err(unsupported(kind, "appending")),
            #[cfg(feature = "sdf")]
            FormatKind::SDF => Err(unsupported(kind, "appending")),
            #[cfg(feature = "amber")]
            FormatKind::AMBERRestart => Err(unsupported(kind, "appending")),
            #[cfg(feature = "tng")]
            FormatKind::TNG => Err(unsupported(kind, "appending")),
            #[cfg(feature = "ase")]
            FormatKind::ASETraj => Err(unsupported(kind, "appending")),
            #[cfg(feature = "amber")]
            FormatKind::AMBER => Ok(Self::Amber(AMBERTrajFormat::open(
                path,
                FileMode::Append,
                Convention::Amber,
            )?)),
            FormatKind::Guess => {
                unreachable!("Guess should be resolved before reaching FormatWriter")
            }
        }
    }
    pub(crate) fn create(path: &Path, kind: FormatKind) -> Result<Self> {
        match kind {
            #[cfg(feature = "xyz")]
            FormatKind::XYZ => Ok(Self::Xyz(TextWriter::create(path, XYZFormat)?)),
            #[cfg(feature = "pdb")]
            FormatKind::PDB => Ok(Self::Pdb(TextWriter::create(path, PDBFormat::new())?)),
            #[cfg(feature = "smi")]
            FormatKind::SMI => Ok(Self::Smi(TextWriter::create(path, SMIFormat::default())?)),
            #[cfg(feature = "sdf")]
            FormatKind::SDF => Ok(Self::Sdf(TextWriter::create(path, SDFFormat)?)),
            #[cfg(feature = "amber")]
            FormatKind::AMBER => Ok(Self::Amber(AMBERTrajFormat::create(path)?)),
            #[cfg(feature = "amber")]
            FormatKind::AMBERRestart => Err(unsupported(kind, "writing")),
            #[cfg(feature = "tng")]
            FormatKind::TNG => Ok(Self::Tng(TNGFormat::create(path)?)),
            #[cfg(feature = "ase")]
            FormatKind::ASETraj => Ok(Self::AseTraj(ASETrajFormat::create(path)?)),
            FormatKind::Guess => {
                unreachable!("Guess should be resolved before reaching FormatWriter")
            }
        }
    }

    pub(crate) fn write(&mut self, frame: &Frame) -> Result<()> {
        format_dispatch!(self, write, frame)
    }

    pub(crate) fn finish(&mut self) -> Result<()> {
        format_dispatch!(self, finish)
    }
}
