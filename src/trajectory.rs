// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::error::{Error, Result};
use crate::format::{FormatKind, FormatReader, FormatWriter};
use crate::frame::Frame;
use log::warn;
use std::fmt;
use std::path::Path;

/// A handle to a trajectory file for reading.
pub struct TrajectoryReader {
    /// Number of frames in the file
    size: usize,

    strategy: FormatReader,
    /// Next index that will be read.
    index: usize,
}

impl fmt::Debug for TrajectoryReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TrajectoryReader")
            .field("size", &self.size)
            .field("index", &self.index)
            .finish_non_exhaustive()
    }
}

/// A handle to a trajectory file for writing.
///
/// The file is finalized by [`TrajectoryWriter::finish`], or when the writer is
/// dropped.
pub struct TrajectoryWriter {
    strategy: FormatWriter,
    frame_count: usize,
    /// Whether the file has been finalized, so `Drop` does not do it again.
    finished: bool,
}

impl fmt::Debug for TrajectoryWriter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TrajectoryWriter")
            .field("frame_count", &self.frame_count)
            .field("finished", &self.finished)
            .finish_non_exhaustive()
    }
}

/// Index of a frame that exists in a trajectory.
///
/// It is returned by [`TrajectoryReader::frame_index`], and is only meant to be
/// used with the reader it came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct FrameIndex(usize);

impl FrameIndex {
    /// Creates a new frame index if it is within the valid range.
    fn new(index: usize, max: usize) -> Option<Self> {
        if index < max { Some(Self(index)) } else { None }
    }

    /// Get the underlying index value.
    #[must_use]
    pub fn value(self) -> usize {
        self.0
    }
}

/// Factory functions for creating trajectory readers and writers.
pub struct Trajectory;

impl Trajectory {
    /// Opens a trajectory file for reading, using format autodetection.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or the format is unknown.
    pub fn open(path: impl AsRef<Path>) -> Result<TrajectoryReader> {
        Self::open_with_format(path, FormatKind::Guess)
    }

    /// Opens a trajectory file for reading with an explicit format.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or the format fails to
    /// initialize.
    pub fn open_with_format(
        path: impl AsRef<Path>,
        format: FormatKind,
    ) -> Result<TrajectoryReader> {
        let kind = format.resolve(path.as_ref())?;

        let strategy = FormatReader::open(path.as_ref(), kind)?;
        let size = strategy.len()?;

        Ok(TrajectoryReader {
            size,
            strategy,
            index: 0,
        })
    }

    /// Opens a trajectory file for appending, using format autodetection.
    ///
    /// Only the AMBER `NetCDF` trajectory format (`.nc`) supports appending.
    /// If the file does not exist or is empty, a new file is written.
    ///
    /// # Errors
    ///
    /// Returns an error if the format is unknown or does not support
    /// appending, or if the file is not empty and not a valid AMBER trajectory.
    pub fn append(path: impl AsRef<Path>) -> Result<TrajectoryWriter> {
        Self::append_with_format(path, FormatKind::Guess)
    }

    /// Opens a trajectory file for appending with an explicit format.
    ///
    /// Only [`FormatKind::AMBER`] supports appending. If the file does not
    /// exist or is empty, a new file is written.
    ///
    /// # Errors
    ///
    /// Returns an error if the format does not support appending, or if the
    /// file is not empty and not a valid AMBER trajectory.
    pub fn append_with_format(
        path: impl AsRef<Path>,
        format: FormatKind,
    ) -> Result<TrajectoryWriter> {
        let kind = format.resolve(path.as_ref())?;

        let strategy = FormatWriter::open(path.as_ref(), kind)?;

        Ok(TrajectoryWriter {
            strategy,
            frame_count: 0,
            finished: false,
        })
    }

    /// Creates a new trajectory file for writing, using format autodetection.
    ///
    /// # Errors
    ///
    /// Returns an error if the output file cannot be created or the format is
    /// unknown.
    pub fn create(path: impl AsRef<Path>) -> Result<TrajectoryWriter> {
        Self::create_with_format(path, FormatKind::Guess)
    }

    /// Creates a new trajectory file for writing with an explicit format.
    ///
    /// # Errors
    ///
    /// Returns an error if the output file cannot be created or the format
    /// fails to initialize.
    pub fn create_with_format(
        path: impl AsRef<Path>,
        format: FormatKind,
    ) -> Result<TrajectoryWriter> {
        let kind = format.resolve(path.as_ref())?;

        let strategy = FormatWriter::create(path.as_ref(), kind)?;

        Ok(TrajectoryWriter {
            strategy,
            frame_count: 0,
            finished: false,
        })
    }
}

impl TrajectoryReader {
    /// Reads the next frame from the trajectory.
    ///
    /// # Errors
    ///
    /// Returns an error if the format fails while reading.
    pub fn read(&mut self) -> Result<Option<Frame>> {
        if self.index >= self.size {
            return Ok(None);
        }

        let mut frame = self.strategy.read()?;
        frame.set_frame_index(self.index);
        self.index += 1;
        Ok(Some(frame))
    }

    /// Reads a specific frame from the trajectory.
    ///
    /// # Errors
    ///
    /// Returns an error if the frame cannot be read, or if `index` came from
    /// another reader and is out of bounds in this one.
    pub fn read_frame(&mut self, index: FrameIndex) -> Result<Frame> {
        let index = index.value();
        if index >= self.size {
            return Err(Error::Generic(format!(
                "frame index {index} is out of bounds for a trajectory with {} frames",
                self.size
            )));
        }
        let mut frame = self.strategy.read_at(index)?;
        frame.set_frame_index(index);
        self.index = index + 1;
        Ok(frame)
    }

    /// Reads a specific frame by index.
    ///
    /// Returns `Ok(None)` when the index is out of bounds.
    ///
    /// # Errors
    ///
    /// Returns an error if the frame cannot be read.
    pub fn read_at(&mut self, index: usize) -> Result<Option<Frame>> {
        match self.frame_index(index) {
            Some(index) => self.read_frame(index).map(Some),
            None => Ok(None),
        }
    }

    /// Gets a frame index if it is valid for this trajectory.
    #[must_use]
    pub fn frame_index(&self, index: usize) -> Option<FrameIndex> {
        FrameIndex::new(index, self.size)
    }

    /// Returns an iterator over all frames in the trajectory.
    pub fn frames(&mut self) -> impl Iterator<Item = Result<Frame>> + '_ {
        let indices = 0..self.size;
        indices.filter_map(move |i| self.frame_index(i).map(|index| self.read_frame(index)))
    }

    /// Returns the number of frames in [`Self`].
    #[must_use]
    pub fn len(&self) -> usize {
        self.size
    }

    /// Returns whether [`Self`] is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.size == 0
    }
}

impl Iterator for TrajectoryReader {
    type Item = Result<Frame>;

    fn next(&mut self) -> Option<Self::Item> {
        self.read().transpose()
    }
}

impl TrajectoryWriter {
    /// Writes a frame to the trajectory.
    ///
    /// # Errors
    ///
    /// Returns an error if writing fails.
    pub fn write(&mut self, frame: &Frame) -> Result<()> {
        self.strategy.write(frame)?;
        self.frame_count += 1;
        Ok(())
    }

    /// Finalizes the trajectory file and closes the writer.
    ///
    /// Dropping the writer also finalizes the file, but can only log a
    /// failure. Call this to handle the error instead.
    ///
    /// # Errors
    ///
    /// Returns an error if finalization fails.
    pub fn finish(mut self) -> Result<()> {
        // Set first so `Drop` does not retry a failed finalization.
        self.finished = true;
        self.strategy.finish()
    }

    /// Returns the number of frames written so far.
    #[must_use]
    pub fn frame_count(&self) -> usize {
        self.frame_count
    }
}

impl Drop for TrajectoryWriter {
    fn drop(&mut self) {
        if !self.finished
            && let Err(error) = self.strategy.finish()
        {
            warn!("Failed to finalize trajectory file: {error}");
        }
    }
}

#[cfg(all(test, feature = "xyz"))]
mod tests {
    use super::*;
    use std::path::PathBuf;

    const TEST_XYZ_PATH: &str = "./src/tests-data/xyz/extended.xyz";

    #[cfg(feature = "pdb")]
    fn count_end_records(path: &std::path::Path) -> usize {
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|line| line.trim_end() == "END")
            .count()
    }

    #[test]
    fn test_trajectory_open() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let reader = Trajectory::open(&path).unwrap();
        assert_eq!(reader.size, 3);
    }

    #[test]
    fn test_trajectory_with_format() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let reader = Trajectory::open_with_format(&path, FormatKind::XYZ).unwrap();
        assert_eq!(reader.size, 3);
    }

    #[test]
    fn test_format_errors() {
        let error = Trajectory::open("file.unknown").unwrap_err();
        assert!(matches!(error, Error::UnknownExtension(_)));
        assert_eq!(
            error.to_string(),
            "can not guess the format of `file.unknown` from its extension"
        );

        let error = Trajectory::append("file.xyz").unwrap_err();
        assert!(matches!(error, Error::UnsupportedOperation { .. }));
        assert_eq!(
            error.to_string(),
            "the XYZ format does not support appending"
        );
    }

    #[test]
    fn test_read_frame() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = Trajectory::open(&path).unwrap();

        // Read first frame
        let idx0 = reader.frame_index(0).unwrap();
        let frame0 = reader.read_frame(idx0).unwrap();
        assert_eq!(frame0.len(), 192);

        // Read second frame
        let idx1 = reader.frame_index(1).unwrap();
        let frame1 = reader.read_frame(idx1).unwrap();
        assert_eq!(frame1.len(), 62);
    }

    #[test]
    fn test_invalid_frame_index() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let reader = Trajectory::open(&path).unwrap();
        assert!(reader.frame_index(4).is_none());
    }

    #[test]
    fn read_frame_with_index_of_a_longer_trajectory() {
        let index = FrameIndex(1000);
        for path in [
            #[cfg(feature = "xyz")]
            "xyz/extended.xyz",
            #[cfg(feature = "tng")]
            "tng/example.tng",
            #[cfg(feature = "amber")]
            "amber/7OAP_BA4_dry_no_atomic_number.nc",
        ] {
            let mut reader = Trajectory::open(format!("./src/tests-data/{path}")).unwrap();
            assert!(reader.len() < 1000);
            let error = reader.read_frame(index).unwrap_err().to_string();
            assert!(
                error.contains("frame index 1000 is out of bounds"),
                "{path}: {error}"
            );
        }
    }

    #[test]
    fn test_read_at() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = Trajectory::open(&path).unwrap();

        // Read first frame
        let frame0 = reader.read_at(0).unwrap().unwrap();
        assert_eq!(frame0.len(), 192);

        // Read second frame
        let frame1 = reader.read_at(1).unwrap().unwrap();
        assert_eq!(frame1.len(), 62);

        // Try to read frame at invalid index
        let invalid_frame = reader.read_at(4).unwrap();
        assert!(invalid_frame.is_none());
    }

    #[test]
    fn test_frames() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = Trajectory::open(&path).unwrap();
        assert!(!reader.is_empty());

        let sizes: Vec<usize> = reader.frames().map(|frame| frame.unwrap().len()).collect();
        assert_eq!(sizes, [192, 62, 8]);

        let empty = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut reader = Trajectory::open(empty.path()).unwrap();
        assert!(reader.is_empty());
        assert!(reader.frames().next().is_none());
    }

    #[test]
    fn test_read_continues_after_read_at() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = Trajectory::open(&path).unwrap();
        reader.read_at(0).unwrap().unwrap();

        let frame = reader.read().unwrap().unwrap();
        assert_eq!(frame.len(), 62);
        assert_eq!(frame.frame_index(), 1);

        let frame = reader.read().unwrap().unwrap();
        assert_eq!(frame.len(), 8);
        assert_eq!(frame.frame_index(), 2);

        assert!(reader.read().unwrap().is_none());
    }

    #[test]
    fn test_writer_frame_count() {
        let tmpfile = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut writer = Trajectory::create(tmpfile.path()).unwrap();
        assert_eq!(writer.frame_count(), 0);

        let mut frame = Frame::new();
        frame.resize(1).unwrap();
        writer.write(&frame).unwrap();
        writer.write(&frame).unwrap();
        assert_eq!(writer.frame_count(), 2);
    }

    #[test]
    #[cfg(feature = "pdb")]
    fn test_finish_finalizes_once() {
        let tmpfile = tempfile::Builder::new().suffix(".pdb").tempfile().unwrap();
        let mut writer = Trajectory::create(tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.resize(1).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();

        assert_eq!(count_end_records(tmpfile.path()), 1);
    }

    #[test]
    #[cfg(feature = "pdb")]
    fn test_drop_finalizes() {
        let tmpfile = tempfile::Builder::new().suffix(".pdb").tempfile().unwrap();
        let mut writer = Trajectory::create(tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.resize(1).unwrap();
        writer.write(&frame).unwrap();
        drop(writer);

        assert_eq!(count_end_records(tmpfile.path()), 1);
    }

    #[test]
    fn test_reader_works_as_iterator() {
        let path = PathBuf::from(TEST_XYZ_PATH);

        let mut frame = Frame::new();
        for f in Trajectory::open(&path).unwrap() {
            frame = f.unwrap();
        }
        assert_eq!(frame.frame_index(), 2);
    }

    #[test]
    fn test_debug() {
        let mut reader = Trajectory::open(TEST_XYZ_PATH).unwrap();
        reader.read().unwrap();
        assert_eq!(
            format!("{reader:?}"),
            "TrajectoryReader { size: 3, index: 1, .. }"
        );

        let tmpfile = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let writer = Trajectory::create(tmpfile.path()).unwrap();
        assert_eq!(
            format!("{writer:?}"),
            "TrajectoryWriter { frame_count: 0, finished: false, .. }"
        );
    }
}
