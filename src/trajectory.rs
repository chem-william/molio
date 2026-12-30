// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::error::{Error, FormatResult, Result};
use crate::format::{FormatKind, FormatReader, FormatWriter};
use crate::frame::Frame;
use log::warn;
use std::fmt;
use std::path::{Path, PathBuf};

/// A handle to a trajectory file for reading.
///
/// The reader keeps a position in the file. [`read`](Self::read) returns the
/// frame at this position and moves to the next one,
/// [`read_at`](Self::read_at) moves the position to the frame after the one it
/// returns, and [`rewind`](Self::rewind) moves it back to the first frame.
///
/// The reader is also an [`Iterator`] over the frames. It starts at the
/// current position, not at the first frame, so it only yields the frames that
/// were not read yet:
///
#[cfg_attr(feature = "xyz", doc = "```")]
#[cfg_attr(not(feature = "xyz"), doc = "```ignore")]
/// use molio::TrajectoryReader;
///
/// let mut reader = TrajectoryReader::open("./src/tests-data/xyz/extended.xyz")?;
/// assert_eq!(reader.len(), 3);
///
/// // the first frame is read here, so the loop gets the other two
/// reader.read()?;
/// let mut count = 0;
/// for frame in &mut reader {
///     frame?;
///     count += 1;
/// }
/// assert_eq!(count, 2);
///
/// // go back to the first frame to iterate over all of them
/// reader.rewind();
/// assert_eq!(reader.count(), 3);
/// # Ok::<(), molio::Error>(())
/// ```
pub struct TrajectoryReader {
    /// The file and its format, for the errors.
    path: PathBuf,
    format: FormatKind,

    /// Number of frames in the file
    size: usize,

    strategy: FormatReader,
    /// Next index that will be read.
    index: usize,
    /// Whether `strategy` is not at the frame `index`, after a rewind or an error.
    needs_seek: bool,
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
    /// The file and its format, for the errors.
    path: PathBuf,
    format: FormatKind,

    strategy: FormatWriter,
    /// Number of frames written with this writer.
    len: usize,
    /// Whether the file has been finalized, so `Drop` does not do it again.
    finished: bool,
}

impl fmt::Debug for TrajectoryWriter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TrajectoryWriter")
            .field("len", &self.len)
            .field("finished", &self.finished)
            .finish_non_exhaustive()
    }
}

impl TrajectoryReader {
    /// Opens a trajectory file for reading, using format autodetection.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or the format is unknown.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        Self::open_with_format(path, FormatKind::from_path(path)?)
    }

    /// Opens a trajectory file for reading with an explicit format.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Io`] if the file cannot be opened, or
    /// [`Error::Decode`] if its content is not valid for the format. The text
    /// formats look for the start of all frames here, so this is also where
    /// they find a frame that is cut short.
    pub fn open_with_format(path: impl AsRef<Path>, format: FormatKind) -> Result<Self> {
        let path = path.as_ref();
        let strategy = FormatReader::open(path, format)?;
        let size = strategy
            .len()
            .map_err(|error| error.decode(path, format, None))?;

        Ok(Self {
            path: path.to_path_buf(),
            format,
            size,
            strategy,
            index: 0,
            needs_seek: false,
        })
    }

    /// Reads the next frame from the trajectory.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Decode`] with the index of the frame if its content
    /// is not valid for the format, or [`Error::Io`] if reading the file
    /// fails. The next call then returns the frame after the one that failed.
    pub fn read(&mut self) -> Result<Option<Frame>> {
        if self.index >= self.size {
            return Ok(None);
        }

        if self.needs_seek {
            return self.read_at(self.index).map(Some);
        }

        let index = self.index;
        let result = self.strategy.read();
        self.finish_read(index, result).map(Some)
    }

    /// Moves the reader back to the first frame, so that the next call to
    /// [`Self::read`] returns it, and iterating over the reader yields all
    /// frames again.
    pub fn rewind(&mut self) {
        self.index = 0;
        self.needs_seek = true;
    }

    /// Reads a specific frame by index. The next call to [`Self::read`]
    /// returns the frame after it, even if this frame cannot be read.
    ///
    /// # Errors
    ///
    /// Returns [`Error::FrameOutOfBounds`] if `index` is not smaller than
    /// [`Self::len`], or the same errors as [`Self::read`] if the frame cannot
    /// be read.
    ///
    #[cfg_attr(feature = "xyz", doc = "```")]
    #[cfg_attr(not(feature = "xyz"), doc = "```ignore")]
    /// use molio::{Error, TrajectoryReader};
    ///
    /// let mut reader = TrajectoryReader::open("./src/tests-data/xyz/extended.xyz")?;
    /// assert_eq!(reader.len(), 3);
    /// assert_eq!(reader.read_at(2)?.len(), 8);
    ///
    /// let error = reader.read_at(3).unwrap_err();
    /// assert!(matches!(error, Error::FrameOutOfBounds { index: 3, len: 3 }));
    /// # Ok::<(), molio::Error>(())
    /// ```
    pub fn read_at(&mut self, index: usize) -> Result<Frame> {
        if index >= self.size {
            return Err(Error::FrameOutOfBounds {
                index,
                len: self.size,
            });
        }

        let result = self.strategy.read_at(index);
        self.finish_read(index, result)
    }

    /// Moves to the frame after `index`, which `strategy` just tried to read.
    ///
    /// This also happens after an error, as iterating over the reader would
    /// otherwise never end.
    fn finish_read(&mut self, index: usize, result: FormatResult<Frame>) -> Result<Frame> {
        self.index = index + 1;
        // after an error, `strategy` can be anywhere in the file
        self.needs_seek = result.is_err();

        let mut frame =
            result.map_err(|error| error.decode(&self.path, self.format, Some(index)))?;
        frame.set_index(index);
        Ok(frame)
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

/// Iterates over the frames from the current position of the reader, like
/// repeated calls to [`TrajectoryReader::read`].
impl Iterator for TrajectoryReader {
    type Item = Result<Frame>;

    fn next(&mut self) -> Option<Self::Item> {
        self.read().transpose()
    }
}

impl TrajectoryWriter {
    /// Creates a new trajectory file for writing, using format autodetection.
    ///
    /// # Errors
    ///
    /// Returns an error if the output file cannot be created or the format is
    /// unknown.
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        Self::create_with_format(path, FormatKind::from_path(path)?)
    }

    /// Creates a new trajectory file for writing with an explicit format.
    ///
    /// # Errors
    ///
    /// Returns an error if the output file cannot be created or the format
    /// fails to initialize.
    pub fn create_with_format(path: impl AsRef<Path>, format: FormatKind) -> Result<Self> {
        let path = path.as_ref();
        let strategy = FormatWriter::create(path, format)?;

        Ok(Self {
            path: path.to_path_buf(),
            format,
            strategy,
            len: 0,
            finished: false,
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
    pub fn append(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        Self::append_with_format(path, FormatKind::from_path(path)?)
    }

    /// Opens a trajectory file for appending with an explicit format.
    ///
    /// Only [`FormatKind::Amber`] supports appending. If the file does not
    /// exist or is empty, a new file is written.
    ///
    /// # Errors
    ///
    /// Returns an error if the format does not support appending, or if the
    /// file is not empty and not a valid AMBER trajectory.
    pub fn append_with_format(path: impl AsRef<Path>, format: FormatKind) -> Result<Self> {
        let path = path.as_ref();
        let strategy = FormatWriter::open(path, format)?;

        Ok(Self {
            path: path.to_path_buf(),
            format,
            strategy,
            len: 0,
            finished: false,
        })
    }

    /// Writes a frame to the trajectory.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Encode`] if the format can not store the frame, or
    /// [`Error::Io`] if writing to the file fails.
    pub fn write(&mut self, frame: &Frame) -> Result<()> {
        self.strategy
            .write(frame)
            .map_err(|error| error.encode(&self.path, self.format, Some(self.len)))?;
        self.len += 1;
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
        self.strategy
            .finish()
            .map_err(|error| error.encode(&self.path, self.format, None))
    }

    /// Returns the number of frames written with this writer.
    ///
    /// The frames that a file opened with [`Self::append`] already had are
    /// not counted.
    #[must_use]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Returns whether no frame was written with this writer yet.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

impl Drop for TrajectoryWriter {
    fn drop(&mut self) {
        if !self.finished
            && let Err(error) = self.strategy.finish()
        {
            let error = error.encode(&self.path, self.format, None);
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
        let reader = TrajectoryReader::open(&path).unwrap();
        assert_eq!(reader.size, 3);
    }

    #[test]
    fn test_trajectory_with_format() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let reader = TrajectoryReader::open_with_format(&path, FormatKind::Xyz).unwrap();
        assert_eq!(reader.size, 3);
    }

    #[test]
    fn test_format_errors() {
        let error = TrajectoryReader::open("file.unknown").unwrap_err();
        assert!(
            matches!(&error, Error::UnknownExtension { path } if path == Path::new("file.unknown"))
        );
        assert_eq!(
            error.to_string(),
            "can not guess the format of `file.unknown` from its extension"
        );
        assert!(matches!(
            TrajectoryReader::open("no_extension").unwrap_err(),
            Error::UnknownExtension { .. }
        ));

        let error = TrajectoryWriter::append("file.xyz").unwrap_err();
        assert!(matches!(
            error,
            Error::UnsupportedOperation {
                format: FormatKind::Xyz,
                operation: "appending"
            }
        ));
        assert_eq!(
            error.to_string(),
            "the XYZ format does not support appending"
        );
    }

    #[test]
    #[cfg(not(feature = "pdb"))]
    fn format_without_its_feature() {
        let error = TrajectoryReader::open("file.PDB").unwrap_err();
        assert!(matches!(
            &error,
            Error::FeatureDisabled { path, feature: "pdb" } if path == Path::new("file.PDB")
        ));
        assert_eq!(
            error.to_string(),
            "can not guess the format of `file.PDB`: its extension needs the `pdb` feature of molio, which is not enabled"
        );
    }

    #[test]
    fn io_errors_have_the_path() {
        let path = Path::new("./src/tests-data/xyz/does-not-exist.xyz");
        for error in [
            TrajectoryReader::open(path).unwrap_err(),
            TrajectoryWriter::create(path.join("in-a-missing-directory.xyz")).unwrap_err(),
        ] {
            let Error::Io { path: file, error } = &error else {
                panic!("expected an I/O error, got {error:?}");
            };
            assert!(file.starts_with(path));
            assert_eq!(error.kind(), std::io::ErrorKind::NotFound);
        }

        let message = TrajectoryReader::open(path).unwrap_err().to_string();
        assert!(message.starts_with("`./src/tests-data/xyz/does-not-exist.xyz`: "));
    }

    #[test]
    fn read_at_out_of_bounds() {
        for path in [
            #[cfg(feature = "xyz")]
            "xyz/extended.xyz",
            #[cfg(feature = "tng")]
            "tng/example.tng",
            #[cfg(feature = "amber")]
            "amber/7OAP_BA4_dry_no_atomic_number.nc",
        ] {
            let mut reader = TrajectoryReader::open(format!("./src/tests-data/{path}")).unwrap();
            let len = reader.len();
            for index in [len, 1000] {
                let error = reader.read_at(index).unwrap_err();
                assert!(
                    matches!(error, Error::FrameOutOfBounds { index: i, len: l } if i == index && l == len),
                    "{path}: {error}"
                );
            }
            assert!(reader.read_at(len - 1).is_ok(), "{path}");
        }
    }

    #[test]
    // the other files depend on the enabled features
    #[allow(clippy::single_element_loop)]
    fn rewind_goes_back_to_the_first_frame() {
        for path in [
            #[cfg(feature = "xyz")]
            "xyz/extended.xyz",
            #[cfg(feature = "tng")]
            "tng/example.tng",
            #[cfg(feature = "amber")]
            "amber/7OAP_BA4_dry_no_atomic_number.nc",
        ] {
            let mut reader = TrajectoryReader::open(format!("./src/tests-data/{path}")).unwrap();
            let first = reader.read().unwrap().unwrap();
            let second = reader.read().unwrap();

            // twice in a row, and before anything else is read
            reader.rewind();
            reader.rewind();
            let frame = reader.read().unwrap().unwrap();
            assert_eq!(frame.index(), Some(0), "{path}");
            assert_eq!(frame.positions(), first.positions(), "{path}");

            // the frames after the first one follow
            let frame = reader.read().unwrap();
            assert_eq!(
                frame.as_ref().map(Frame::positions),
                second.as_ref().map(Frame::positions),
                "{path}"
            );

            // `read_at` still decides where the reader continues
            reader.rewind();
            reader.read_at(reader.len() - 1).unwrap();
            assert!(reader.read().unwrap().is_none(), "{path}");
        }
    }

    #[test]
    fn test_read_at() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = TrajectoryReader::open(&path).unwrap();

        // Read first frame
        let frame0 = reader.read_at(0).unwrap();
        assert_eq!(frame0.len(), 192);

        // Read second frame
        let frame1 = reader.read_at(1).unwrap();
        assert_eq!(frame1.len(), 62);

        // Try to read frame at invalid index
        let error = reader.read_at(4).unwrap_err();
        assert_eq!(
            error.to_string(),
            "frame index 4 is out of bounds for a trajectory with 3 frames"
        );
    }

    #[test]
    fn test_iteration_starts_at_the_current_position() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = TrajectoryReader::open(&path).unwrap();
        assert!(!reader.is_empty());

        let sizes = |reader: &mut TrajectoryReader| -> Vec<usize> {
            reader.map(|frame| frame.unwrap().len()).collect()
        };
        assert_eq!(sizes(&mut reader), [192, 62, 8]);
        assert!(sizes(&mut reader).is_empty());

        reader.read_at(0).unwrap();
        assert_eq!(sizes(&mut reader), [62, 8]);

        reader.rewind();
        assert_eq!(sizes(&mut reader), [192, 62, 8]);

        let empty = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut reader = TrajectoryReader::open(empty.path()).unwrap();
        assert!(reader.is_empty());
        assert!(reader.next().is_none());
    }

    #[test]
    fn test_read_continues_after_read_at() {
        let path = PathBuf::from(TEST_XYZ_PATH);
        let mut reader = TrajectoryReader::open(&path).unwrap();
        reader.read_at(0).unwrap();

        let frame = reader.read().unwrap().unwrap();
        assert_eq!(frame.len(), 62);
        assert_eq!(frame.index(), Some(1));

        let frame = reader.read().unwrap().unwrap();
        assert_eq!(frame.len(), 8);
        assert_eq!(frame.index(), Some(2));

        assert!(reader.read().unwrap().is_none());
    }

    #[test]
    // the other files depend on the enabled features
    #[allow(clippy::single_element_loop)]
    fn read_continues_after_read_at_in_all_formats() {
        for path in [
            #[cfg(feature = "xyz")]
            "xyz/extended.xyz",
            #[cfg(feature = "tng")]
            "tng/example.tng",
            #[cfg(feature = "amber")]
            "amber/7OAP_BA4_dry_no_atomic_number.nc",
        ] {
            let mut reader = TrajectoryReader::open(format!("./src/tests-data/{path}")).unwrap();
            let first = reader.read_at(0).unwrap();
            let second = reader.read_at(1).unwrap();
            assert_ne!(first.positions(), second.positions(), "{path}");

            reader.read_at(0).unwrap();
            let frame = reader.read().unwrap().unwrap();
            assert_eq!(frame.index(), Some(1), "{path}");
            assert_eq!(frame.positions(), second.positions(), "{path}");
        }
    }

    #[test]
    fn reading_continues_after_a_bad_frame() {
        let tmpfile = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let content = "1\n\nA 0 0 0\n1\n\nB 0 zz 0\n1\n\nC 0 0 0\n1\n\nD 0 zz 0\n";
        std::fs::write(tmpfile.path(), content).unwrap();
        let mut reader = TrajectoryReader::open(tmpfile.path()).unwrap();

        let read = |reader: &mut TrajectoryReader| -> Vec<Option<(Option<usize>, String)>> {
            // the limit is only reached if the iteration does not end
            reader
                .take(10)
                .map(|frame| frame.ok().map(|f| (f.index(), f[0].name.clone())))
                .collect()
        };
        let a = Some((Some(0), "A".to_string()));
        let c = Some((Some(2), "C".to_string()));
        assert_eq!(read(&mut reader), [a, None, c.clone(), None]);

        assert!(reader.read_at(1).is_err());
        assert_eq!(read(&mut reader), [c, None]);
    }

    #[test]
    fn test_writer_len() {
        let tmpfile = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(tmpfile.path()).unwrap();
        assert_eq!(writer.len(), 0);
        assert!(writer.is_empty());

        let mut frame = Frame::new();
        frame.resize(1).unwrap();
        writer.write(&frame).unwrap();
        writer.write(&frame).unwrap();
        assert_eq!(writer.len(), 2);
        assert!(!writer.is_empty());
    }

    #[test]
    #[cfg(feature = "pdb")]
    fn test_finish_finalizes_once() {
        let tmpfile = tempfile::Builder::new().suffix(".pdb").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(tmpfile.path()).unwrap();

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
        let mut writer = TrajectoryWriter::create(tmpfile.path()).unwrap();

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
        for f in TrajectoryReader::open(&path).unwrap() {
            frame = f.unwrap();
        }
        assert_eq!(frame.index(), Some(2));
    }

    #[test]
    fn test_debug() {
        let mut reader = TrajectoryReader::open(TEST_XYZ_PATH).unwrap();
        reader.read().unwrap();
        assert_eq!(
            format!("{reader:?}"),
            "TrajectoryReader { size: 3, index: 1, .. }"
        );

        let tmpfile = tempfile::Builder::new().suffix(".xyz").tempfile().unwrap();
        let writer = TrajectoryWriter::create(tmpfile.path()).unwrap();
        assert_eq!(
            format!("{writer:?}"),
            "TrajectoryWriter { len: 0, finished: false, .. }"
        );
    }
}
