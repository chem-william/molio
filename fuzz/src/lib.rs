//! Shared code for the fuzz targets.
//!
//! The targets named after a format feed arbitrary bytes to its reader. Readers
//! must return an error for malformed input, so any panic is a bug.
//!
//! The `*_roundtrip` targets also write the frames that were read and read
//! them again.

use std::io::Write;

use molio::{FormatKind, Frame, TrajectoryReader, TrajectoryWriter};
use tempfile::NamedTempFile;

/// Reading only the first frames keeps malformed input from timing out.
const MAX_FRAMES: usize = 64;

/// Reads `data` as a file in the given `format`: the first frames in order,
/// then the same frames in reverse order through random access.
///
/// Errors from the reader are expected and ignored.
///
/// # Panics
///
/// Panics if the temporary file holding `data` cannot be written.
pub fn read(data: &[u8], format: FormatKind) {
    let file = write_input(data);
    let Ok(mut reader) = TrajectoryReader::open_with_format(file.path(), format) else {
        return;
    };

    for frame in reader.by_ref().take(MAX_FRAMES).flatten() {
        inspect(&frame);
    }
    for index in (0..reader.len().min(MAX_FRAMES)).rev() {
        drop(reader.read_at(index));
    }
}

/// Reads `data` as a file in the given `format`, writes the frames to a second
/// file in the same format, and reads that file.
///
/// Errors from reading `data` and from writing are expected and ignored.
///
/// # Panics
///
/// Panics if the file molio wrote cannot be read, or if it does not have the
/// frames that were written, each with as many atoms. Also panics if a
/// temporary file cannot be created or written.
pub fn roundtrip(data: &[u8], format: FormatKind) {
    let input = write_input(data);
    let Ok(reader) = TrajectoryReader::open_with_format(input.path(), format) else {
        return;
    };
    let mut frames: Vec<Frame> = reader.take(MAX_FRAMES).flatten().collect();

    let output = NamedTempFile::new().expect("failed to create a temporary file");
    let Ok(mut writer) = TrajectoryWriter::create_with_format(output.path(), format) else {
        return;
    };
    for frame in &frames {
        if writer.write(frame).is_err() {
            return;
        }
    }
    if writer.finish().is_err() {
        return;
    }

    if matches!(format, FormatKind::Smi) {
        // A frame without atoms is written as an empty line, which the reader
        // skips.
        frames.retain(|frame| !frame.is_empty());
    }

    let reader = TrajectoryReader::open_with_format(output.path(), format)
        .expect("failed to open a file written by molio");
    assert_eq!(reader.len(), frames.len(), "the frame count changed");
    for (written, read) in frames.iter().zip(reader) {
        let read = read.expect("failed to read a frame written by molio");
        assert_eq!(read.len(), written.len(), "the atom count changed");
    }
}

/// Writes `data` to a temporary file, as molio only reads from paths. Point
/// `TMPDIR` at a tmpfs for speed.
fn write_input(data: &[u8]) -> NamedTempFile {
    let mut file = NamedTempFile::new().expect("failed to create a temporary file");
    file.write_all(data)
        .expect("failed to write the temporary file");
    file
}

/// Computes what a frame derives from the data of its file
fn inspect(frame: &Frame) {
    let topology = frame.topology();
    drop(topology.angles());
    drop(topology.dihedrals());
    drop(topology.impropers());

    for index in 0..frame.len() {
        let _ = topology.residue_for_atom(index);
    }
    let residues = topology.residues().len();
    for first in 0..residues {
        for second in 0..residues {
            let _ = topology.are_linked(first, second);
        }
    }
}
