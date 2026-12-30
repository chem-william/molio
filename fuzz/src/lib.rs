//! Shared code for the fuzz targets.
//!
//! Each target feeds arbitrary bytes to the reader of one format. Readers
//! must return an error for malformed input, so any panic is a bug.

use std::io::Write;

use molio::{FormatKind, Trajectory};
use tempfile::NamedTempFile;

/// A binary header can claim billions of frames that are not in the file.
/// Reading only the first ones keeps such an input from timing out.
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
    // molio only reads from paths. Point `TMPDIR` at a tmpfs for speed.
    let mut file = NamedTempFile::new().expect("failed to create a temporary file");
    file.write_all(data)
        .expect("failed to write the temporary file");

    let Ok(mut reader) = Trajectory::open_with_format(file.path(), format) else {
        return;
    };

    for frame in reader.by_ref().take(MAX_FRAMES) {
        drop(frame);
    }
    for index in (0..reader.len().min(MAX_FRAMES)).rev() {
        drop(reader.read_at(index));
    }
}
