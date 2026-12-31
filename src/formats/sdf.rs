// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.
//

use std::fs::File;
use std::io::{BufRead, BufWriter, Seek, Write};
use std::ops::Range;

use crate::property::{join_values, matrix_to_columns};
use crate::{atom::Atom, bond::BondOrder, property::Property};
use crate::{
    error::{FormatError, FormatResult},
    format::{Codec, TextFile},
    frame::Frame,
};
use log::warn;

/// The atom and bond counts of a V2000 record are three characters wide each,
/// so 999 is the largest count that fits.
const MAX_ATOMS_OR_BONDS: usize = 999;

/// Width of each atom coordinate, in characters.
const COORDINATE_WIDTH: usize = 10;

/// Reader and writer for SDF files with V2000 records.
///
/// V2000 records have at most 999 atoms and 999 bonds, and writing a bigger
/// frame is an error. V3000 records are not supported.
///
/// Properties are indiscriminately encoded as strings. This means that you should always
/// [`Property::expect_str()`] when reading properties from Properties
pub struct SDFFormat;

/// Write the numbers of a property value on a single line, separated by spaces.
fn write_values(writer: &mut BufWriter<File>, values: &[f64]) -> FormatResult<()> {
    writeln!(writer, "{}\n", join_values(values))?;
    Ok(())
}

/// Returns the text in the given `columns` of `line`, without the spaces around it.
fn field(line: &str, columns: Range<usize>) -> FormatResult<&str> {
    // `get` also fails if the columns split a character that is not ASCII
    line.get(columns.clone()).map(str::trim).ok_or_else(|| {
        FormatError::Message(format!(
            "expected a value in columns {}-{} of the SDF line '{}'",
            columns.start + 1,
            columns.end,
            line.trim_end()
        ))
    })
}

/// Parses the numbers of atoms and bonds at the start of the counts line.
fn parse_counts(line: &str) -> FormatResult<(usize, usize)> {
    let count = |columns: Range<usize>, what: &str| {
        let text = field(line, columns)?;
        text.parse::<usize>().map_err(|_| {
            FormatError::Message(format!(
                "could not parse {what} count in SDF file: '{text}'"
            ))
        })
    };
    Ok((count(0..3, "atom")?, count(3..6, "bond")?))
}

impl Codec for SDFFormat {
    fn read_next(&mut self, reader: &mut TextFile) -> FormatResult<Frame> {
        let mut line = String::new();
        let mut frame = Frame::new();
        let _ = reader.read_line(&mut line)?;

        let name = line.trim();
        if !name.is_empty() {
            frame.properties.insert("name", name.to_string());
        }
        reader.read_line(&mut line)?; // Program line - skip it
        reader.read_line(&mut line)?; // Comment line - skip it

        line.clear();
        reader.read_line(&mut line)?;
        let (natoms, nbonds) = parse_counts(&line)?;

        frame.reserve(natoms);
        for _ in 0..natoms {
            line.clear();
            let _ = reader.read_line(&mut line)?;

            if line.len() < 34 {
                return Err(FormatError::Message(format!(
                    "atom line is too small for SDF: '{line}'"
                )));
            }

            let x = field(&line, 0..10)?.parse::<f64>()?;
            let y = field(&line, 10..20)?.parse::<f64>()?;
            let z = field(&line, 20..30)?.parse::<f64>()?;
            let name = field(&line, 31..34)?;
            let mut atom = Atom::new(name);

            if line.len() >= 40 {
                let charge_code = field(&line, 36..39)?;
                let charge_code = charge_code.parse::<i64>().unwrap_or_else(|e| {
                    warn!("charge code is not numeric '{charge_code}': {e}");
                    0
                });
                match charge_code {
                    0 => {}
                    1 => atom.charge = 3.0,
                    2 => atom.charge = 2.0,
                    3 => atom.charge = 1.0,
                    5 => atom.charge = -1.0,
                    6 => atom.charge = -2.0,
                    7 => atom.charge = -3.0,
                    _ => warn!("unknown charge code: {charge_code}"),
                }
            }
            frame.add_atom(atom, [x, y, z]);
        }

        for _ in 0..nbonds {
            line.clear();
            let _ = reader.read_line(&mut line)?;
            let atom1 = field(&line, 0..3)?.parse::<usize>()?;
            let atom2 = field(&line, 3..6)?.parse::<usize>()?;
            let order = field(&line, 6..9)?.parse::<usize>()?;

            let bond_order = match order {
                1 => BondOrder::Single,
                2 => BondOrder::Double,
                3 => BondOrder::Triple,
                4 => BondOrder::Aromatic,

                // 8 specifically means unspecified
                8 => BondOrder::Unknown,
                _ => BondOrder::Unknown,
            };
            // the atoms are numbered from 1
            let (Some(i), Some(j)) = (atom1.checked_sub(1), atom2.checked_sub(1)) else {
                return Err(FormatError::Message(format!(
                    "invalid atom number 0 in the SDF bond line '{}'",
                    line.trim_end()
                )));
            };
            frame.add_bond(i, j, bond_order)?;
        }
        // Parsing the file is more or less complete now, but atom properties can
        // still be read (until 'M  END' is reached).
        // This loop breaks when the property block ends or returns on an error

        line.clear();
        while reader.read_line(&mut line)? > 0 {
            if line.is_empty() {
                continue;
            }

            if line.starts_with("$$$$") {
                // Ending block, technically wrong - but we can exit safely
                return Ok(frame);
            } else if line.starts_with("M  END") {
                // Proper end of block
                break;
            } // TODO: add actual ATOM property parsing here

            line.clear();
        }
        // This portion of the file is for molecule wide properties.
        // We're done parsing, so just quit if any errors occur
        let mut property_name = String::new();
        let mut property_value = String::new();
        line.clear();
        while reader.read_line(&mut line)? > 0 {
            if line.trim().is_empty() {
                // This breaks a property group - so store now
                if property_name.is_empty() {
                    warn!("missing property name");
                }
                frame
                    .properties
                    .insert(property_name.clone(), property_value.clone());
                line.clear();
            } else if line.starts_with("$$$$") {
                // Molecule ending block
                return Ok(frame);
            } else if let Some(header) = line.strip_prefix("> <") {
                // Get the property name which is formatted like:
                // > <NAMEGOESHERE>
                if let Some((name, _)) = header.rsplit_once('>') {
                    property_name = name.to_string();
                    line.clear();
                    reader.read_line(&mut line)?;
                    if line.starts_with("$$$$") {
                        // The molecule ends here for `forward` as well
                        return Ok(frame);
                    }
                    // A value keeps its spaces, like its other lines do.
                    // Without them, it could start with the "$$$$" that
                    // ends a molecule.
                    property_value = line.trim_end_matches(['\r', '\n']).to_string();
                } else {
                    warn!("no closing delimiter found for property name: {line}");
                }
            } else {
                // Continuation of a property value
                property_value.push('\n');
                property_value.push_str(line.trim_end_matches(['\r', '\n']));
            }

            line.clear();
        }

        Ok(frame)
    }

    fn write_next(&mut self, writer: &mut BufWriter<File>, frame: &Frame) -> FormatResult<()> {
        let topology = frame.topology();
        debug_assert!(frame.len() == topology.len());

        // check the sizes before writing anything, to avoid a partial write
        if frame.len() > MAX_ATOMS_OR_BONDS || topology.bonds().len() > MAX_ATOMS_OR_BONDS {
            return Err(FormatError::Message(format!(
                "can not write SDF V2000 records with more than {MAX_ATOMS_OR_BONDS} atoms or bonds"
            )));
        }
        for value in frame.positions().iter().flatten() {
            // Values in this range always fit, so only the others are formatted to check.
            if !(-9999.0..99999.0).contains(value) && format!("{value:.4}").len() > COORDINATE_WIDTH
            {
                return Err(FormatError::Message(format!(
                    "the coordinate {value} is too big for representation in SDF format"
                )));
            }
        }

        let mut frame_name = frame
            .properties
            .get("name")
            .and_then(Property::as_str)
            .unwrap_or_default();
        if frame_name.len() > 80 {
            warn!(
                "the frame 'name' property is too long for the SDF format. It has been truncated to 80 characters"
            );
            frame_name = &frame_name[..frame_name.floor_char_boundary(80)];
        }
        writeln!(writer, "{frame_name}")?;
        // TODO: this line can contain more data (file creation time and energy in particular)
        writeln!(writer)?;
        writeln!(writer, "created by molio")?;
        writeln!(
            writer,
            "{:>3}{:>3}  0     0  0  0  0  0  0999 V2000",
            frame.len(),
            topology.bonds().len()
        )?;

        for (atom, pos) in topology.atoms().iter().zip(frame.positions()) {
            let symbol = if atom.symbol.is_empty() || atom.symbol.len() > 3 {
                "Xxx"
            } else {
                &atom.symbol
            };

            let charge_int = atom.charge.trunc() as i64;
            let charge_code = match charge_int {
                0 => 0, // we don't want to warn so handled explicitly
                1 => 3,
                2 => 2,
                3 => 1,
                -1 => 5,
                -2 => 6,
                -3 => 7,
                _ => {
                    warn!("charge code not available for '{charge_int}'");
                    0
                }
            };

            writeln!(
                writer,
                "{:>10.4}{:>10.4}{:>10.4} {:3} 0{:3}  0  0  0  0  0  0  0  0  0  0",
                pos[0], pos[1], pos[2], symbol, charge_code
            )?;
        }

        for (bond, order) in topology.bonds() {
            let bond_order = match order {
                BondOrder::Single => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Aromatic => 4,
                _ => 8,
            };

            writeln!(
                writer,
                "{:>3}{:>3}{:>3}  0  0  0  0",
                bond[0] + 1,
                bond[1] + 1,
                bond_order
            )?;
        }

        writeln!(writer, "M  END")?;

        for prop in &frame.properties {
            if prop.0 == "name" {
                continue;
            }

            writeln!(writer, "> <{}>", prop.0)?;

            match prop.1 {
                Property::String(value) => writeln!(writer, "{value}\n")?,
                Property::Integer(value) => writeln!(writer, "{value}\n")?,
                Property::Double(value) => writeln!(writer, "{value:?}\n")?,
                Property::Bool(value) => writeln!(writer, "{value}\n")?,
                Property::Vector3D(values) => write_values(writer, values)?,
                Property::Matrix3x3(matrix) => write_values(writer, &matrix_to_columns(matrix))?,
                Property::VectorXD(values) => write_values(writer, values)?,
            }
        }

        writeln!(writer, "$$$$")?;

        Ok(())
    }

    fn forward(&mut self, reader: &mut TextFile) -> FormatResult<Option<u64>> {
        let mut buf = Vec::with_capacity(256); // Pre-allocate a reasonable size

        // Ignore header lines: molecule name, metadata, and general comment line
        for _ in 0..3 {
            buf.clear();
            let bytes_read = reader.read_until(b'\n', &mut buf)?;
            if bytes_read == 0 {
                // EOF reached
                return Ok(None);
            }
        }

        // Read counts line
        buf.clear();
        let bytes_read = reader.read_until(b'\n', &mut buf)?;
        if bytes_read == 0 {
            return Ok(None);
        }
        if bytes_read < 10 {
            return Err(FormatError::Message(format!(
                "counts line must have at least 10 characters in SDF file. It has {bytes_read} bytes: '{}'",
                String::from_utf8_lossy(&buf)
            )));
        }

        // Parse atom and bond counts
        let counts_line = std::str::from_utf8(&buf)
            .map_err(|_| FormatError::Message("invalid UTF-8 in counts line".to_string()))?;

        let (natoms, nbonds) = parse_counts(counts_line)?;

        for _ in 0..(natoms + nbonds) {
            buf.clear();
            if reader.read_until(b'\n', &mut buf)? == 0 {
                return Err(FormatError::Message(
                    "unexpected EOF in SDF format".to_string(),
                ));
            }
        }

        // Search for ending character, updating the cursor in the file for the next
        // call to forward
        loop {
            buf.clear();
            let bytes_read = reader.read_until(b'\n', &mut buf)?;
            if bytes_read == 0 {
                break; // EOF reached
            }

            // Check if the line starts with "$$$$"
            if buf.starts_with(b"$$$$") {
                break;
            }
        }

        // We have enough data to parse an entire molecule.
        // So, even if the file may not have an ending string,
        // return the start of this step
        let position = reader.stream_position()?;
        Ok(Some(position))
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use assert_approx_eq::assert_approx_eq;
    use tempfile::Builder;

    use crate::{
        atom::Atom,
        bond::BondOrder,
        frame::Frame,
        property::Property,
        trajectory::{TrajectoryReader, TrajectoryWriter},
    };

    #[test]
    fn check_nsteps_aspirin() {
        let path = Path::new("./src/tests-data/sdf/aspirin.sdf");
        let trajectory = TrajectoryReader::open(path).unwrap();

        assert_eq!(trajectory.len(), 1);
    }

    #[test]
    fn check_nsteps_kinases() {
        let path = Path::new("./src/tests-data/sdf/kinases.sdf");
        let trajectory = TrajectoryReader::open(path).unwrap();

        assert_eq!(trajectory.len(), 6);
    }

    #[test]
    fn read_next_step() {
        let path = Path::new("./src/tests-data/sdf/kinases.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 47);

        // Check positions
        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 4.9955, 1e-3);
        assert_approx_eq!(positions[0][1], -2.6277, 1e-3);
        assert_approx_eq!(positions[0][2], 0.2047, 1e-3);

        assert_approx_eq!(positions[46][0], -8.5180, 1e-3);
        assert_approx_eq!(positions[46][1], 0.2962, 1e-3);
        assert_approx_eq!(positions[46][2], 2.1406, 1e-3);

        // Check topology
        let topology = frame.topology();
        assert_eq!(topology.len(), 47);
        assert_eq!(topology[0], Atom::new("O"));
    }

    #[test]
    fn read_specific_step() {
        let path = Path::new("./src/tests-data/sdf/kinases.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let mut frame = trajectory.read_at(3).unwrap();

        let mut positions = frame.positions();
        assert_approx_eq!(positions[0][0], -0.8276, 1e-3);
        assert_approx_eq!(positions[0][1], 0.2486, 1e-3);
        assert_approx_eq!(positions[0][2], -1.0418, 1e-3);

        assert_approx_eq!(positions[67][0], -1.1356, 1e-3);
        assert_approx_eq!(positions[67][1], 5.2260, 1e-3);
        assert_approx_eq!(positions[67][2], 1.3726, 1e-3);

        let topology = frame.topology();
        assert_eq!(topology.len(), 68);
        assert_eq!(topology[0], Atom::new("O"));

        frame = trajectory.read_at(0).unwrap();
        positions = frame.positions();
        assert_approx_eq!(positions[0][0], 4.9955);
        assert_approx_eq!(positions[0][1], -2.6277);
        assert_approx_eq!(positions[0][2], 0.2047);

        assert_approx_eq!(positions[46][0], -8.5180);
        assert_approx_eq!(positions[46][1], 0.2962);
        assert_approx_eq!(positions[46][2], 2.1406);
    }
    #[test]
    fn read_whole_file() {
        let path = Path::new("./src/tests-data/sdf/kinases.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 6);

        let mut frame = Frame::new();
        while let Some(next_frame) = trajectory.read().unwrap() {
            frame = next_frame;
        }

        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 3.1149);
        assert_approx_eq!(positions[0][1], -1.1207);
        assert_approx_eq!(positions[0][2], 3.0606);

        assert_approx_eq!(positions[49][0], -7.4890);
        assert_approx_eq!(positions[49][1], -0.0147);
        assert_approx_eq!(positions[49][2], -2.1114);
    }

    #[test]
    fn read_various_file_properties() {
        let path = Path::new("./src/tests-data/sdf/aspirin.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        let frame = trajectory.read().unwrap().unwrap();
        let prop = frame.properties.get("PUBCHEM_COMPOUND_CID").unwrap();
        assert_eq!(prop.expect_str(), "2244".to_string());

        let prop2 = frame.properties.get("PUBCHEM_MOLECULAR_FORMULA").unwrap();
        assert_eq!(prop2.expect_str(), "C9H8O4");

        // a value with several lines
        let prop3 = frame.properties.get("PUBCHEM_BONDANNOTATIONS").unwrap();
        assert_eq!(
            prop3.expect_str(),
            "5  6  8\n5  7  8\n6  8  8\n7  9  8\n8  10  8\n9  10  8"
        );
    }

    #[test]
    fn read_name() {
        let path = Path::new("./src/tests-data/sdf/aspirin.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        let frame = trajectory.read().unwrap().unwrap();
        let name = frame.properties.get("name").unwrap();
        assert_eq!(name.expect_str(), "2244");
    }

    #[test]
    fn round_trip_read_write_read() {
        let path = Path::new("./src/tests-data/sdf/aspirin.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let named_tmpfile = Builder::new().suffix(".sdf").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let reread = trajectory.read().unwrap().unwrap();
        assert_eq!(reread.len(), frame.len());
        assert_eq!(reread.properties.get("name").unwrap().expect_str(), "2244");
        assert_eq!(reread.properties, frame.properties);
    }

    #[test]
    fn read_charges() {
        let path = Path::new("./src/tests-data/sdf/aspirin_charged.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        let frame = trajectory.read().unwrap().unwrap();

        assert_approx_eq!(frame[0].charge, 0.0);
        assert_approx_eq!(frame[1].charge, 3.0);
        assert_approx_eq!(frame[2].charge, 2.0);
        assert_approx_eq!(frame[3].charge, 1.0);
        assert_approx_eq!(frame[4].charge, 0.0);
        assert_approx_eq!(frame[5].charge, -1.0);
        assert_approx_eq!(frame[6].charge, -2.0);
        assert_approx_eq!(frame[7].charge, -3.0);
        assert_approx_eq!(frame[8].charge, 0.0);
        assert_approx_eq!(frame[9].charge, 0.0);
        assert_approx_eq!(frame[10].charge, 0.0);
    }

    #[test]
    fn read_bond_orders() {
        let path = Path::new("./src/tests-data/sdf/aspirin.sdf");
        let frame = TrajectoryReader::open(path)
            .unwrap()
            .read()
            .unwrap()
            .unwrap();
        let topology = frame.topology();

        let orders: Vec<_> = topology.bonds().map(|(_, order)| order).collect();
        let count = |order| orders.iter().filter(|&&o| o == order).count();
        assert_eq!(count(BondOrder::Single), 16);
        assert_eq!(count(BondOrder::Double), 5);
        assert_eq!(topology.bond_order(0, 4), Some(BondOrder::Single));
        assert_eq!(topology.bond_order(2, 10), Some(BondOrder::Double));

        let path = Path::new("./src/tests-data/sdf/aspirin_charged.sdf");
        let frame = TrajectoryReader::open(path)
            .unwrap()
            .read()
            .unwrap()
            .unwrap();
        let topology = frame.topology();

        assert_eq!(topology.bond_order(0, 4), Some(BondOrder::Single));
        assert_eq!(topology.bond_order(2, 10), Some(BondOrder::Aromatic));
        assert_eq!(topology.bond_order(8, 9), Some(BondOrder::Triple));
    }

    #[test]
    #[should_panic(expected = "atom line is too small for SDF")]
    fn too_small_atom_line() {
        let path = Path::new("./src/tests-data/sdf/bad-atom-line.sdf");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        trajectory.read().unwrap().unwrap();
    }

    #[test]
    #[should_panic(expected = "could not parse bond count")]
    fn bad_counts_line() {
        let path = Path::new("./src/tests-data/sdf/count-line-not-numbers.sdf");
        let _trajectory = TrajectoryReader::open(path).unwrap();
    }

    #[test]
    #[should_panic(expected = "counts line must have at least 10 characters")]
    fn count_line_too_short() {
        let path = Path::new("./src/tests-data/sdf/count-line-too-short.sdf");
        let _trajectory = TrajectoryReader::open(path).unwrap();
    }

    #[test]
    fn malformed_lines() {
        const ATOM: &str = "    0.0000    0.0000    0.0000 C   0  0";
        let file = Builder::new().suffix(".sdf").tempfile().unwrap();
        for (atom, bond, message) in [
            (ATOM, "  0  2  1", "invalid atom number 0"),
            (ATOM, "  1  0  1", "invalid atom number 0"),
            (ATOM, "  1  3  1", "atom index 2 is out of bounds"),
            (ATOM, "  1  2", "expected a value in columns 7-9"),
            (ATOM, "", "expected a value in columns 1-3"),
            // these split the `é` in two
            (ATOM, " 1é  2  1", "expected a value in columns 1-3"),
            (
                "    0.000é    0.0000    0.0000 C   0  0",
                "  1  2  1",
                "expected a value in columns 1-10",
            ),
        ] {
            let content = format!(
                "\n\n\n  2  1  0  0  0  0  0999 V2000\n{ATOM}\n{atom}\n{bond}\nM  END\n$$$$\n"
            );
            std::fs::write(file.path(), content).unwrap();
            let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
            let error = trajectory.read().unwrap_err().to_string();
            assert!(error.contains(message), "{atom}, {bond}: {error}");
        }

        std::fs::write(file.path(), "\n\n\n  é  1  0  0  0\n").unwrap();
        let error = TrajectoryReader::open(file.path()).unwrap_err().to_string();
        assert!(error.contains("expected a value in columns"), "{error}");
    }

    #[test]
    fn property_name_without_closing_delimiter() {
        let content =
            "\n\n\n  0  0  0  0  0  0  0999 V2000\nM  END\n> <bad\n1\n\n> <good>\n2\n\n$$$$\n";
        let file = Builder::new().suffix(".sdf").tempfile().unwrap();
        std::fs::write(file.path(), content).unwrap();
        let frame = TrajectoryReader::open(file.path())
            .unwrap()
            .read_at(0)
            .unwrap();
        assert_eq!(frame.properties["good"].expect_str(), "2");
        assert!(!frame.properties.contains_key("bad"));
    }

    #[test]
    fn property_value_like_the_end_of_a_molecule() {
        const HEADER: &str = "\n\n  0  0  0  0  0  0  0999 V2000\nM  END\n";

        // after spaces, "$$$$" is a value
        let content = format!("\n{HEADER}> <a>\n $$$$\nb\nc\nd\ne\n\n$$$$\n");
        let file = Builder::new().suffix(".sdf").tempfile().unwrap();
        std::fs::write(file.path(), content).unwrap();
        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        assert_eq!(trajectory.len(), 1);
        let frame = trajectory.read_at(0).unwrap();
        assert_eq!(frame.properties["a"].expect_str(), " $$$$\nb\nc\nd\ne");

        let mut writer = TrajectoryWriter::create(file.path()).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();
        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        assert_eq!(trajectory.len(), 1);
        assert_eq!(trajectory.read_at(0).unwrap().properties, frame.properties);

        // at the start of a line, it ends the molecule
        let content = format!("first\n{HEADER}> <a>\n$$$$\nsecond\n{HEADER}$$$$\n");
        std::fs::write(file.path(), content).unwrap();
        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        assert_eq!(trajectory.len(), 2);
        let frame = trajectory.read_at(0).unwrap();
        assert_eq!(frame.properties["name"].expect_str(), "first");
        assert_eq!(frame.properties.len(), 1);
        let frame = trajectory.read_at(1).unwrap();
        assert_eq!(frame.properties["name"].expect_str(), "second");
    }

    #[test]
    fn write_unusual_names() {
        let file = Builder::new().suffix(".sdf").tempfile().unwrap();
        // the 80th byte is in the middle of an `é`
        let long = format!("a{}", "é".repeat(60));
        for (name, expected) in [
            (Property::Double(1.5), None),
            (Property::String(long.clone()), Some(&long[..79])),
        ] {
            let mut frame = Frame::new();
            frame.properties.insert("name", name);
            let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
            trajectory.write(&frame).unwrap();
            trajectory.finish().unwrap();

            let frame = TrajectoryReader::open(file.path())
                .unwrap()
                .read_at(0)
                .unwrap();
            let name = frame.properties.get("name").map(Property::expect_str);
            assert_eq!(name, expected);
        }
    }

    #[test]
    fn write_files() {
        const EXPECTED: &str = r"

created by molio
  4  3  0     0  0  0  0  0  0999 V2000
    1.0000    2.0000    3.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    2.0000    3.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    2.0000    3.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    2.0000    3.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
  1  3  1  0  0  0  0
  2  3  2  0  0  0  0
  3  4  3  0  0  0  0
M  END
> <string-property>
prop1

$$$$
TEST

created by molio
 11  5  0     0  0  0  0  0  0999 V2000
    1.0000    2.0000    3.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    2.0000    3.0000 N   0  3  0  0  0  0  0  0  0  0  0  0
    1.0000    2.0000    3.0000 C   0  2  0  0  0  0  0  0  0  0  0  0
    1.0000    2.0000    3.0000 F   0  1  0  0  0  0  0  0  0  0  0  0
    4.0000    5.0000    6.0000 E   0  0  0  0  0  0  0  0  0  0  0  0
    4.0000    5.0000    6.0000 D   0  5  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 G   0  6  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 H   0  7  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 J   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 Xxx 0  0  0  0  0  0  0  0  0  0  0  0
  1  3  1  0  0  0  0
  2  3  2  0  0  0  0
  3  4  3  0  0  0  0
  9 10  8  0  0  0  0
 10 11  4  0  0  0  0
M  END
> <string-property>
prop1

$$$$
TEST

created by molio
  1  0  0     0  0  0  0  0  0999 V2000
    1.0000    2.0000    3.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
M  END
> <string-property>
prop1

$$$$
TEST

created by molio
  1  0  0     0  0  0  0  0  0999 V2000
    1.0000    2.0000    3.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
M  END
> <string-property>
prop1

$$$$
abc dfe ghi jkl mno pqr stu vwx yz 123 456 789 ABC DFE GHI JKL MNO PQR STU VWX Y

created by molio
  0  0  0     0  0  0  0  0  0999 V2000
M  END
$$$$
";
        let named_tmpfile = Builder::new()
            .prefix("test-sdf")
            .suffix(".sdf")
            .tempfile()
            .unwrap();

        // Write the expected content into the temp file
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.add_atom(Atom::with_symbol("A", "O"), [1.0, 2.0, 3.0]);
        frame.add_atom(Atom::with_symbol("B", "N"), [1.0, 2.0, 3.0]);
        frame.add_atom(Atom::new("C"), [1.0, 2.0, 3.0]);
        frame.add_atom(Atom::new("F"), [1.0, 2.0, 3.0]);
        frame.add_bond(0, 2, BondOrder::Single).unwrap();
        frame.add_bond(1, 2, BondOrder::Double).unwrap();
        frame.add_bond(2, 3, BondOrder::Triple).unwrap();
        frame.properties.insert("string-property", "prop1");
        trajectory.write(&frame).unwrap();

        frame.add_atom(Atom::new("E"), [4.0, 5.0, 6.0]);
        frame.add_atom(Atom::new("D"), [4.0, 5.0, 6.0]);
        frame.add_atom(Atom::new("G"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("H"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("I"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("J"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new(String::new()), [0.0, 0.0, 0.0]);
        frame[0].charge = 0.05;
        frame[1].charge = 1.0;
        frame[2].charge = 2.0;
        frame[3].charge = 3.0;
        frame[4].charge = 4.0;
        frame[5].charge = -1.0;
        frame[6].charge = -2.0;
        frame[7].charge = -3.0;

        frame.add_bond(9, 10, BondOrder::Aromatic).unwrap();
        frame.add_bond(8, 9, BondOrder::Unknown).unwrap();
        frame.properties.insert("name", "TEST");
        trajectory.write(&frame).unwrap();

        frame.clear_bonds();
        frame.resize(1).unwrap();

        trajectory.write(&frame).unwrap();

        trajectory.write(&frame).unwrap();

        // name is too long for SDF specification
        let mut frame = Frame::new();
        frame.properties.insert("name", "abc dfe ghi jkl mno pqr stu vwx yz 123 456 789 ABC DFE GHI JKL MNO PQR STU VWX YZ 123 456 789");
        trajectory.write(&frame).unwrap();

        let contents = std::fs::read_to_string(named_tmpfile.path()).unwrap();
        assert_eq!(contents, EXPECTED);

        frame.properties.insert("float property", 1.23);
        frame.properties.insert("integer property", -7);
        frame.properties.insert("bool property", false);
        frame.properties.insert("vector property", [1.0, 2.0, 3.0]);
        trajectory.write(&frame).unwrap();

        let mut read_trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let last_frame = read_trajectory.read_at(5).unwrap();
        // properties are indiscriminately encoded as strings
        assert_eq!(
            last_frame
                .properties
                .get("float property")
                .unwrap()
                .expect_str(),
            "1.23"
        );
        assert_eq!(
            last_frame
                .properties
                .get("integer property")
                .unwrap()
                .expect_str(),
            "-7"
        );
        assert_eq!(
            last_frame
                .properties
                .get("bool property")
                .unwrap()
                .expect_str(),
            "false"
        );
        let v = last_frame
            .properties
            .get("vector property")
            .unwrap()
            .expect_str();
        assert_eq!(v, "1.0 2.0 3.0");

        trajectory.finish().unwrap();
    }

    #[test]
    fn write_matrix_and_vector_properties() {
        let matrix = Property::Matrix3x3([[1., 2., 3.], [4., 5., 6.], [7., 8., 9.5]]);
        let vector = Property::VectorXD(vec![1.0, 2.5, 3.0, 4.0]);
        let mut frame = Frame::new();
        frame.properties.insert("matrix", matrix.clone());
        frame.properties.insert("vector", vector.clone());

        let named_tmpfile = Builder::new().suffix(".sdf").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let read = trajectory.read().unwrap().unwrap();
        for (name, property) in [("matrix", matrix), ("vector", vector)] {
            let value = read.properties[name].expect_str();
            assert_eq!(
                Property::parse_value(value, property.kind()).unwrap(),
                property
            );
        }
    }

    #[test]
    fn reject_too_big_coordinates() {
        let named_tmpfile = Builder::new().suffix(".sdf").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();

        // the last two only get too long when rounded to four decimals
        for value in [100_000.0, -10_000.0, 99_999.999_96, -9_999.999_96] {
            let mut frame = Frame::new();
            frame.add_atom(Atom::new("C"), [0.0, value, 0.0]);
            let error = trajectory.write(&frame).unwrap_err().to_string();
            assert!(error.contains("too big"), "{value}: {error}");
        }

        let position = [99_999.999_9, -9_999.999_9, 99_999.999_9];
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("C"), position);
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        // nothing was written for the rejected frames
        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        assert_eq!(trajectory.len(), 1);
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.positions(), [position]);
    }

    #[test]
    fn reject_too_many_atoms_or_bonds() {
        let mut frame = Frame::new();
        frame.resize(999).unwrap();
        let mut too_many_atoms = frame.clone();
        too_many_atoms.resize(1000).unwrap();
        let mut too_many_bonds = frame.clone();
        for i in 0..1000 {
            let (first, second) = (i % 999, (i + 1 + i / 999) % 999);
            too_many_bonds
                .add_bond(first, second, BondOrder::Single)
                .unwrap();
        }

        let named_tmpfile = Builder::new().suffix(".sdf").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        for bad_frame in [too_many_atoms, too_many_bonds] {
            let error = trajectory.write(&bad_frame).unwrap_err().to_string();
            assert!(error.contains("more than 999 atoms or bonds"), "{error}");
        }
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        // nothing was written for the rejected frames
        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        assert_eq!(trajectory.len(), 1);
        assert_eq!(trajectory.read().unwrap().unwrap().len(), 999);
    }

    #[test]
    fn properties_are_sorted_by_name() {
        let names = ["b", "e", "a", "d", "f", "c"];
        let mut frame = Frame::new();
        for name in names {
            frame.properties.insert(name, name);
        }

        let file = Builder::new().suffix(".sdf").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        let contents = std::fs::read_to_string(file.path()).unwrap();
        let written: Vec<_> = contents
            .lines()
            .filter_map(|line| line.strip_prefix("> <")?.strip_suffix('>'))
            .collect();
        assert_eq!(written, ["a", "b", "c", "d", "e", "f"]);
    }
}
