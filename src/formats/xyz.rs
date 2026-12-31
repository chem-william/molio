// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::atom::Atom;
use crate::error::{FormatError, FormatResult};
use crate::extendedxyzparser::ExtendedXyzParser;
use crate::format::{Codec, TextFile};
use crate::frame::Frame;
use crate::property::{Property, PropertyKind, join_values, matrix_to_columns};
use crate::unit_cell::{self, UnitCell};
use log::warn;
use std::collections::{BTreeMap, HashSet};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufWriter, Seek, Write};
use std::str::SplitAsciiWhitespace;

pub struct XYZFormat;

/// Names and kinds of the atomic properties, in the order of their columns.
type PropertiesList = Vec<(String, PropertyKind)>;

/// A per-atom property from the `Properties` of an extended XYZ comment line.
///
/// With a `count` above one, the columns are the properties `name_0`,
/// `name_1`, and so on. They are named while reading an atom, so the memory
/// used does not depend on `count`, and a count that is larger than the
/// number of columns is an error on the first atom.
struct PropertyColumns {
    name: String,
    kind: PropertyKind,
    count: usize,
}

impl XYZFormat {
    /// Parse the first line of a frame.
    fn parse_atom_count(line: &str) -> FormatResult<usize> {
        let count = line.trim();
        count.parse().map_err(|e| {
            FormatError::Message(format!("expected the number of atoms, got '{count}': {e}"))
        })
    }

    /// Parse the value of an extended XYZ `Lattice` key into a unit cell.
    ///
    /// The nine numbers are the cell vectors a, b and c, one after the other.
    fn parse_unitcell(lattice: &str) -> FormatResult<UnitCell> {
        let mut matrix = [[0.0; 3]; 3];
        let mut values = lattice.split_whitespace();
        for entry in matrix.as_flattened_mut() {
            let value = values.next().ok_or_else(|| {
                FormatError::Message(format!("expected 9 values in Lattice, got '{lattice}'"))
            })?;
            *entry = value.parse::<f64>().map_err(|e| {
                FormatError::Message(format!("invalid value '{value}' in Lattice: {e}"))
            })?;
        }

        Ok(UnitCell::from_matrix(matrix)?)
    }

    fn read_atomic_properties(
        properties: &[PropertyColumns],
        tokens: &mut SplitAsciiWhitespace<'_>,
        atom: &mut Atom,
    ) -> FormatResult<()> {
        let mut next = |name: &str| {
            tokens.next().ok_or_else(|| {
                FormatError::Message(format!("missing value for the atomic property '{name}'"))
            })
        };
        for &PropertyColumns {
            ref name,
            kind,
            count,
        } in properties
        {
            if kind == PropertyKind::Vector3D {
                // The three columns of a vector are one property
                let vector = Property::parse_vector3d([next(name)?, next(name)?, next(name)?])?;
                atom.properties.insert(name.clone(), vector);
            } else if count == 1 {
                let value = Property::parse_value(next(name)?, kind)?;
                atom.properties.insert(name.clone(), value);
            } else {
                for i in 0..count {
                    let value = Property::parse_value(next(name)?, kind)?;
                    atom.properties.insert(format!("{name}_{i}"), value);
                }
            }
        }

        Ok(())
    }

    fn parse_property_list(line: &str) -> FormatResult<Vec<PropertyColumns>> {
        const PREFIX: &str = "species:S:1:pos:R:3";

        let rest = line.strip_prefix(PREFIX).ok_or_else(|| {
            FormatError::Message(
                "invalid property list format: missing expected prefix".to_string(),
            )
        })?;
        let rest = if rest.is_empty() {
            // there was just a default definition of which properties to expect.
            // we return early as we already handle those properties
            return Ok(Vec::new());
        } else {
            rest.strip_prefix(':').ok_or_else(|| {
                FormatError::Message(
                    "invalid property list format: expected ':' before property definitions"
                        .to_string(),
                )
            })?
        };

        let fields: Vec<&str> = rest.split(':').collect();

        if !fields.len().is_multiple_of(3) {
            return Err(FormatError::Message(
                "invalid property list format: property definitions must be in groups of 3 (name:type:count)".to_string(),
            ));
        }

        let mut properties = Vec::new();

        for chunk in fields.as_chunks::<3>().0 {
            let name = chunk[0];
            let kind = match chunk[1] {
                "R" => PropertyKind::Double,
                "I" => PropertyKind::Integer,
                "S" => PropertyKind::String,
                "L" => PropertyKind::Bool,
                unknown => {
                    return Err(FormatError::Message(format!(
                        "unknown property type: {unknown}"
                    )));
                }
            };

            let count = chunk[2].parse::<usize>().map_err(|e| {
                FormatError::Message(format!("invalid property count '{}': {e}", chunk[2]))
            })?;

            if count == 0 {
                return Err(FormatError::Message(format!(
                    "invalid count of 0 for property '{name}'"
                )));
            }

            let (kind, count) = match (count, kind) {
                // there is no vector of integers
                (3, PropertyKind::Double | PropertyKind::Integer) => (PropertyKind::Vector3D, 1),
                (count, kind) => (kind, count),
            };
            properties.push(PropertyColumns {
                name: name.to_string(),
                kind,
                count,
            });
        }

        Ok(properties)
    }

    fn parse_frame_property(value: &str) -> Property {
        // The comment line has no types, so numbers are always read as `Double`.
        let numeric = match value.split_whitespace().count() {
            1 => PropertyKind::Double,
            3 => PropertyKind::Vector3D,
            9 => PropertyKind::Matrix3x3,
            _ => PropertyKind::VectorXD,
        };
        Property::parse_value(value, PropertyKind::Bool)
            .or_else(|_| Property::parse_value(value, numeric))
            .unwrap_or_else(|_| Property::String(value.to_string()))
    }

    fn read_extended_comment_line(
        line: &str,
        frame: &mut Frame,
    ) -> FormatResult<Vec<PropertyColumns>> {
        if !line.contains('=') && !line.contains("Lattice") {
            return Ok(Vec::new());
        }

        if !(line.contains("species:S:1:pos:R:3") || line.contains("Lattice")) {
            return Ok(Vec::new());
        }

        let extxyz_parser = ExtendedXyzParser::new(line);
        let properties = extxyz_parser.parse();

        for (k, v) in properties
            .iter()
            .filter(|(k, _)| k.as_str() != "Lattice" && k.as_str() != "Properties")
        {
            if k.is_empty() {
                warn!("ignoring a frame property with an empty name in extended XYZ");
                continue;
            }
            frame
                .properties
                .insert(k.clone(), Self::parse_frame_property(v));
        }

        if let Some(lattice) = properties.get("Lattice") {
            frame.set_unit_cell(XYZFormat::parse_unitcell(lattice)?);
        }

        if let Some(prop_string) = properties.get("Properties") {
            return Self::parse_property_list(prop_string);
        }

        Ok(Vec::new())
    }

    fn is_valid_property_name(name: &str) -> bool {
        let mut chars = name.chars();
        // Must have at least one character and start with an ASCII letter
        match chars.next() {
            Some(first) if first.is_ascii_alphabetic() => {
                chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
            }
            _ => false,
        }
    }

    fn should_be_quoted(s: &str) -> bool {
        // TODO: ASE also allow [] {} and () to function as quotes. This should
        // be updated when a specification is agreed on.
        s.chars()
            .any(|c| c.is_ascii_whitespace() || c == '=' || c == '\'' || c == '"')
    }

    /// Puts `s` in quotes of the kind it does not contain. Extended XYZ has no
    /// escaping, so there is no way to write a string with both kinds.
    fn quote(s: &str) -> Option<String> {
        if !s.contains('"') {
            Some(format!("\"{s}\""))
        } else if !s.contains('\'') {
            Some(format!("'{s}'"))
        } else {
            None
        }
    }

    fn get_atom_properties(frame: &Frame) -> PropertiesList {
        if frame.is_empty() {
            return PropertiesList::new();
        }

        // sorted by name to have reproducible output
        let mut all_properties = BTreeMap::new();
        let mut partially_defined_already_warned = HashSet::new();

        // Process first atom to establish baseline properties
        let first_atom = &frame[0];
        if !first_atom.properties.is_empty() {
            for (name, property) in &first_atom.properties {
                if !XYZFormat::is_valid_property_name(name) {
                    warn!(
                        "'{name}' is not a valid property name for extended XYZ. it will not be saved"
                    );
                    partially_defined_already_warned.insert(name.to_string());
                    continue;
                }

                if let Some(string_prop) = property.as_str()
                    && XYZFormat::should_be_quoted(string_prop)
                {
                    warn!(
                        "string value for property '{name}' on atom 0 cannot be saved as an atomic property"
                    );
                    continue;
                }

                if property.as_vectorxd().is_some_and(<[f64]>::is_empty) {
                    warn!("property '{name}' is an empty vector on atom 0. it will not be saved");
                    partially_defined_already_warned.insert(name.to_string());
                    continue;
                }
                all_properties.insert(name.to_string(), property.kind());
            }
        }

        // Check remaining atoms
        for atom in frame.iter().skip(1) {
            // Use retain to filter properties in-place
            all_properties.retain(|prop_name, prop_kind| {
                match atom.properties.get(prop_name) {
                    None => {
                        // Property missing on this atom
                        warn!(
                            "property '{prop_name}' is only defined for a subset of atoms. it will not be saved"
                        );
                        false // Remove this property
                    }
                    Some(prop) if prop.kind() != *prop_kind => {
                        // Property has different type on this atom
                        warn!(
                            "property '{prop_name}' is defined with different types on different atoms. it will not be saved",
                        );
                        partially_defined_already_warned.insert(prop_name.clone());
                        false // Remove this property
                    }
                    Some(Property::VectorXD(vector))
                        if vector.len()
                            != first_atom.properties[prop_name].expect_vectorxd().len() =>
                    {
                        // All the atoms have the same columns
                        warn!(
                            "property '{prop_name}' is a vector with different lengths on different atoms. it will not be saved",
                        );
                        partially_defined_already_warned.insert(prop_name.clone());
                        false // Remove this property
                    }
                    _ => true, // Keep this property
                }
            });

            // Check for properties on this atom that weren't on the first atom
            for (prop_name, _) in &atom.properties {
                if !all_properties.contains_key(prop_name)
                    && !partially_defined_already_warned.contains(prop_name)
                {
                    warn!(
                        "property '{prop_name}' is only defined for a subset of atoms. it will not be saved",
                    );
                    partially_defined_already_warned.insert(prop_name.to_string());
                }
            }
        }

        all_properties.into_iter().collect()
    }

    fn write_extended_comment_line(
        frame: &Frame,
        properties: &PropertiesList,
    ) -> FormatResult<String> {
        let mut result = "Properties=species:S:1:pos:R:3".to_string();

        for property in properties {
            let (prop_type, count) = match property.1 {
                PropertyKind::String => ('S', 1),
                PropertyKind::Bool => ('L', 1),
                PropertyKind::Integer => ('I', 1),
                PropertyKind::Double => ('R', 1),
                PropertyKind::Vector3D => ('R', 3),
                PropertyKind::Matrix3x3 => ('R', 9),
                // the length is the same for all the atoms
                PropertyKind::VectorXD => (
                    'R',
                    frame[0].properties[&property.0].expect_vectorxd().len(),
                ),
            };
            write!(result, ":{}:{prop_type}:{count}", property.0).unwrap();
        }

        // support for lattice
        if frame.unit_cell().shape() != unit_cell::CellShape::Infinite {
            // set small elements to 0
            let m = frame
                .unit_cell()
                .matrix()
                .map(|row| row.map(|m| if m.abs() < 1e-12 { 0.0 } else { m }));
            write!(result, " Lattice=\"{}\"", join_values(m.as_flattened())).unwrap();
        }

        // sort properties to have reproducible output
        let sorted_properties: BTreeMap<_, _> = frame.properties.iter().collect();

        // support for generic frame properties
        for item in sorted_properties {
            // the comment is a single line, so not even quotes allow a line break
            let line_breaks = ['\n', '\r'];
            if item.0.contains(line_breaks)
                || item.1.as_str().is_some_and(|s| s.contains(line_breaks))
            {
                warn!(
                    "frame property '{}' contains a line break. it will not be saved",
                    item.0.escape_debug()
                );
                continue;
            }

            let name = if XYZFormat::should_be_quoted(item.0) {
                XYZFormat::quote(item.0)
            } else {
                Some(item.0.to_string())
            };
            let Some(name) = name else {
                warn!(
                    "frame property '{}' contains both single and double quote. it will not be saved",
                    item.0
                );
                continue;
            };
            // a string value is always in quotes
            let string = match item.1.as_str() {
                Some(value) => XYZFormat::quote(value).ok_or_else(|| {
                    FormatError::Message(format!(
                        "the value of the frame property '{}' contains both single and double quotes, it can not be written in extended XYZ format",
                        item.0
                    ))
                })?,
                None => String::new(),
            };
            write!(result, " {name}=").unwrap();

            match item.1 {
                Property::String(_) => result.push_str(&string),
                Property::Bool(value) => result.push_str(if *value { "T" } else { "F" }),
                Property::Integer(value) => write!(result, "{value}").unwrap(),
                Property::Double(value) => write!(result, "{value:?}").unwrap(),
                Property::Vector3D(vector) => {
                    write!(result, "\"{}\"", join_values(vector)).unwrap();
                }
                Property::Matrix3x3(matrix) => {
                    write!(result, "\"{}\"", join_values(&matrix_to_columns(matrix))).unwrap();
                }
                Property::VectorXD(vector) => {
                    let values = match (item.0, vector.as_slice()) {
                        // ASE uses these six components for the stress, but in extended XYZ it
                        // only accepts the full matrix.
                        ("stress", &[xx, yy, zz, yz, xz, xy]) => {
                            join_values(&[xx, xy, xz, xy, yy, yz, xz, yz, zz])
                        }
                        (_, values) => join_values(values),
                    };
                    write!(result, "\"{values}\"").unwrap();
                }
            }
        }

        Ok(result)
    }
}

/// Parses a token of the atom `line` as the coordinate of the atom along
/// `axis`.
fn parse_coordinate(token: Option<&str>, axis: char, line: &str) -> FormatResult<f64> {
    let token = token.ok_or_else(|| {
        FormatError::Message(format!(
            "missing {axis} coordinate in the atom line '{}'",
            line.trim_end()
        ))
    })?;
    token.parse().map_err(|e| {
        FormatError::Message(format!(
            "invalid {axis} coordinate '{token}' in the atom line '{}': {e}",
            line.trim_end()
        ))
    })
}

impl Codec for XYZFormat {
    fn read_next(&mut self, reader: &mut TextFile) -> FormatResult<Frame> {
        let mut line = String::new();
        let _ = reader.read_line(&mut line)?;

        let n_atoms = Self::parse_atom_count(&line)?;

        line.clear();
        let _ = reader.read_line(&mut line)?;
        let mut frame = Frame::new();
        frame.reserve(n_atoms);
        let properties = XYZFormat::read_extended_comment_line(&line, &mut frame)?;

        for _ in 0..n_atoms {
            line.clear();
            let _ = reader.read_line(&mut line)?;
            let mut tokens = line.split_ascii_whitespace();

            let name = tokens.next().ok_or_else(|| {
                FormatError::Message("expected an atom, got an empty line".to_string())
            })?;

            let x = parse_coordinate(tokens.next(), 'x', &line)?;
            let y = parse_coordinate(tokens.next(), 'y', &line)?;
            let z = parse_coordinate(tokens.next(), 'z', &line)?;

            let mut atom = Atom::new(name);
            XYZFormat::read_atomic_properties(&properties, &mut tokens, &mut atom)?;

            frame.add_atom(atom, [x, y, z]);
        }

        Ok(frame)
    }

    fn forward(&self, reader: &mut TextFile) -> FormatResult<Option<u64>> {
        let mut line = String::new();

        let bytes = reader.read_line(&mut line)?;
        if bytes == 0 || line.trim().is_empty() {
            return Ok(None);
        }
        let n_atoms = Self::parse_atom_count(&line)?;

        // the comment line and the atoms
        for i in 0..=n_atoms {
            let bytes = reader.skip_until(b'\n')?;
            if bytes == 0 {
                return Err(FormatError::Message(format!(
                    "not enough lines (expected {}, got {})",
                    // the count line, the comment line and the atoms
                    n_atoms.saturating_add(2),
                    i + 1
                )));
            }
        }
        let position = reader.stream_position()?;
        Ok(Some(position))
    }

    fn write_next(&mut self, writer: &mut BufWriter<File>, frame: &Frame) -> FormatResult<()> {
        let positions = frame.positions();
        let properties = XYZFormat::get_atom_properties(frame);
        // before anything is written, as these can fail
        for atom in frame.iter() {
            // the name is a column, and these have no quotes
            if atom.name.contains(|c: char| c.is_ascii_whitespace()) {
                return Err(FormatError::Message(format!(
                    "the atom name '{}' contains whitespace, it can not be written in XYZ format",
                    atom.name.escape_debug()
                )));
            }
        }
        let comment = XYZFormat::write_extended_comment_line(frame, &properties)?;

        writeln!(writer, "{}", frame.len())?;
        writeln!(writer, "{comment}")?;

        for (atom, pos) in frame.iter().zip(positions) {
            let name = if atom.name.is_empty() {
                "X"
            } else {
                &atom.name
            };
            write!(writer, "{name} {:?} {:?} {:?}", pos[0], pos[1], pos[2])?;

            for property in &properties {
                let columns;
                let values = match &atom.properties[&property.0] {
                    Property::String(value) => {
                        write!(writer, " {value}")?;
                        continue;
                    }
                    Property::Bool(value) => {
                        write!(writer, " {}", if *value { "T" } else { "F" })?;
                        continue;
                    }
                    Property::Integer(value) => {
                        write!(writer, " {value}")?;
                        continue;
                    }
                    Property::Double(value) => std::slice::from_ref(value),
                    Property::Vector3D(vector) => vector.as_slice(),
                    Property::Matrix3x3(matrix) => {
                        columns = matrix_to_columns(matrix);
                        columns.as_slice()
                    }
                    Property::VectorXD(vector) => vector.as_slice(),
                };
                for value in values {
                    write!(writer, " {value:?}")?;
                }
            }
            writeln!(writer)?;
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use crate::{
        atom::Atom,
        frame::Frame,
        property::Property,
        trajectory::{TrajectoryReader, TrajectoryWriter},
        unit_cell::UnitCell,
    };
    use assert_approx_eq::assert_approx_eq;
    use tempfile::Builder;

    #[test]
    fn check_nsteps() {
        let path = Path::new("./src/tests-data/xyz/single_struct.xyz");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);

        let path = Path::new("./src/tests-data/xyz/trajectory.xyz");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 2);

        let path = Path::new("./src/tests-data/xyz/helium.xyz");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 397);

        let path = Path::new("./src/tests-data/xyz/topology.xyz");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);
    }

    #[test]
    fn extended_xyz() {
        let path = Path::new("./src/tests-data/xyz/extended.xyz");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 3);

        let frame = trajectory.read_at(0).unwrap();
        assert_eq!(frame.len(), 192);

        // Reading the unit cell
        let mut matrix = [[0.0; 3]; 3];
        matrix[0][0] = 8.431_160_35;
        matrix[1][0] = 0.158_219_155_128;
        matrix[1][1] = 14.504_243_186_3;
        matrix[2][0] = 1.169_806_636_24;
        matrix[2][1] = 4.468_514_985_5;
        matrix[2][2] = 14.910_009_640_5;
        assert_eq!(*frame.unit_cell(), UnitCell::from_matrix(matrix).unwrap());

        // Frame level properties
        assert_approx_eq!(
            frame.properties["ENERGY"].expect_double(),
            -2_069.849_341_16
        );
        assert_approx_eq!(frame.properties["Natoms"].expect_double(), 192.0);
        assert_eq!(frame.properties["NAME"].expect_str(), "COBHUW");
        let virial = frame.properties["virial"].expect_matrix3x3();
        let true_virial = [
            [
                222.648_079_066_063_16,
                21.561_432_674_983_322,
                57.085_706_999_957_25,
            ],
            [
                21.561_432_674_983_322,
                247.825_519_969_486_78,
                -13.553_549_356_442_273,
            ],
            [
                57.085_706_999_957_25,
                -13.553_549_356_442_273,
                156.876_361_039_040_26,
            ],
        ];
        for (value, true_value) in virial.as_flattened().iter().zip(true_virial.as_flattened()) {
            assert_approx_eq!(value, true_value, 1e-12);
        }
        let stress = frame.properties["stress"].expect_matrix3x3();
        let true_stress = [
            [-0.000_256_410_789_598_558_1, 0.0, 0.0],
            [0.0, -1.221_130_654_549_481e-5, 0.0],
            [0.0, 0.0, -0.000_266_232_001_924_254_63],
        ];
        for (value, true_value) in stress.as_flattened().iter().zip(true_stress.as_flattened()) {
            assert_approx_eq!(value, true_value, 1e-12);
        }
        assert!(frame.properties["IsStrange"].expect_bool());

        // Atom level properties
        assert_eq!(frame[0].name, "O");
        assert_eq!(frame[0].symbol, "O");
        let positions = frame.positions()[0];
        assert_approx_eq!(positions[0], 2.338_272_717_99, 1e-9);
        assert_approx_eq!(positions[1], 4.553_155_404_25, 1e-9);
        assert_approx_eq!(positions[2], 11.584_136_092_6, 1e-9);
        assert_approx_eq!(frame[0].properties["CS_0"].expect_double(), 24.10);
        assert_approx_eq!(frame[0].properties["CS_1"].expect_double(), 31.34);
        assert_approx_eq!(frame[51].properties["CS_0"].expect_double(), -73.98);
        assert_approx_eq!(frame[51].properties["CS_1"].expect_double(), -81.85);

        // different types
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 62);
        let vector3d = frame[0].properties["CS"].expect_vector3d();
        assert_approx_eq!(vector3d[0], 198.20, 1e-12);
        assert_approx_eq!(vector3d[1], 202.27, 1e-12);
        assert_approx_eq!(vector3d[2], 202.27, 1e-12);

        // Different syntaxes for bool values
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 8);
        assert!(frame[0].properties["bool"].expect_bool());
        assert!(frame[1].properties["bool"].expect_bool());
        assert!(frame[2].properties["bool"].expect_bool());
        assert!(frame[3].properties["bool"].expect_bool());
        assert!(!frame[4].properties["bool"].expect_bool());
        assert!(!frame[5].properties["bool"].expect_bool());
        assert!(!frame[6].properties["bool"].expect_bool());
        assert!(!frame[7].properties["bool"].expect_bool());

        assert_eq!(frame[0].properties["int"].expect_integer(), 33);
        assert_eq!(frame[0].properties["strings_0"].expect_str(), "bar");
        assert_eq!(frame[0].properties["strings_1"].expect_str(), "\"test\"");
    }

    #[test]
    fn read_whole_file() {
        let path = Path::new("./src/tests-data/xyz/helium.xyz");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 397);

        let mut frame = Frame::new();
        while let Some(next_frame) = trajectory.read().unwrap() {
            frame = next_frame;
        }
        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], -1.186_037, 1e-12);
        assert_approx_eq!(positions[0][1], 11.439_334, 1e-12);
        assert_approx_eq!(positions[0][2], 0.529_939, 1e-12);

        assert_approx_eq!(positions[124][0], 5.208_778, 1e-12);
        assert_approx_eq!(positions[124][1], 12.707_273, 1e-12);
        assert_approx_eq!(positions[124][2], 10.940_157, 1e-12);
    }
    #[test]
    fn various_files_formatting() {
        let path = Path::new("./src/tests-data/xyz/spaces.xyz");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);
        let frame = trajectory.read().unwrap().unwrap();
        let positions = frame.positions();

        assert_approx_eq!(positions[10][0], 0.833_6);
        assert_approx_eq!(positions[10][1], 0.300_6);
        assert_approx_eq!(positions[10][2], 0.496_8);
    }

    macro_rules! assert_read_at_fails {
        ($index:expr) => {
            let path = Path::new(BAD_EXTENDED);
            let mut trajectory = TrajectoryReader::open(&path).unwrap();
            trajectory.read_at($index).unwrap();
        };
    }

    const BAD_EXTENDED: &str = "./src/tests-data/xyz/bad_extended.xyz";

    #[test]
    #[should_panic(expected = "missing value for the atomic property")]
    fn read_bad_files0() {
        assert_read_at_fails!(0);
    }
    #[test]
    #[should_panic(expected = "failed to parse number")]
    fn read_bad_files1() {
        assert_read_at_fails!(1);
    }
    #[test]
    #[should_panic(expected = "missing value for the atomic property")]
    fn read_bad_files2() {
        assert_read_at_fails!(2);
    }
    #[test]
    #[should_panic(expected = "failed to parse integer")]
    fn read_bad_files3() {
        assert_read_at_fails!(3);
    }
    #[test]
    #[should_panic(expected = "missing value for the atomic property")]
    fn read_bad_files4() {
        assert_read_at_fails!(4);
    }
    #[test]
    #[should_panic(expected = "failed to parse z component")]
    fn read_bad_files5() {
        assert_read_at_fails!(5);
    }
    #[test]
    #[should_panic(expected = "missing value for the atomic property")]
    fn read_bad_files6() {
        assert_read_at_fails!(6);
    }
    #[test]
    #[should_panic(expected = "invalid boolean value: ok")]
    fn read_bad_files7() {
        assert_read_at_fails!(7);
    }
    #[test]
    #[should_panic(expected = "missing value for the atomic property")]
    fn read_bad_files8() {
        assert_read_at_fails!(8);
    }

    #[test]
    fn read_bad_atom_count() {
        let file = Builder::new().suffix(".xyz").tempfile().unwrap();
        for (content, message) in [
            ("hello\n\n", "expected the number of atoms, got 'hello'"),
            ("-1\n\n", "expected the number of atoms, got '-1'"),
            // the second frame starts too early
            ("1\n\nC 0 0 0\nO 0 0 0\n", "got 'O 0 0 0'"),
            ("18446744073709551615\n\n", "not enough lines"),
        ] {
            std::fs::write(file.path(), content).unwrap();
            let error = TrajectoryReader::open(file.path()).unwrap_err().to_string();
            assert!(error.contains(message), "{content}: {error}");
        }
    }

    #[test]
    fn parse_unitcell() {
        assert_eq!(
            super::XYZFormat::parse_unitcell("10 0 0 0 11 0 0 0 12").unwrap(),
            UnitCell::from_matrix([[10.0, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]]).unwrap()
        );
    }

    #[test]
    fn read_bad_lattice() {
        for (lattice, message) in [
            ("10 0 0 0 10 0 0 0 abc", "invalid value 'abc' in Lattice"),
            ("10 0 0 0 10 0", "expected 9 values in Lattice"),
            (
                "-10 0 0 0 10 0 0 0 10",
                "the matrix has a negative determinant",
            ),
            (
                "nan 0 0 0 10 0 0 0 10",
                "the matrix can not contain non-finite values",
            ),
        ] {
            let file = Builder::new().suffix(".xyz").tempfile().unwrap();
            std::fs::write(file.path(), format!("1\nLattice=\"{lattice}\"\nC 0 0 0\n")).unwrap();
            let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
            let error = trajectory.read().unwrap_err().to_string();
            assert!(error.contains(message), "{lattice}: {error}");
        }
    }

    const EXPECTED_CONTENT: &str = r#"4
Properties=species:S:1:pos:R:3:bool:L:1:double:R:1:string:S:1:vector:R:3 name="Test" stress="0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0"
A 1.0 2.0 3.0 T 10.0 atom_0 10.0 20.0 30.0
B 1.0 2.0 3.0 F 11.0 atom_1 11.0 21.0 31.0
C 1.0 2.0 3.0 T 12.0 atom_2 12.0 22.0 32.0
D 1.0 2.0 3.0 T 13.0 atom_2 13.0 23.0 33.0
6
Properties=species:S:1:pos:R:3 Lattice="12.0 0.0 0.0 0.0 13.0 0.0 0.0 0.0 14.0" direction="1.0 0.0 2.0" is_open=F name="Test" 'quotes"'=T "quotes'"=T speed=33.4 stress="0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0" "with space"=T
A 1.0 2.0 3.0
B 1.0 2.0 3.0
C 1.0 2.0 3.0
D 1.0 2.0 3.0
E 4.0 5.0 6.0
F 4.0 5.0 6.0
"#;
    #[test]
    fn test_xyz_file_contents() {
        let named_tmpfile = Builder::new()
            .prefix("temporary-xyz")
            .suffix(".xyz")
            .tempfile()
            .unwrap();

        // Write the expected content into the temp file
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        let mut frame = Frame::new();
        frame.properties.insert("name", "Test");
        frame.properties.insert("stress", [[0.0; 3]; 3]);
        let atom = Atom::with_symbol("A", "O");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        let atom = Atom::new("B");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        let atom = Atom::new("C");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        let atom = Atom::new("D");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);

        // atomic properties
        frame[0].properties.insert("string", "atom_0");
        frame[1].properties.insert("string", "atom_1");
        frame[2].properties.insert("string", "atom_2");
        frame[3].properties.insert("string", "atom_2");

        frame[0].properties.insert("bool", true);
        frame[1].properties.insert("bool", false);
        frame[2].properties.insert("bool", true);
        frame[3].properties.insert("bool", true);

        frame[0].properties.insert("double", 10.0);
        frame[1].properties.insert("double", 11.0);
        frame[2].properties.insert("double", 12.0);
        frame[3].properties.insert("double", 13.0);

        frame[0].properties.insert("vector", [10.0, 20.0, 30.0]);
        frame[1].properties.insert("vector", [11.0, 21.0, 31.0]);
        frame[2].properties.insert("vector", [12.0, 22.0, 32.0]);
        frame[3].properties.insert("vector", [13.0, 23.0, 33.0]);

        // not saved, bad property name
        frame[0].properties.insert("value with spaces", 0.0);
        frame[1].properties.insert("value with spaces", 0.0);
        frame[2].properties.insert("value with spaces", 0.0);
        frame[3].properties.insert("value with spaces", 0.0);

        // not saved, different types
        frame[0].properties.insert("value", 0.0);
        frame[1].properties.insert("value", "0.0");
        frame[2].properties.insert("value", false);
        frame[3].properties.insert("value", 0.0);

        trajectory.write(&frame).unwrap();

        frame.set_unit_cell(UnitCell::from_lengths([12.0, 13.0, 14.0]).unwrap());
        frame.properties.insert("is_open", false);
        frame.properties.insert("speed", 33.4);
        frame.properties.insert("direction", [1.0, 0.0, 2.0]);
        frame.properties.insert("with space", true);
        frame.properties.insert("quotes'", true);
        frame.properties.insert("quotes\"", true);

        // properties with two types of quotes are skipped
        frame.properties.insert("all_quotes'\"", true);

        let atom = Atom::new("E");
        frame.add_atom(atom, [4.0, 5.0, 6.0]);

        let atom = Atom::new("F");
        frame.add_atom(atom, [4.0, 5.0, 6.0]);

        trajectory.write(&frame).unwrap();

        let contents = std::fs::read_to_string(named_tmpfile.path()).unwrap();
        assert_eq!(contents, EXPECTED_CONTENT);
    }

    #[test]
    fn triclinic_cell_with_negative_values() {
        let mut matrix = [[0.0; 3]; 3];
        matrix[0][0] = 6.923_95;
        matrix[1][0] = -3.224_55;
        matrix[2][0] = 0.000_0;
        matrix[0][1] = 0.000_00;
        matrix[1][1] = 5.453_55;
        matrix[2][1] = 0.000_0;
        matrix[0][2] = 0.100_667;
        matrix[1][2] = -3.320_57;
        matrix[2][2] = 7.283_6;
        let mut frame = Frame::new();
        frame.set_unit_cell(UnitCell::from_matrix(matrix).unwrap());
        frame.resize(1).unwrap();

        let named_tmpfile = Builder::new()
            .prefix("triclinic-xyz")
            .suffix(".xyz")
            .tempfile()
            .unwrap();

        // Write the expected content into the temp file
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        trajectory.write(&frame).unwrap();

        let expected = r#"1
Properties=species:S:1:pos:R:3 Lattice="6.92395 0.0 0.100667 -3.22455 5.45355 -3.32057 0.0 0.0 7.2836"
X 0.0 0.0 0.0
"#;
        let contents = std::fs::read_to_string(named_tmpfile.path()).unwrap();
        assert_eq!(contents, expected);

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let read = trajectory.read().unwrap().unwrap();
        assert_eq!(read.unit_cell(), frame.unit_cell());
    }

    #[test]
    fn ignore_empty_property_name() {
        let file = Builder::new().suffix(".xyz").tempfile().unwrap();
        std::fs::write(
            file.path(),
            "1\nProperties=species:S:1:pos:R:3 =invalid kept=T\nH 1.0 4.0 2.3\n",
        )
        .unwrap();
        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 1);
        assert_eq!(frame.properties.len(), 1);
        assert_eq!(frame.properties.get("kept"), Some(&Property::Bool(true)));
    }

    #[test]
    fn skip_frame_properties_with_line_breaks() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        for (key, value) in [("value", "a\nb"), ("k\ney", "x"), ("kept", "a b")] {
            frame.properties.insert(key.to_string(), value.to_string());
        }

        let named_tmpfile = Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let read = trajectory.read().unwrap().unwrap();
        assert_eq!(read.len(), 1);
        assert_eq!(read.properties.len(), 1);
        assert_eq!(
            read.properties.get("kept"),
            Some(&Property::String("a b".to_string()))
        );
    }

    #[test]
    fn round_trip_quotes_in_frame_properties() {
        let properties = [
            ("single", "'"),
            ("quoted", "'quoted'"),
            ("a=b", "x"),
            ("double", "a\" Properties=b"),
        ];

        let mut frame = Frame::new();
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        for (key, value) in properties {
            frame.properties.insert(key.to_string(), value.to_string());
        }

        let named_tmpfile = Builder::new()
            .prefix("quotes-xyz")
            .suffix(".xyz")
            .tempfile()
            .unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        trajectory.write(&frame).unwrap();
        drop(trajectory);

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let read = trajectory.read().unwrap().unwrap();
        for (key, value) in properties {
            assert_eq!(
                read.properties.get(key),
                Some(&Property::String(value.to_string())),
                "property {key}"
            );
        }
    }

    #[test]
    fn string_value_with_both_kinds_of_quote() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        frame.properties.insert("title", "it's a \"quote\"");

        let file = Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "the value of the frame property 'title' contains both single and double quotes, it can not be written in extended XYZ format"
        );

        // nothing of the frame is in the file
        frame.properties.insert("title", "it's");
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();
        let contents = std::fs::read_to_string(file.path()).unwrap();
        assert_eq!(
            contents,
            "1\nProperties=species:S:1:pos:R:3 title=\"it's\"\nH 0.0 0.0 0.0\n"
        );
    }

    #[test]
    fn atomic_properties_follow_the_order_of_the_file() {
        // the columns are not in alphabetical order, neither between the
        // properties nor between the values of `many` (`many_10` < `many_2`)
        const CONTENT: &str = "1
Properties=species:S:1:pos:R:3:vel:R:3:tag:S:1:charge:R:1:many:R:11
O 0 0 0 1 2 3 abc -0.5 0 1 2 3 4 5 6 7 8 9 10
";
        let named_tmpfile = Builder::new().suffix(".xyz").tempfile().unwrap();
        std::fs::write(named_tmpfile.path(), CONTENT).unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        let properties = &frame[0].properties;
        assert_eq!(properties["vel"], Property::Vector3D([1.0, 2.0, 3.0]));
        assert_eq!(properties["tag"], Property::String("abc".to_string()));
        assert_eq!(properties["charge"], Property::Double(-0.5));
        for i in 0..11 {
            assert_eq!(
                properties[&format!("many_{i}")],
                Property::Double(f64::from(i))
            );
        }
    }

    /// Write a frame, and return the content of the file and the frame read back from it.
    fn write_and_read(frame: &Frame) -> (String, Frame) {
        let file = Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
        trajectory.write(frame).unwrap();
        trajectory.finish().unwrap();

        let content = std::fs::read_to_string(file.path()).unwrap();
        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        (content, trajectory.read().unwrap().unwrap())
    }

    #[test]
    fn frame_properties_with_vectors() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        let voigt = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        for (name, values) in [
            ("empty", vec![]),
            ("limits", vec![f64::NEG_INFINITY, f64::INFINITY]),
            ("stress", voigt.clone()),
            ("voigt", voigt.clone()),
        ] {
            frame.properties.insert(name, values);
        }

        let (content, read) = write_and_read(&frame);
        assert_eq!(
            content.lines().nth(1).unwrap(),
            "Properties=species:S:1:pos:R:3 empty=\"\" limits=\"-inf inf\" \
             stress=\"1.0 6.0 5.0 6.0 2.0 4.0 5.0 4.0 3.0\" voigt=\"1.0 2.0 3.0 4.0 5.0 6.0\""
        );
        for name in ["empty", "limits", "voigt"] {
            assert_eq!(read.properties[name], frame.properties[name], "{name}");
        }
        // xx, yy, zz, yz, xz, xy
        let stress = [[1.0, 6.0, 5.0], [6.0, 2.0, 4.0], [5.0, 4.0, 3.0]];
        assert_eq!(read.properties["stress"], stress.into());
    }

    #[test]
    fn atomic_properties_with_vectors_and_matrices() {
        let mut frame = Frame::new();
        for i in 0..2 {
            let start = f64::from(i) * 10.0;
            let mut atom = Atom::new("H");
            let matrix: [[f64; 3]; 3] = std::array::from_fn(|row| {
                std::array::from_fn(|column| start + (3 * column + row) as f64)
            });
            atom.properties.insert("matrix", matrix);
            atom.properties.insert("vector", vec![start, start + 0.5]);
            // not possible to save
            atom.properties.insert("empty", vec![]);
            let different_length = vec![0.0; 4 + i as usize];
            atom.properties.insert("different", different_length);
            // after the others, to notice if they have too few or too many columns
            atom.properties.insert("z", start - 1.0);
            frame.add_atom(atom, [0.0; 3]);
        }

        let (content, read) = write_and_read(&frame);
        assert_eq!(
            content,
            "2
Properties=species:S:1:pos:R:3:matrix:R:9:vector:R:2:z:R:1
H 0.0 0.0 0.0 0.0 1.0 2.0 3.0 4.0 5.0 6.0 7.0 8.0 0.0 0.5 -1.0
H 0.0 0.0 0.0 10.0 11.0 12.0 13.0 14.0 15.0 16.0 17.0 18.0 10.0 10.5 9.0
"
        );
        assert_eq!(read[1].properties["matrix_8"], 18.0.into());
        assert_eq!(read[1].properties["vector_1"], 10.5.into());
        assert_eq!(read[1].properties["z"], 9.0.into());
    }

    #[test]
    fn integer_atomic_properties() {
        let read = |content: &str| {
            let file = Builder::new().suffix(".xyz").tempfile().unwrap();
            std::fs::write(file.path(), content).unwrap();
            TrajectoryReader::open(file.path()).unwrap().read()
        };

        // the id can not be represented by a `f64`
        const CONTENT: &str = "1
Properties=species:S:1:pos:R:3:id:I:1:image:I:3:pair:I:2 step=5
O 0.0 0.0 0.0 9007199254740993 0 -1 2 7 -8
";
        let mut frame = read(CONTENT).unwrap().unwrap();
        let properties = &frame[0].properties;
        assert_eq!(properties["id"], Property::Integer(9_007_199_254_740_993));
        assert_eq!(properties["image"], Property::Vector3D([0.0, -1.0, 2.0]));
        assert_eq!(properties["pair_0"], Property::Integer(7));
        assert_eq!(properties["pair_1"], Property::Integer(-8));
        // the comment line does not have types
        assert_eq!(frame.properties["step"], Property::Double(5.0));

        frame.properties.insert("step", 5);
        let (content, _) = write_and_read(&frame);
        assert_eq!(
            content,
            "1
Properties=species:S:1:pos:R:3:id:I:1:image:R:3:pair_0:I:1:pair_1:I:1 step=5
O 0.0 0.0 0.0 9007199254740993 0.0 -1.0 2.0 7 -8
"
        );

        let error = read("1\nProperties=species:S:1:pos:R:3:id:I:1\nO 0 0 0 1.5\n").unwrap_err();
        assert!(error.to_string().contains("failed to parse integer '1.5'"));
    }

    #[test]
    fn property_count_larger_than_the_columns() {
        let file = Builder::new().suffix(".xyz").tempfile().unwrap();
        // the count is far larger than the number of columns
        let content = "1\nProperties=species:S:1:pos:R:3:bad:R:99999999999\nH 1 2 3 4 5\n";
        std::fs::write(file.path(), content).unwrap();

        let error = TrajectoryReader::open(file.path())
            .unwrap()
            .read()
            .unwrap_err();
        assert_eq!(
            error.message(),
            "missing value for the atomic property 'bad'"
        );
    }

    #[test]
    fn atom_name_with_whitespace() {
        let file = Builder::new().suffix(".xyz").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();

        // "C 1 10.0 9.0 8.0" would be read as an atom at [1.0, 10.0, 9.0]
        for name in ["C 1", " C", "C\t1", "C\n1", " "] {
            let mut frame = Frame::new();
            frame.add_atom(Atom::new("H"), [0.0; 3]);
            frame.add_atom(Atom::with_symbol(name, "C"), [10.0, 9.0, 8.0]);
            let error = trajectory.write(&frame).unwrap_err();
            assert!(error.message().contains("whitespace"), "{name:?}: {error}");
        }

        // nothing of the rejected frames is in the file
        let mut frame = Frame::new();
        frame.add_atom(Atom::with_symbol("O5'", "O"), [1.0; 3]);
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();
        let contents = std::fs::read_to_string(file.path()).unwrap();
        assert_eq!(
            contents,
            "1\nProperties=species:S:1:pos:R:3\nO5' 1.0 1.0 1.0\n"
        );
    }
}
