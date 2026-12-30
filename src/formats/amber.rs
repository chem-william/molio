// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::{
    atom::Atom,
    bond::BondOrder,
    error::{FormatError, FormatResult},
    frame::Frame,
    property::Property,
    residue::Residue,
    topology::Topology,
    unit_cell::{CellShape, UnitCell},
};
use core::f64;
use log::{debug, warn};
use mendeleev::Element;
use netcdf3::{
    Attribute, DataSet, DataType, FileReader, FileWriter, NC_FILL_F32, NC_FILL_F64, Variable,
    Version,
};
use std::{
    collections::HashMap,
    fs::{File, OpenOptions},
    io::{BufRead, BufReader, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
    str::FromStr,
};

#[derive(Debug)]
struct VariableWithScale {
    var: Variable,
    scale: f64,
}
#[derive(Debug, Default)]
struct Variables {
    coordinates: Option<VariableWithScale>,
    velocities: Option<VariableWithScale>,
    /// The lengths and the angles of the unit cell.
    cell: Option<(VariableWithScale, VariableWithScale)>,
    time: Option<VariableWithScale>,
}

/// Appends frames to an existing file.
#[derive(Debug)]
struct RecordWriter {
    file: File,
    /// Position of the first record in the file.
    begin: u64,
    num_records: usize,
    /// Position of each variable inside a record.
    offsets: HashMap<String, usize>,
    /// A record with only fill values, for the variables that are not in a frame.
    empty_record: Vec<u8>,
}

impl RecordWriter {
    fn open(path: &Path, reader: &FileReader) -> FormatResult<Self> {
        let mut file = OpenOptions::new().read(true).write(true).open(path)?;
        let data_set = reader.data_set();
        let begins = read_begins(&mut file, data_set, &reader.version())?;

        let (Some(num_records), Some(record_size), Some(begin)) = (
            data_set.num_records(),
            data_set.record_size(),
            begins.iter().map(|(_, begin)| *begin).min(),
        ) else {
            return Err(FormatError::Message(
                "can not append to a file without variables for each frame".to_string(),
            ));
        };

        // New frames would be written after a gap, which is then read as zeros
        let end = (num_records as u64).saturating_mul(record_size as u64);
        if file.metadata()?.len() < begin.saturating_add(end) {
            return Err(FormatError::Message(
                "can not append to a truncated file".to_string(),
            ));
        }

        let mut offsets = HashMap::new();
        let mut empty_record = vec![0; record_size];
        for (variable, variable_begin) in begins {
            let offset = (variable_begin - begin) as usize;
            let bytes = empty_record
                .get_mut(offset..offset.saturating_add(variable.chunk_size()))
                .ok_or(FormatError::Message(format!(
                    "invalid position for variable '{}'",
                    variable.name()
                )))?;
            match variable.data_type() {
                DataType::F32 => bytes.as_chunks_mut().0.fill(NC_FILL_F32.to_be_bytes()),
                DataType::F64 => bytes.as_chunks_mut().0.fill(NC_FILL_F64.to_be_bytes()),
                // AMBER only stores integers for replica exchange, these stay zero
                _ => {}
            }
            offsets.insert(variable.name().to_string(), offset);
        }

        Ok(Self {
            file,
            begin,
            num_records,
            offsets,
            empty_record,
        })
    }

    fn write(&mut self, frame: &Frame, variables: &Variables) -> FormatResult<()> {
        let mut record = self.empty_record.clone();
        let cell = frame.unit_cell();
        let time = frame_time(frame);

        if let Some(variable) = &variables.coordinates {
            self.set(&mut record, variable, frame.positions().as_flattened())?;
        }
        match (&variables.velocities, frame.velocities()) {
            (Some(variable), Some(values)) => {
                self.set(&mut record, variable, values.as_flattened())?;
            }
            (None, Some(_)) => warn!("this file has no velocities, they will not be saved"),
            _ => {}
        }
        match (&variables.time, time) {
            (Some(variable), Some(time)) => self.set(&mut record, variable, &[time])?,
            (None, Some(_)) => warn!("this file has no time, it will not be saved"),
            _ => {}
        }
        if let Some((lengths, angles)) = &variables.cell {
            self.set(&mut record, lengths, &cell.lengths())?;
            self.set(&mut record, angles, &cell.angles())?;
        } else if cell.shape() != CellShape::Infinite {
            warn!("this file has no variables for the unit cell, it will not be saved");
        }

        let position = self.begin + self.num_records as u64 * record.len() as u64;
        self.file.seek(SeekFrom::Start(position))?;
        self.file.write_all(&record)?;
        self.num_records += 1;
        Ok(())
    }

    /// Set the values of a variable in a record, in the units of the file.
    fn set(
        &self,
        record: &mut [u8],
        variable: &VariableWithScale,
        values: &[f64],
    ) -> FormatResult<()> {
        let VariableWithScale { var, scale } = variable;
        let bytes = match self.offsets.get(var.name()) {
            Some(offset) if var.chunk_len() == values.len() => &mut record[*offset..],
            _ => {
                return Err(FormatError::Message(format!(
                    "invalid dimensions for variable '{}'",
                    var.name()
                )));
            }
        };

        match var.data_type() {
            DataType::F32 => {
                for (bytes, value) in bytes.as_chunks_mut().0.iter_mut().zip(values) {
                    *bytes = ((value / scale) as f32).to_be_bytes();
                }
            }
            DataType::F64 => {
                for (bytes, value) in bytes.as_chunks_mut().0.iter_mut().zip(values) {
                    *bytes = (value / scale).to_be_bytes();
                }
            }
            _ => {
                return Err(FormatError::Message(
                    "invalid type for variable, expected f32/f64 data".to_string(),
                ));
            }
        }
        Ok(())
    }

    /// Update the number of records in the header, which is always at byte 4.
    fn finish(&mut self) -> FormatResult<()> {
        self.file.seek(SeekFrom::Start(4))?;
        self.file
            .write_all(&(self.num_records as u32).to_be_bytes())?;
        Ok(())
    }
}

/// Read the position of the first value of each record variable from the header,
/// as `netcdf3` does not give access to these.
fn read_begins<'a>(
    file: &mut File,
    data_set: &'a DataSet,
    version: &Version,
) -> FormatResult<Vec<(&'a Variable, u64)>> {
    // Names and attribute values are padded to a multiple of four bytes
    let name_size = |name: &str| 4 + name.len().next_multiple_of(4);
    let attributes_size = |attributes: Vec<&Attribute>| {
        let sizes = attributes.into_iter().map(|attribute| {
            let values = attribute.len() * attribute.data_type().size_of();
            name_size(attribute.name()) + 8 + values.next_multiple_of(4)
        });
        8 + sizes.sum::<usize>()
    };
    let begin_size = match version {
        Version::Classic => 4,
        Version::Offset64Bit => 8,
    };

    // magic and number of records, dimensions, attributes, start of the variables
    let dimensions = data_set.get_dims();
    let dimension_sizes = dimensions.iter().map(|d| name_size(&d.name()) + 4);
    let mut position =
        8 + (8 + dimension_sizes.sum::<usize>()) + attributes_size(data_set.get_global_attrs()) + 8;

    let mut begins = Vec::new();
    for variable in data_set.get_vars() {
        // name, dimensions, attributes, type and size come before the position
        position += name_size(variable.name())
            + (4 + 4 * variable.num_dims())
            + attributes_size(variable.get_attrs())
            + 8;
        let mut begin = [0; 8];
        file.seek(SeekFrom::Start(position as u64))?;
        file.read_exact(&mut begin[8 - begin_size..])?;
        position += begin_size;

        if variable.is_record_var() {
            begins.push((variable, u64::from_be_bytes(begin)));
        }
    }
    Ok(begins)
}

/// AMBER does not use the text codec traits. It is a dedicated binary
/// format entry point with its own owned state.
#[derive(Debug, Default)]
pub struct AMBERTrajFormat {
    reader: Option<FileReader>,
    variables: Variables,
    index: usize,
    file_title: String,
    n_atoms: usize,
    convention: Convention,
    file_path: PathBuf,
    /// Size of the file in bytes when it was opened.
    file_size: u64,
    /// `None` when reading, and for a new file until the first frame is written.
    writer: Option<RecordWriter>,

    topology: Option<Topology>,
    topology_checked: bool,
}

// TODO: probably this needs to go somewhere more general so it can be reused with other binary formats
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub(crate) enum FileMode {
    #[default]
    Read,
    Append,
}

/// Which AMBER `NetCDF` flavour the file uses.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub(crate) enum Convention {
    /// AMBER trajectory (multi-frame, unlimited `frame` dimension).
    #[default]
    Amber,
    /// AMBER restart (single snapshot, no `frame` dimension).
    Restart,
}

impl Convention {
    fn as_str(self) -> &'static str {
        match self {
            Convention::Amber => "AMBER",
            Convention::Restart => "AMBERRESTART",
        }
    }
}

enum NumericData {
    F32(Vec<f32>),
    F64(Vec<f64>),
}

fn read_values(
    file_reader: &mut FileReader,
    index: usize,
    convention: Convention,
    variable: &Variable,
    invalid_type_message: &str,
) -> FormatResult<NumericData> {
    let name = variable.name();
    match variable.data_type() {
        DataType::I8 | DataType::U8 | DataType::I16 | DataType::I32 => {
            Err(FormatError::Message(invalid_type_message.to_string()))
        }
        DataType::F32 => {
            let values = match convention {
                Convention::Amber => file_reader.read_record_f32(name, index)?,
                Convention::Restart => file_reader.read_var_f32(name)?,
            };
            Ok(NumericData::F32(values))
        }
        DataType::F64 => {
            let values = match convention {
                Convention::Amber => file_reader.read_record_f64(name, index)?,
                Convention::Restart => file_reader.read_var_f64(name)?,
            };
            Ok(NumericData::F64(values))
        }
    }
}

fn read_triplet(
    file_reader: &mut FileReader,
    index: usize,
    convention: Convention,
    variable: &VariableWithScale,
) -> FormatResult<[f64; 3]> {
    let values = read_values(
        file_reader,
        index,
        convention,
        &variable.var,
        "invalid type for variable, expected f32/f64 data",
    )?;
    let triplet = match &values {
        NumericData::F32(values) => values.first_chunk().map(|v: &[f32; 3]| v.map(f64::from)),
        NumericData::F64(values) => values.first_chunk().copied(),
    };
    triplet
        .map(|triplet| triplet.map(|value| variable.scale * value))
        .ok_or_else(|| {
            FormatError::Message(format!(
                "expected three values in the '{}' variable",
                variable.var.name()
            ))
        })
}

fn read_scalar(
    file_reader: &mut FileReader,
    index: usize,
    convention: Convention,
    variable: &VariableWithScale,
    invalid_type_message: &str,
) -> FormatResult<f64> {
    let values = read_values(
        file_reader,
        index,
        convention,
        &variable.var,
        invalid_type_message,
    )?;
    let value = match &values {
        NumericData::F32(values) => values.first().copied().map(f64::from),
        NumericData::F64(values) => values.first().copied(),
    };
    value.map(|value| variable.scale * value).ok_or_else(|| {
        FormatError::Message(format!(
            "expected a value in the '{}' variable",
            variable.var.name()
        ))
    })
}

fn read_array(
    file_reader: &mut FileReader,
    index: usize,
    convention: Convention,
    variable: &VariableWithScale,
    array: &mut [[f64; 3]],
) -> FormatResult<()> {
    match read_values(
        file_reader,
        index,
        convention,
        &variable.var,
        "invalid type for variable, expected f32/f64 data",
    )? {
        NumericData::F32(values) => {
            for (chunk, item) in values.as_chunks::<3>().0.iter().zip(array.iter_mut()) {
                item[0] = variable.scale * f64::from(chunk[0]);
                item[1] = variable.scale * f64::from(chunk[1]);
                item[2] = variable.scale * f64::from(chunk[2]);
            }
        }
        NumericData::F64(values) => {
            for (chunk, item) in values.as_chunks::<3>().0.iter().zip(array.iter_mut()) {
                item[0] = variable.scale * chunk[0];
                item[1] = variable.scale * chunk[1];
                item[2] = variable.scale * chunk[2];
            }
        }
    }

    Ok(())
}

fn validate_common(file_reader: &FileReader, convention: &str) -> FormatResult<()> {
    let data_set = file_reader.data_set();

    fn check_attr(data_set: &DataSet, attr: &str, expected_attr: &str) -> FormatResult<()> {
        let read_attr = data_set.get_global_attr(attr).ok_or(FormatError::Message(
            "expected a 'Conventions' attribute to be defined".to_string(),
        ))?;

        let read_attr = read_attr.get_as_string();

        if let Some(read_attr) = read_attr {
            if read_attr != expected_attr {
                return Err(FormatError::Message(format!(
                    "expected '{expected_attr}', got {read_attr}"
                )));
            }
        } else {
            return Err(FormatError::Message(
                "could not read attr as string".to_string(),
            ));
        }

        Ok(())
    }
    check_attr(data_set, "Conventions", convention)?;
    check_attr(data_set, "ConventionVersion", "1.0")?;

    if let Some(spatial) = file_reader.data_set().get_dim("spatial") {
        if spatial.size() != 3 {
            return Err(FormatError::Message(format!(
                "'spatial' dimension must have a size of 3, got {}",
                spatial.size()
            )));
        }
    } else {
        return Err(FormatError::Message(
            "missing 'spatial' dimension".to_string(),
        ));
    }

    file_reader
        .data_set()
        .get_dim("atom")
        .ok_or(FormatError::Message("missing 'atom' dimension".to_string()))?;

    if let Some(cell_spatial) = file_reader.data_set().get_dim("cell_spatial")
        && cell_spatial.size() != 3
    {
        return Err(FormatError::Message(format!(
            "'cell_spatial' dimension must have a size of 3, got {}",
            cell_spatial.size()
        )));
    }
    if let Some(cell_angular) = file_reader.data_set().get_dim("cell_angular")
        && cell_angular.size() != 3
    {
        return Err(FormatError::Message(format!(
            "'cell_angular' dimension must have a size of 3, got {}",
            cell_angular.size()
        )));
    }

    Ok(())
}

fn scale_for_distance(units: &str) -> f64 {
    match units.to_lowercase().as_str() {
        "angstroms" | "angstrom" | "a" => 1.0,
        "meters" | "meter" | "m" => 1e10,
        "centimeters" | "centimeter" | "cm" => 1e8,
        "micrometers" | "micrometer" | "µm" | "um" => 1e4,
        "nanometers" | "nanometer" | "nm" => 10.0,
        "bohrs" | "bohr" => 0.52918,
        unknown => {
            warn!("unknown unit ({unknown}) for distances");
            1.0
        }
    }
}

fn scale_for_velocity(units: &str) -> f64 {
    let lower_case = units.to_lowercase();

    let mut splitted = lower_case.split('/');
    if let Some(scale) = splitted.next()
        && let Some(time_unit) = splitted.next().as_mut()
    {
        let scale = scale_for_distance(scale);
        let time_unit = scale_for_time(time_unit);
        return scale / time_unit;
    }
    warn!("unknown unit ({units}) for velocities");
    1.0
}

fn scale_for_time(units: &str) -> f64 {
    match units.to_lowercase().as_str() {
        // nothing to do for picoseconds
        "picoseconds" | "picosecond" | "ps" => 1.0,
        "femtoseconds" | "femtosecond" | "fs" => 1e-3,
        "nanoseconds" | "nanosecond" | "ns" => 1e3,
        "microseconds" | "microsecond" | "µs" | "us" => 1e6,
        "seconds" | "second" | "s" => 1e12,
        unknown => {
            warn!("unknown unit ({unknown}) for time");
            1.0
        }
    }
}

fn scale_for_angle(units: &str) -> f64 {
    match units.to_lowercase().as_str() {
        "" | "degrees" | "degree" => 1.0,
        "radians" | "radian" => 180.0 / f64::consts::PI,
        unknown => {
            warn!("unknown unit ({unknown}) for angles");
            1.0
        }
    }
}

/// Pairs `variable` with the factor that converts its values to the units of
/// molio. `unit_scale` gives the factor for the `units` attribute of the
/// variable, and `what` names the values in the logs.
fn scaled_variable(
    variable: &Variable,
    what: &str,
    unit_scale: fn(&str) -> f64,
) -> FormatResult<VariableWithScale> {
    let mut scale = scale_factor(variable)?;
    if let Some(units) = variable.get_attr_as_string("units") {
        scale *= unit_scale(&units);
    } else {
        debug!("not scaling {what}");
    }
    Ok(VariableWithScale {
        var: variable.clone(),
        scale,
    })
}

fn scale_factor(variable: &Variable) -> FormatResult<f64> {
    if let Some(scale) = variable
        .get_attr_f32("scale_factor")
        .and_then(|scale| scale.first().copied())
    {
        return Ok(f64::from(scale));
    }

    if let Some(scale) = variable
        .get_attr_f64("scale_factor")
        .and_then(|scale| scale.first().copied())
    {
        return Ok(scale);
    }

    if variable.get_attr("scale_factor").is_some() {
        return Err(FormatError::Message(format!(
            "scale_factor attribute for '{}' must be a floating point value",
            variable.name()
        )));
    }

    Ok(1.0)
}

#[derive(Copy, Debug, Clone)]
#[expect(dead_code)]
enum FortranFormat {
    Char { width: u16, repeat: u16 },
    Int { width: u16, repeat: u16 },
    Real { width: u16, repeat: u16 },
}

/// The sections of a parm7 file that are read, see https://ambermd.org/prmtop.pdf
#[derive(Copy, Clone, Debug)]
enum Section {
    Title,
    Pointers,
    AtomName,
    Charge,
    AtomicNumber,
    Mass,
    ResidueLabel,
    ResiduePointer,
    BondsIncHydrogen,
    BondsWithoutHydrogen,
    /// A known section that is not used.
    Ignored,
}

impl FromStr for Section {
    type Err = FormatError;

    fn from_str(value: &str) -> FormatResult<Self> {
        match value {
            "TITLE" => Ok(Section::Title),
            "POINTERS" => Ok(Section::Pointers),
            "ATOM_NAME" => Ok(Section::AtomName),
            "CHARGE" => Ok(Section::Charge),
            "ATOMIC_NUMBER" => Ok(Section::AtomicNumber),
            "MASS" => Ok(Section::Mass),
            "RESIDUE_LABEL" => Ok(Section::ResidueLabel),
            "RESIDUE_POINTER" => Ok(Section::ResiduePointer),
            "BONDS_INC_HYDROGEN" => Ok(Section::BondsIncHydrogen),
            "BONDS_WITHOUT_HYDROGEN" => Ok(Section::BondsWithoutHydrogen),
            "ATOM_TYPE_INDEX"
            | "NUMBER_EXCLUDED_ATOMS"
            | "NONBONDED_PARM_INDEX"
            | "BOND_FORCE_CONSTANT"
            | "BOND_EQUIL_VALUE"
            | "ANGLE_FORCE_CONSTANT"
            | "ANGLE_EQUIL_VALUE"
            | "DIHEDRAL_FORCE_CONSTANT"
            | "DIHEDRAL_PERIODICITY"
            | "DIHEDRAL_PHASE"
            | "SCEE_SCALE_FACTOR"
            | "SCNB_SCALE_FACTOR"
            | "SOLTY"
            | "LENNARD_JONES_ACOEF"
            | "LENNARD_JONES_BCOEF"
            | "ANGLES_INC_HYDROGEN"
            | "ANGLES_WITHOUT_HYDROGEN"
            | "DIHEDRALS_INC_HYDROGEN"
            | "DIHEDRALS_WITHOUT_HYDROGEN"
            | "EXCLUDED_ATOMS_LIST"
            | "HBOND_ACOEF"
            | "HBOND_BCOEF"
            | "HBCUT"
            | "AMBER_ATOM_TYPE"
            | "TREE_CHAIN_CLASSIFICATION"
            | "JOIN_ARRAY"
            | "IROTAT"
            | "SOLVENT_POINTERS"
            | "ATOMS_PER_MOLECULE"
            | "BOX_DIMENSIONS"
            | "CAP_INFO"
            | "CAP_INFO2"
            | "RADIUS_SET"
            | "RADII"
            | "IPOL"
            | "SCREEN"
            | "POLARIZABILITY" => Ok(Section::Ignored),
            unknown_section => Err(FormatError::Message(format!(
                "this section has not yet been implemented: {unknown_section}"
            ))),
        }
    }
}

/// Get the symbol of an element, or an empty string if there is no element with this number.
fn symbol_from_atomic_number(n: i64) -> &'static str {
    n.checked_sub(1)
        .and_then(|i| usize::try_from(i).ok())
        .and_then(|i| Element::list().get(i))
        .map_or("", Element::symbol)
}

/// Standard atomic weights and symbols of all elements, ordered by atomic number.
fn atomic_weights() -> impl Iterator<Item = (f64, &'static str)> {
    Element::iter().map(|element| (f64::from(element.atomic_weight()), element.symbol()))
}

/// Largest difference between a mass and the atomic weight of its element.
const MASS_TOLERANCE: f64 = 0.2;

/// Find the element of an atom from its name and mass.
///
/// The name alone is ambiguous (`CA` is an alpha carbon or calcium), and so is the mass when
/// hydrogen mass repartitioning moved mass from the heavy atoms to their hydrogens (a nitrogen with
/// one hydrogen weighs as much as a carbon). The name gives the possible elements and the mass
/// decides between them. If none of them fits, only the mass is used.
fn guess_symbol(name: &str, mass: f64) -> &'static str {
    // some hydrogens are named like `1HB`
    let name = name.trim_start_matches(|c: char| c.is_ascii_digit());
    atomic_weights()
        .filter(|(weight, symbol)| {
            name.get(..symbol.len())
                .is_some_and(|prefix| prefix.eq_ignore_ascii_case(symbol))
                && is_possible_mass(symbol, *weight, mass)
        })
        .min_by(|a, b| (a.0 - mass).abs().total_cmp(&(b.0 - mass).abs()))
        .map_or_else(|| symbol_from_mass(mass), |(_, symbol)| symbol)
}

/// Check if an atom of the given element can have this mass, with or without hydrogen mass
/// repartitioning.
fn is_possible_mass(symbol: &str, weight: f64, mass: f64) -> bool {
    // Hydrogens are made at most four times heavier, so each takes up to 3.024 from its heavy atom.
    const MAX_SHIFT: f64 = 3.024;
    let (lost, gained) = match symbol {
        "H" => (0.0, MAX_SHIFT),
        // a hydrogen named `HE` can weigh 4.0 or 4.032, so helium must match closely
        "He" => return (mass - weight).abs() < 0.002,
        "B" | "C" | "N" | "Si" => (3.0 * MAX_SHIFT, 0.0),
        "O" | "P" | "S" => (2.0 * MAX_SHIFT, 0.0),
        _ => (0.0, 0.0),
    };
    (weight - lost - MASS_TOLERANCE..=weight + gained + MASS_TOLERANCE).contains(&mass)
}

/// Find the element with the closest atomic weight.
fn symbol_from_mass(mass: f64) -> &'static str {
    atomic_weights()
        .min_by(|a, b| (a.0 - mass).abs().total_cmp(&(b.0 - mass).abs()))
        .filter(|(weight, _)| (weight - mass).abs() <= MASS_TOLERANCE)
        .map_or("", |(_, symbol)| symbol)
}

impl AMBERTrajFormat {
    fn read_cell(&mut self) -> FormatResult<Option<UnitCell>> {
        let Some((cell_lengths, cell_angles)) = &self.variables.cell else {
            return Ok(None);
        };
        let reader = self
            .reader
            .as_mut()
            .expect("reader should've been initialized");

        let lengths = read_triplet(reader, self.index, self.convention, cell_lengths)?;
        let angles = read_triplet(reader, self.index, self.convention, cell_angles)?;

        Ok(Some(UnitCell::from_lengths_angles(lengths, angles)?))
    }

    pub(crate) fn open(path: &Path, mode: FileMode, convention: Convention) -> FormatResult<Self> {
        // Other files that can not be opened might be damaged, do not overwrite them
        let file_size = std::fs::metadata(path).map_or(0, |metadata| metadata.len());
        if mode == FileMode::Append && file_size == 0 {
            return Ok(Self {
                file_path: path.to_path_buf(),
                convention,
                ..Default::default()
            });
        }

        let file_reader = FileReader::open(path)?;

        validate_common(&file_reader, convention.as_str())?;

        let file_title = file_reader
            .data_set()
            .get_global_attr_as_string("title")
            .unwrap_or_default();

        let n_atoms = file_reader
            .data_set()
            .get_dim("atom")
            .expect("we just just validated that 'atom' exists")
            .size();

        // Get the variables actually defined in the file
        let data_set = file_reader.data_set();
        let coordinates = if let Some(coordinates) = data_set.get_var("coordinates") {
            Some(scaled_variable(
                coordinates,
                "coordinates",
                scale_for_distance,
            )?)
        } else {
            warn!("the coordinates variable is not defined in this file.");
            None
        };

        let velocities = if let Some(velocities) = data_set.get_var("velocities") {
            Some(scaled_variable(
                velocities,
                "velocities",
                scale_for_velocity,
            )?)
        } else {
            debug!("the velocities variable is not defined in this file.");
            None
        };

        let cell = match (
            data_set.get_var("cell_lengths"),
            data_set.get_var("cell_angles"),
        ) {
            (Some(lengths), Some(angles)) => Some((
                scaled_variable(lengths, "cell lengths", scale_for_distance)?,
                scaled_variable(angles, "cell angles", scale_for_angle)?,
            )),
            (Some(_), None) => {
                return Err(FormatError::Message(
                    "cell_lengths requires cell_angles to be defined".to_string(),
                ));
            }
            (None, _) => None,
        };

        let time = if let Some(time) = data_set.get_var("time") {
            Some(scaled_variable(time, "time", scale_for_time)?)
        } else {
            debug!("the time variable is not defined in this file.");
            None
        };

        let variables = Variables {
            coordinates,
            velocities,
            cell,
            time,
        };
        let writer = match mode {
            FileMode::Read => None,
            FileMode::Append => Some(RecordWriter::open(path, &file_reader)?),
        };
        let format = AMBERTrajFormat {
            reader: Some(file_reader),
            file_title,
            variables,
            n_atoms,
            convention,
            file_path: path.to_path_buf(),
            file_size,
            writer,
            ..Default::default()
        };

        Ok(format)
    }

    pub fn create(path: &Path) -> FormatResult<Self> {
        Ok(Self {
            file_path: path.to_path_buf(),
            ..Default::default()
        })
    }

    pub fn read(&mut self) -> FormatResult<Frame> {
        let frame = self.read_current();
        self.index += 1;

        frame
    }

    /// Reads the frame at `index`. The next call to [`Self::read`] returns
    /// the frame after it.
    pub fn read_at(&mut self, index: usize) -> FormatResult<Frame> {
        self.index = index;
        self.read()
    }

    fn topology(&mut self) -> FormatResult<Option<&Topology>> {
        if !self.topology_checked {
            self.topology = self.read_topology_file()?;
            self.topology_checked = true;
        }

        Ok(self.topology.as_ref())
    }

    /// Checks that the file is large enough for the atoms of a frame.
    ///
    /// The atom count is a dimension in the header, and a damaged file can
    /// claim billions of atoms. This is checked before a frame of that size is
    /// allocated.
    fn check_atom_count(&self) -> FormatResult<()> {
        // The values of an atom are at least three `f32`
        const BYTES_PER_ATOM: u64 = 12;

        if (self.n_atoms as u64).saturating_mul(BYTES_PER_ATOM) > self.file_size {
            return Err(FormatError::Message(format!(
                "the file is too small ({} bytes) for the {} atoms of its 'atom' dimension",
                self.file_size, self.n_atoms
            )));
        }

        Ok(())
    }

    /// Reads the frame at `self.index`.
    fn read_current(&mut self) -> FormatResult<Frame> {
        let unit_cell = self.read_cell()?;
        self.check_atom_count()?;

        let n_atoms = self.n_atoms;
        let mut frame = if let Some(topology) = self.topology()? {
            if topology.len() != n_atoms {
                return Err(FormatError::Message(format!(
                    "the topology contains {} atoms, but the frame contains {n_atoms} atoms",
                    topology.len(),
                )));
            }
            // `Frame::resize` would create atoms only to replace them
            Frame::from_topology(topology.clone())
        } else {
            let mut frame = Frame::new();
            frame.resize(n_atoms)?;
            frame
        };

        if let Some(unit_cell) = unit_cell {
            frame.set_unit_cell(unit_cell);
        }

        if !self.file_title.is_empty() {
            frame.properties.insert("name", self.file_title.clone());
        }

        let convention = self.convention;
        let index = self.index;
        let reader = self
            .reader
            .as_mut()
            .expect("reader should've been initialized");
        if let Some(coordinates) = self.variables.coordinates.as_ref() {
            read_array(
                reader,
                index,
                convention,
                coordinates,
                frame.positions_mut(),
            )?;
        }

        if let Some(velocities) = self.variables.velocities.as_ref() {
            frame.add_velocities();
            read_array(
                reader,
                index,
                convention,
                velocities,
                frame.velocities_mut().expect("just resized velocities"),
            )?;
        }

        if let Some(time) = self.variables.time.as_ref() {
            let time_value = read_scalar(
                reader,
                index,
                convention,
                time,
                "invalid type for time variable",
            )?;
            frame.properties.insert("time", time_value);
        }

        Ok(frame)
    }

    fn read_format(substring: &str) -> Option<FortranFormat> {
        let bytes = substring.as_bytes();
        let mut i = 0;

        let mut repeat: u16 = 0;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            repeat = repeat
                .checked_mul(10)?
                .checked_add(u16::from(bytes[i] - b'0'))?;
            i += 1;
        }
        if i == 0 || i >= bytes.len() {
            return None;
        }

        let kind = bytes[i] as char;
        i += 1;

        let start = i;
        let mut width: u16 = 0;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            width = width
                .checked_mul(10)?
                .checked_add(u16::from(bytes[i] - b'0'))?;
            i += 1;
        }

        if kind == 'e' || kind == 'E' {
            // TODO: handle the rest of the float here?
        } else if start == i || i != bytes.len() {
            return None;
        }
        if width == 0 {
            return None;
        }

        match kind {
            'a' | 'A' => Some(FortranFormat::Char { width, repeat }),
            'i' | 'I' => Some(FortranFormat::Int { width, repeat }),
            'e' | 'E' => Some(FortranFormat::Real { width, repeat }),
            _newkind => None,
        }
    }

    fn read_section<T: FromStr>(
        line_buffer: &mut String,
        reader: &mut BufReader<File>,
        width: usize,
    ) -> FormatResult<(bool, Vec<T>)> {
        let mut data_vec: Vec<T> = Vec::new();

        while reader
            .read_line(line_buffer)
            .map_err(|e| FormatError::Message(e.to_string()))?
            > 0
        {
            if line_buffer.contains("%FLAG") {
                return Ok((false, data_vec));
            }

            let trimmed = line_buffer.trim_end_matches(['\n', '\r']);
            for i in (0..trimmed.len()).step_by(width) {
                if i + width > trimmed.len() {
                    break;
                }
                data_vec.push(
                    trimmed
                        .get(i..i + width)
                        .and_then(|field| field.trim_ascii().parse::<T>().ok())
                        .ok_or_else(|| FormatError::Message("failed to parse field".to_string()))?,
                );
            }
            line_buffer.clear();
        }

        Ok((!line_buffer.contains("%FLAG"), data_vec))
    }

    fn read_topology_file(&self) -> FormatResult<Option<Topology>> {
        // This implementation is based on the documentation at https://ambermd.org/prmtop.pdf
        let mut topology = Topology::default();
        topology.reserve(self.n_atoms);

        let prmtop_path = self.file_path.with_extension("parm7");
        if !prmtop_path.exists() {
            return Ok(None);
        }
        // an I/O error would be reported with the path of the trajectory
        let file = File::open(&prmtop_path).map_err(|e| {
            FormatError::Message(format!(
                "can not open the topology file `{}`: {e}",
                prmtop_path.display()
            ))
        })?;
        let mut reader = BufReader::with_capacity(64 * 1024, file);

        let mut line = String::new();
        // The first line is the version string
        reader
            .read_line(&mut line)
            .map_err(|e| FormatError::Message(e.to_string()))?;
        if !line.starts_with("%VERSION") {
            return Err(FormatError::Message(
                "expected '%VERSION' header in parm7 file".to_string(),
            ));
        }
        line.clear();
        let mut end = false;
        // If the topology file has a %FLAG TITLE then it is an AMBER topology.
        // If it has a %FLAG CTITLE instead, then it is a chamber topology
        let mut already_read_flag_header = false;
        let mut residue_labels: Option<Vec<String>> = None;
        let mut residue_pointers: Option<Vec<u64>> = None;
        let mut has_pointers = false;
        let mut atom_names: Option<Vec<String>> = None;
        let mut charges: Option<Vec<f64>> = None;
        let mut atomic_numbers: Option<Vec<i64>> = None;
        let mut bonds_h: Option<Vec<usize>> = None;
        let mut bonds_noh: Option<Vec<usize>> = None;
        let mut masses: Option<Vec<f64>> = None;
        while !end {
            // First line is the type of section
            if !already_read_flag_header {
                let bytes = reader
                    .read_line(&mut line)
                    .map_err(|e| FormatError::Message(e.to_string()))?;
                if bytes == 0 {
                    break;
                }
            }
            if !line.starts_with("%FLAG ") {
                return Err(FormatError::Message(format!(
                    "expected '%FLAG' line, got: {line}"
                )));
            }
            let section_name = line[6..].trim_ascii();
            let Ok(section) = section_name.parse::<Section>() else {
                debug!("skipping unknown parm7 section: {section_name}");
                end = Self::skip_section(&mut line, &mut reader, &mut already_read_flag_header);
                continue;
            };
            line.clear();

            // Second line is the format of the section.
            reader
                .read_line(&mut line)
                .map_err(|e| FormatError::Message(e.to_string()))?;
            let fortran_format = if let Some(fmt_str) = line
                .strip_prefix("%FORMAT(")
                .and_then(|fmt_str| fmt_str.trim_ascii_end().strip_suffix(')'))
            {
                if let Some(f) = Self::read_format(fmt_str) {
                    f
                } else {
                    debug!("unrecognised Fortran format '{fmt_str}', skipping section");
                    end = Self::skip_section(&mut line, &mut reader, &mut already_read_flag_header);
                    continue;
                }
            } else {
                return Err(FormatError::Message(format!(
                    "expected '%FORMAT(...)' line, got: {line}"
                )));
            };

            // Read the values of a section into `$target`, if it has the expected format.
            macro_rules! read_into {
                ($format:ident, $target:ident) => {
                    if let FortranFormat::$format { width, .. } = fortran_format {
                        let (at_end, values) =
                            Self::read_section(&mut line, &mut reader, width as usize)?;
                        end = at_end;
                        already_read_flag_header = !at_end;
                        $target = Some(values);
                    }
                };
            }

            // now the data of the section starts
            line.clear();
            match section {
                // for now, we skip the title
                Section::Title => {
                    reader
                        .read_line(&mut line)
                        .map_err(|e| FormatError::Message(e.to_string()))?;
                    line.clear();
                }
                Section::Pointers => {
                    let mut values = Vec::with_capacity(32);

                    if let FortranFormat::Int { width, repeat } = fortran_format {
                        let width = width as usize;
                        let repeat = repeat as usize;

                        for _ in 0..3 {
                            reader
                                .read_line(&mut line)
                                .map_err(|e| FormatError::Message(e.to_string()))?;
                            let trimmed_line = line.trim_end();
                            for i in 0..repeat {
                                values.push(
                                    trimmed_line
                                        .get(i * width..i * width + width)
                                        .and_then(|s| s.trim_ascii().parse::<u64>().ok())
                                        .ok_or_else(|| {
                                            FormatError::Message(
                                                "failed to parse POINTERS value".to_string(),
                                            )
                                        })?,
                                );
                            }
                            line.clear();
                        }
                        // special-case the last line of pointers: it might hold one or two numbers
                        reader
                            .read_line(&mut line)
                            .map_err(|e| FormatError::Message(e.to_string()))?;
                        let trimmed_line = line.trim_end();
                        for i in 0..2 {
                            if let Some(value) = trimmed_line
                                .get(i * width..i * width + width)
                                .and_then(|s| s.trim_ascii().parse::<u64>().ok())
                            {
                                values.push(value);
                            }
                        }
                    }
                    line.clear();

                    // the first value is the number of atoms
                    if values.first() != Some(&(self.n_atoms as u64)) {
                        return Err(FormatError::Message(format!(
                            "the parm7 file should contain {} atoms like the trajectory, but its POINTERS are {values:?}",
                            self.n_atoms
                        )));
                    }
                    has_pointers = true;
                }
                Section::AtomName => read_into!(Char, atom_names),
                Section::Charge => read_into!(Real, charges),
                Section::AtomicNumber => read_into!(Int, atomic_numbers),
                Section::Mass => read_into!(Real, masses),
                Section::ResidueLabel => read_into!(Char, residue_labels),
                Section::ResiduePointer => read_into!(Int, residue_pointers),
                Section::BondsIncHydrogen => read_into!(Int, bonds_h),
                Section::BondsWithoutHydrogen => read_into!(Int, bonds_noh),
                Section::Ignored => {
                    end = Self::skip_section(&mut line, &mut reader, &mut already_read_flag_header);
                }
            }
        }

        if !has_pointers {
            return Err(FormatError::Message(
                "the parm7 file has no POINTERS section".to_string(),
            ));
        }
        for (section, len) in [
            ("ATOMIC_NUMBER", atomic_numbers.as_ref().map(Vec::len)),
            ("MASS", masses.as_ref().map(Vec::len)),
            ("CHARGE", charges.as_ref().map(Vec::len)),
        ] {
            if let Some(len) = len
                && len < self.n_atoms
            {
                return Err(FormatError::Message(format!(
                    "the {section} section of the parm7 file has {len} values for {} atoms",
                    self.n_atoms
                )));
            }
        }

        for i in 0..self.n_atoms {
            let name = atom_names
                .as_ref()
                .and_then(|v| v.get(i))
                .map(|s| s.trim().to_string())
                .unwrap_or_default();

            let symbol = if let Some(ref nums) = atomic_numbers {
                symbol_from_atomic_number(nums[i]).to_string()
            } else if let Some(ref m) = masses {
                guess_symbol(&name, m[i]).to_string()
            } else {
                name.clone()
            };

            let mut atom = Atom::with_symbol(&name, &symbol);
            if let Some(ref m) = masses {
                atom.mass = m[i];
            }
            if let Some(charges) = charges.as_ref() {
                atom.charge = charges[i] * 0.054_877_8;
            }
            topology.add_atom(atom);
        }

        if let Some(residue_labels) = residue_labels
            && let Some(residue_pointers) = residue_pointers
        {
            // AMBER residue pointers are 1-based. The end of residue i is the
            // start of residue i+1; for the last residue it is NATOM+1.
            let atoms_end = self.n_atoms as u64 + 1;
            for (i, label) in residue_labels.iter().enumerate() {
                let start = residue_pointers.get(i).copied().unwrap_or(0);
                let end = residue_pointers.get(i + 1).copied().unwrap_or(atoms_end);
                if start == 0 || end < start || end > atoms_end {
                    return Err(FormatError::Message(format!(
                        "invalid RESIDUE_POINTER for residue {} in the parm7 file",
                        i + 1
                    )));
                }
                let mut residue = Residue::new(label);
                residue.id = Some(i as i64 + 1);
                for id in start..end {
                    residue.add_atom((id - 1) as usize);
                }
                topology.add_residue(residue)?;
            }
        }

        let all_bonds: Vec<usize> = bonds_h.into_iter().chain(bonds_noh).flatten().collect();
        let (bonds, rest) = all_bonds.as_chunks::<3>();
        if !rest.is_empty() {
            return Err(FormatError::Message(
                "the bonds in the parm7 file should have three values each".to_string(),
            ));
        }
        for bond in bonds {
            // AMBER encodes atom indices as atom_index * 3 + 1 (FORTRAN coordinate array offset).
            // as indices are 1-based, we omit the +1 -1.
            let from = bond[0] / 3;
            let to = bond[1] / 3;
            topology.add_bond(from, to, BondOrder::Unknown)?;
        }

        Ok(Some(topology))
    }

    fn skip_section(
        line_buffer: &mut String,
        file_reader: &mut BufReader<File>,
        already_read_flag: &mut bool,
    ) -> bool {
        while file_reader.read_line(line_buffer).unwrap_or(0) > 0 {
            if line_buffer.contains("%FLAG") {
                *already_read_flag = true;
                return false;
            }
            line_buffer.clear();
        }

        // we reached EOF
        true
    }

    pub fn len(&self) -> FormatResult<usize> {
        match self.convention {
            Convention::Restart => Ok(1),
            Convention::Amber => self
                .reader
                .as_ref()
                .expect("we should have init reader")
                .data_set()
                .num_records()
                .ok_or(FormatError::Message(
                    "expected unlimited 'frame' dimension to be defined".to_string(),
                )),
        }
    }

    pub fn write(&mut self, frame: &Frame) -> FormatResult<()> {
        if self.writer.is_none() {
            let path = self.file_path.clone();
            create_file(&path, frame)?;
            *self = Self::open(&path, FileMode::Append, self.convention)?;
        }

        if frame.len() != self.n_atoms {
            return Err(FormatError::Message(format!(
                "this file can only write frames with {} atoms, but the frame contains {} atoms",
                self.n_atoms,
                frame.len()
            )));
        }

        self.writer
            .as_mut()
            .expect("the file was just opened")
            .write(frame, &self.variables)
    }

    pub fn finish(&mut self) -> FormatResult<()> {
        self.writer.as_mut().map_or(Ok(()), RecordWriter::finish)
    }
}

/// The "time" property of `frame`, if it is a number.
fn frame_time(frame: &Frame) -> Option<f64> {
    match *frame.properties.get("time")? {
        Property::Double(time) => Some(time),
        Property::Integer(time) => Some(time as f64),
        _ => None,
    }
}

/// Create a file without frames, with the variables needed to store `frame`.
fn create_file(path: &Path, frame: &Frame) -> FormatResult<()> {
    let mut data_set = DataSet::new();
    data_set.add_global_attr_string("Conventions", "AMBER")?;
    data_set.add_global_attr_string("ConventionVersion", "1.0")?;
    data_set.add_global_attr_string("program", "molio")?;
    data_set.add_global_attr_string("programVersion", env!("CARGO_PKG_VERSION"))?;

    if let Some(Property::String(title)) = frame.properties.get("name")
        && !title.is_empty()
    {
        data_set.add_global_attr_string("title", title)?;
    }

    data_set.set_unlimited_dim("frame", 0)?;
    data_set.add_fixed_dim("spatial", 3)?;
    data_set.add_fixed_dim("atom", frame.len())?;
    data_set.add_fixed_dim("cell_spatial", 3)?;
    data_set.add_fixed_dim("cell_angular", 3)?;
    data_set.add_fixed_dim("label", 5)?;

    data_set.add_var_u8("spatial", &["spatial"])?;
    data_set.add_var_u8("cell_spatial", &["cell_spatial"])?;
    data_set.add_var_u8("cell_angular", &["cell_angular", "label"])?;

    if frame_time(frame).is_some() {
        data_set.add_var_f32("time", &["frame"])?;
        data_set.add_var_attr_string("time", "units", "picosecond")?;
    }

    data_set.add_var_f32("coordinates", &["frame", "atom", "spatial"])?;
    data_set.add_var_attr_string("coordinates", "units", "angstrom")?;

    data_set.add_var_f32("cell_lengths", &["frame", "cell_spatial"])?;
    data_set.add_var_attr_string("cell_lengths", "units", "angstrom")?;

    data_set.add_var_f32("cell_angles", &["frame", "cell_angular"])?;
    data_set.add_var_attr_string("cell_angles", "units", "degree")?;

    if frame.velocities().is_some() {
        data_set.add_var_f32("velocities", &["frame", "atom", "spatial"])?;
        data_set.add_var_attr_string("velocities", "units", "angstrom/picosecond")?;
    }

    let mut writer = FileWriter::open(path)?;
    writer.set_def(&data_set, Version::Offset64Bit, 0)?;
    writer.write_var_u8("spatial", b"xyz")?;
    writer.write_var_u8("cell_spatial", b"abc")?;
    writer.write_var_u8("cell_angular", b"alphabeta gamma")?;
    writer.close()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use assert_approx_eq::assert_approx_eq;
    use netcdf3::{DataSet, FileReader, FileWriter, Version};
    use tempfile::Builder;

    use super::{guess_symbol, symbol_from_atomic_number};
    use crate::{
        atom::Atom,
        bond::Bond,
        frame::Frame,
        trajectory::{TrajectoryReader, TrajectoryWriter},
        unit_cell::{CellShape, UnitCell},
    };

    #[test]
    fn distance_unit_scale_factors() {
        use super::{scale_for_distance, scale_for_velocity};

        assert_approx_eq!(scale_for_distance("angstrom"), 1.0);
        assert_approx_eq!(scale_for_distance("nm"), 10.0);
        assert_approx_eq!(scale_for_distance("nanometers"), 10.0);
        assert_approx_eq!(scale_for_distance("um"), 1e4);
        assert_approx_eq!(scale_for_velocity("nm/ps"), 10.0);
    }

    #[test]
    fn read_files_in_netcdf_format() {
        let path = Path::new("./src/tests-data/netcdf/water.nc");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.len(), 297);

        assert_eq!(frame.properties.get("name"), None);

        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 0.4172_191, 1e-4);
        assert_approx_eq!(positions[0][1], 8.303_366, 1e-4);
        assert_approx_eq!(positions[0][2], 11.737_17, 1e-4);

        assert_approx_eq!(positions[296][0], 6.664_049, 1e-4);
        assert_approx_eq!(positions[296][1], 11.614_18, 1e-4);
        assert_approx_eq!(positions[296][2], 12.961_49, 1e-4);

        assert_approx_eq!(
            frame.properties.get("time").unwrap().as_double().unwrap(),
            2.02
        );
    }

    #[test]
    fn read_more_than_one_frame() {
        let path = Path::new("./src/tests-data/netcdf/water.nc");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        trajectory.read().unwrap().unwrap();
        trajectory.read().unwrap().unwrap();
        let mut frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 297);
        assert_eq!(frame.properties.get("name"), None);

        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 0.299_095_2, 1e-4);
        assert_approx_eq!(positions[0][1], 8.31003, 1e-4);
        assert_approx_eq!(positions[0][2], 11.72146, 1e-4);

        assert_approx_eq!(positions[296][0], 6.797_599, 1e-4);
        assert_approx_eq!(positions[296][1], 11.50882, 1e-4);
        assert_approx_eq!(positions[296][2], 12.70423, 1e-4);

        assert_approx_eq!(
            frame.properties.get("time").unwrap().as_double().unwrap(),
            2.04
        );

        while let Some(next_frame) = trajectory.read().unwrap() {
            frame = next_frame;
        }

        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 0.318_558_6, 1e-4);
        assert_approx_eq!(positions[0][1], 8.776_042, 1e-4);
        assert_approx_eq!(positions[0][2], 11.8927, 1e-4);

        assert_approx_eq!(positions[296][0], 7.089_802, 1e-4);
        assert_approx_eq!(positions[296][1], 10.35007, 1e-4);
        assert_approx_eq!(positions[296][2], 12.8159, 1e-4);

        assert_approx_eq!(
            frame.properties.get("time").unwrap().as_double().unwrap(),
            3.01
        );
    }

    #[test]
    fn no_cell() {
        let path = Path::new("./src/tests-data/netcdf/no-cell.nc");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.len(), 1989);
        assert_eq!(
            frame.properties.get("name").unwrap().as_str().unwrap(),
            "Cpptraj Generated trajectory"
        );
        assert_eq!(*frame.unit_cell(), UnitCell::new());
    }

    #[test]
    fn read_topology() {
        let path = Path::new("./src/tests-data/amber/7OAP_BA4_dry.nc");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 500);
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 4931);

        let topology = frame.topology();
        assert_eq!(topology.len(), 4931);
        assert_eq!(topology[0].name, "N");
        assert_eq!(topology[0].symbol, "N");
        assert_eq!(topology[1].name, "H1");
        assert_eq!(topology[1].symbol, "H");
        assert_eq!(topology[2].name, "H2");
        assert_eq!(topology[2].symbol, "H");
        assert_eq!(topology[39].name, "CB");
        assert_eq!(topology[39].symbol, "C");
        assert_eq!(topology.atoms().last().unwrap().name, "O");
        assert_eq!(topology.atoms().last().unwrap().symbol, "O");

        // read the charges
        assert_approx_eq!(topology[0].charge, 0.1493, 1e-5);
        assert_approx_eq!(topology[10].charge, 0.0331, 1e-5);
        assert_approx_eq!(topology[49].charge, 0.4251, 1e-5);
        assert_approx_eq!(topology.atoms().last().unwrap().charge, -0.5679, 1e-5);

        assert_eq!(topology.residues().len(), 320);

        let residue = &topology.residues()[0];
        assert_eq!(residue.len(), 19);
        assert!(residue.contains(0));
        assert!(residue.contains(10));
        assert!(residue.contains(12));

        assert_eq!(residue.name, "GLN");
        assert_eq!(topology.residues()[35].name, "TRP");
        assert_eq!(topology.residues().last().unwrap().name, "SER");

        assert_eq!(residue.id.unwrap(), 1);
        assert_eq!(topology.residues().last().unwrap().id.unwrap(), 320);

        // the last residue ends at the last atom, there is no next residue pointer
        let last = topology.residues().last().unwrap();
        assert_eq!(last.len(), 11);
        assert!(last.contains(4920));
        assert!(last.contains(4930));

        let bonds: Vec<_> = topology.bonds().map(|(bond, _)| bond).collect();
        // NBONH=2401 (bonds with H) + MBONA=2606 (bonds without H)
        assert_eq!(bonds.len(), 5007);
        // N-terminus: N(0) bonded to H1(1) and H2(2)
        assert!(bonds.contains(&Bond::new(0, 1)));
        assert!(bonds.contains(&Bond::new(0, 2)));
        // randomly assorted
        assert!(bonds.contains(&Bond::new(1661, 1662)));
        assert!(bonds.contains(&Bond::new(2595, 2594)));

        // Check that there are NO bonds between the following atoms
        assert!(!bonds.contains(&Bond::new(3436, 3437)));
        assert!(!bonds.contains(&Bond::new(1588, 1627)));
        assert!(!bonds.contains(&Bond::new(2607, 3417)));
    }

    #[test]
    fn read_topology_no_atomic_number() {
        // the file uses hydrogen mass repartitioning, so the masses alone do not give the elements
        let path = Path::new("./src/tests-data/amber/7OAP_BA4_dry_no_atomic_number.nc");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 500);
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 4931);

        // the same system, with the atomic numbers
        let path = Path::new("./src/tests-data/amber/7OAP_BA4_dry.nc");
        let reference = TrajectoryReader::open(path)
            .unwrap()
            .read()
            .unwrap()
            .unwrap();
        assert_eq!(reference.len(), 4931);

        for (i, (atom, expected)) in frame.iter().zip(reference.iter()).enumerate() {
            assert_eq!(atom.name, expected.name, "atom {i}");
            assert_eq!(atom.symbol, expected.symbol, "atom {i} ({})", atom.name);
        }
    }

    #[test]
    fn cell_with_too_few_values() {
        let mut data_set = DataSet::new();
        for (name, value) in [("Conventions", "AMBER"), ("ConventionVersion", "1.0")] {
            data_set.add_global_attr_string(name, value).unwrap();
        }
        data_set.set_unlimited_dim("frame", 1).unwrap();
        data_set.add_fixed_dim("spatial", 3).unwrap();
        data_set.add_fixed_dim("atom", 1).unwrap();
        for name in ["cell_lengths", "cell_angles"] {
            data_set.add_var_f64(name, &["frame"]).unwrap();
        }

        let file = Builder::new().suffix(".nc").tempfile().unwrap();
        let mut writer = FileWriter::open(file.path()).unwrap();
        writer.set_def(&data_set, Version::Offset64Bit, 0).unwrap();
        for name in ["cell_lengths", "cell_angles"] {
            writer.write_record_f64(name, 0, &[90.0]).unwrap();
        }
        writer.close().unwrap();

        let error = TrajectoryReader::open(file.path()).unwrap().read_at(0);
        assert_eq!(
            error.unwrap_err().message(),
            "expected three values in the 'cell_lengths' variable"
        );
    }

    #[test]
    fn more_atoms_than_the_file_can_hold() {
        let mut data_set = DataSet::new();
        for (name, value) in [("Conventions", "AMBER"), ("ConventionVersion", "1.0")] {
            data_set.add_global_attr_string(name, value).unwrap();
        }
        data_set.set_unlimited_dim("frame", 1).unwrap();
        data_set.add_fixed_dim("spatial", 3).unwrap();
        // far more atoms than the file has bytes for
        data_set.add_fixed_dim("atom", 2_000_000_000).unwrap();
        data_set.add_var_f32("time", &["frame"]).unwrap();

        let file = Builder::new().suffix(".nc").tempfile().unwrap();
        let mut writer = FileWriter::open(file.path()).unwrap();
        writer.set_def(&data_set, Version::Offset64Bit, 0).unwrap();
        writer.write_record_f32("time", 0, &[1.0]).unwrap();
        writer.close().unwrap();

        let error = TrajectoryReader::open(file.path()).unwrap().read_at(0);
        let message = error.unwrap_err().to_string();
        assert!(message.contains("for the 2000000000 atoms"), "{message}");
    }

    #[test]
    fn malformed_topology() {
        const TOPOLOGY: &str = "\
%VERSION  VERSION_STAMP = V0001.000
%FLAG POINTERS
%FORMAT(10I8)
       2       0       1       0       0       0       0       0       0       0
       0       2       0       0       0       0       0       0       0       0
       0       0       0       0       0       0       0       0       0       0
       0
%FLAG ATOM_NAME
%FORMAT(20a4)
O   H1  
%FLAG CHARGE
%FORMAT(5E16.8)
 -1.51973982E+01  7.59869910E+00
%FLAG MASS
%FORMAT(5E16.8)
  1.60000000E+01  1.00800000E+00
%FLAG RESIDUE_LABEL
%FORMAT(20a4)
WAT HYD 
%FLAG RESIDUE_POINTER
%FORMAT(10I8)
       1       2
%FLAG BONDS_INC_HYDROGEN
%FORMAT(10I8)
       0       3       1
";
        let directory = tempfile::tempdir().unwrap();
        let trajectory = directory.path().join("test.nc");
        let mut frame = Frame::new();
        frame.resize(2).unwrap();
        let mut writer = TrajectoryWriter::create(&trajectory).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();

        let read = |topology: &str| {
            std::fs::write(trajectory.with_extension("parm7"), topology).unwrap();
            TrajectoryReader::open(&trajectory).unwrap().read_at(0)
        };
        let frame = read(TOPOLOGY).unwrap();
        assert_eq!(frame[0].name, "O");
        assert_eq!(frame[1].symbol, "H");
        assert_eq!(frame.topology().residues().len(), 2);
        assert_eq!(frame.topology().bonds().len(), 1);

        for (old, new, message) in [
            // POINTERS
            (
                "       2       0       1",
                "       3       0       1",
                "should contain 2 atoms",
            ),
            (
                "%FLAG POINTERS\n%FORMAT(10I8)",
                "%FLAG POINTERS\n%FORMAT(10a8)",
                "should contain 2 atoms",
            ),
            (
                "%FLAG POINTERS\n%FORMAT(10I8)",
                "%FLAG POINTERS\n%FORMAT(11I8)",
                "failed to parse POINTERS",
            ),
            (
                "%FLAG POINTERS\n%FORMAT(10I8)",
                "%FLAG POINTERS\n%FORMAT(10I0)",
                "no POINTERS",
            ),
            (
                "%FLAG POINTERS\n%FORMAT(10I8)",
                "%FLAG POINTERS\n%FORMAT(",
                "expected '%FORMAT(...)' line",
            ),
            // the other sections
            (
                "  7.59869910E+00",
                "",
                "CHARGE section of the parm7 file has 1 values",
            ),
            (
                "  1.00800000E+00",
                "",
                "MASS section of the parm7 file has 1 values",
            ),
            ("O   H1  ", "O  éH1  ", "failed to parse field"),
            (
                "       1       2\n",
                "       0       2\n",
                "RESIDUE_POINTER for residue 1",
            ),
            (
                "       1       2\n",
                "       1       4\n",
                "RESIDUE_POINTER for residue 1",
            ),
            (
                "       1       2\n",
                "       2       1\n",
                "RESIDUE_POINTER for residue 1",
            ),
            (
                "       1       2\n",
                "       1\n",
                "RESIDUE_POINTER for residue 2",
            ),
            (
                "       0       3       1\n",
                "       0       3\n",
                "three values each",
            ),
        ] {
            assert!(TOPOLOGY.contains(old), "{old}");
            let error = read(&TOPOLOGY.replacen(old, new, 1))
                .unwrap_err()
                .to_string();
            assert!(error.contains(message), "{old} -> {new}: {error}");
        }

        // there is no element with this mass
        let frame = read(&TOPOLOGY.replace("  1.00800000E+00", "             NaN")).unwrap();
        assert_eq!(frame[1].symbol, "");
    }

    #[test]
    fn symbol_from_number() {
        assert_eq!(symbol_from_atomic_number(1), "H");
        assert_eq!(symbol_from_atomic_number(6), "C");
        assert_eq!(symbol_from_atomic_number(118), "Og");

        // not an element
        for n in [i64::MIN, -1, 0, 119, i64::MAX] {
            assert_eq!(symbol_from_atomic_number(n), "", "{n}");
        }
    }

    #[test]
    fn guess_symbol_from_name_and_mass() {
        // the same names with the masses of different elements
        assert_eq!(guess_symbol("CA", 12.01), "C");
        assert_eq!(guess_symbol("CA", 9.994), "C");
        assert_eq!(guess_symbol("CA", 40.08), "Ca");
        assert_eq!(guess_symbol("CD", 7.978), "C");
        assert_eq!(guess_symbol("CD", 112.41), "Cd");
        assert_eq!(guess_symbol("NA", 14.01), "N");
        assert_eq!(guess_symbol("NA", 22.99), "Na");
        assert_eq!(guess_symbol("HG", 3.024), "H");
        assert_eq!(guess_symbol("HG", 200.59), "Hg");
        assert_eq!(guess_symbol("HE", 4.0), "H");
        assert_eq!(guess_symbol("HE", 4.032), "H");
        assert_eq!(guess_symbol("HE", 4.0026), "He");

        assert_eq!(guess_symbol("Cl-", 35.45), "Cl");
        assert_eq!(guess_symbol("1HB", 3.024), "H");

        // the name does not start with the symbol of the element
        assert_eq!(guess_symbol("SOD", 22.99), "Na");
        assert_eq!(guess_symbol("POT", 39.098), "K");
        assert_eq!(guess_symbol("CES", 132.905), "Cs");
        assert_eq!(guess_symbol("", 15.999), "O");

        // extra points are not atoms
        assert_eq!(guess_symbol("EPW", 0.0), "");
    }

    #[test]
    fn scale_factor() {
        let path = Path::new("./src/tests-data/netcdf/scaled_traj.nc");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 26);

        let frame = trajectory.read_at(12).unwrap();
        assert_eq!(frame.len(), 1938);
        assert_eq!(frame.properties.get("name"), None);

        let cell = frame.unit_cell();
        assert_eq!(cell.shape(), CellShape::Orthorhombic);
        assert_approx_eq!(cell.lengths()[0], 1.765 * 60.9682, 1e-4);
        assert_approx_eq!(cell.lengths()[1], 1.765 * 60.9682, 1e-4);
        assert_approx_eq!(cell.lengths()[2], 1.765 * 0.0, 1e-4);

        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 1.39 * 0.455, 1e-4);
        assert_approx_eq!(positions[0][1], 1.39 * 0.455, 1e-4);
        assert_approx_eq!(positions[0][2], 0.0 * 0.455, 1e-4);
        assert_approx_eq!(positions[296][0], 29.1 * 0.455, 1e-4);
        assert_approx_eq!(positions[296][1], 37.41 * 0.455, 1e-4);
        assert_approx_eq!(positions[296][2], 0.0 * 0.455, 1e-4);

        let velocities = frame.velocities().unwrap();
        assert_approx_eq!(velocities[1400][0], 0.6854_072 * -0.856, 1e-4);
        assert_approx_eq!(velocities[1400][1], 0.091_960_11 * -0.856, 1e-4);
        assert_approx_eq!(velocities[1400][2], 2.260_214 * -0.856, 1e-4);

        assert_approx_eq!(velocities[1600][0], -0.3342_645 * -0.856, 1e-4);
        assert_approx_eq!(velocities[1600][1], 0.322_594 * -0.856, 1e-4);
        assert_approx_eq!(velocities[1600][2], -2.446_901 * -0.856, 1e-4);
    }

    fn check_frame(frame: &Frame) {
        let name = frame.properties.get("name").unwrap().as_str().unwrap();
        assert_eq!(name, "Test Title 123");

        let positions = frame.positions();
        assert_approx_eq!(positions[0][0], 0.0, 1e-6);
        assert_approx_eq!(positions[0][1], 0.0, 1e-6);
        assert_approx_eq!(positions[0][2], 0.0, 1e-6);

        assert_approx_eq!(positions[1][0], 1.0, 1e-6);
        assert_approx_eq!(positions[1][1], 2.0, 1e-6);
        assert_approx_eq!(positions[1][2], 3.0, 1e-6);

        assert_approx_eq!(positions[2][0], 2.0, 1e-6);
        assert_approx_eq!(positions[2][1], 4.0, 1e-6);
        assert_approx_eq!(positions[2][2], 6.0, 1e-6);

        assert_approx_eq!(positions[3][0], 3.0, 1e-6);
        assert_approx_eq!(positions[3][1], 6.0, 1e-6);
        assert_approx_eq!(positions[3][2], 9.0, 1e-6);

        let velocities = frame.velocities().unwrap();
        assert_approx_eq!(velocities[0][0], -3.0, 1e-6);
        assert_approx_eq!(velocities[0][1], -2.0, 1e-6);
        assert_approx_eq!(velocities[0][2], -1.0, 1e-6);

        assert_approx_eq!(velocities[1][0], -3.0, 1e-6);
        assert_approx_eq!(velocities[1][1], -2.0, 1e-6);
        assert_approx_eq!(velocities[1][2], -1.0, 1e-6);

        assert_approx_eq!(velocities[2][0], -3.0, 1e-6);
        assert_approx_eq!(velocities[2][1], -2.0, 1e-6);
        assert_approx_eq!(velocities[2][2], -1.0, 1e-6);

        assert_approx_eq!(velocities[3][0], -3.0, 1e-6);
        assert_approx_eq!(velocities[3][1], -2.0, 1e-6);
        assert_approx_eq!(velocities[3][2], -1.0, 1e-6);

        let cell = frame.unit_cell();
        let lengths = cell.lengths();
        let angles = cell.angles();
        assert_approx_eq!(lengths[0], 2.0, 1e-6);
        assert_approx_eq!(lengths[1], 3.0, 1e-6);
        assert_approx_eq!(lengths[2], 4.0, 1e-6);

        assert_approx_eq!(angles[0], 80.0, 1e-6);
        assert_approx_eq!(angles[1], 90.0, 1e-6);
        assert_approx_eq!(angles[2], 120.0, 1e-6);
    }

    fn generate_frame() -> Frame {
        let mut frame = Frame::from_unit_cell(
            UnitCell::from_lengths_angles([2.0, 3.0, 4.0], [80.0, 90.0, 120.0]).unwrap(),
        );
        frame.properties.insert("name", "Test Title 123");
        frame.properties.insert("time", 2.0);
        frame.add_velocities();
        for i in 0..4 {
            frame.add_atom_with_velocity(
                crate::atom::Atom::new("X"),
                [1.0 * f64::from(i), 2.0 * f64::from(i), 3.0 * f64::from(i)],
                [-3.0, -2.0, -1.0],
            );
        }

        frame
    }

    #[test]
    fn write_velocities_of_new_frame() {
        let mut frame = Frame::new();
        frame.add_velocities();
        frame.add_atom_with_velocity(Atom::new("O"), [0.0; 3], [1.0, 2.0, 3.0]);

        let file = Builder::new().suffix(".nc").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        let frame = TrajectoryReader::open(file.path())
            .unwrap()
            .read_at(0)
            .unwrap();
        assert_eq!(frame.velocities(), Some([[1.0, 2.0, 3.0]].as_slice()));
    }

    #[test]
    fn write_integer_time() {
        let mut frame = generate_frame();
        frame.properties.insert("time", 3);
        let file = Builder::new().suffix(".nc").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.properties["time"], 3.0.into());
    }

    #[test]
    fn write_files_in_netcdf_format() {
        let frame = generate_frame();
        let named_tmpfile = Builder::new()
            .prefix("netcdf-test-write")
            .suffix(".nc")
            .tempfile()
            .unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.write(&frame).unwrap();
        drop(trajectory);

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        check_frame(&trajectory.read().unwrap().unwrap());
        check_frame(&trajectory.read().unwrap().unwrap());
    }

    #[test]
    fn append_to_existing_file() {
        let frame = generate_frame();
        let named_tmpfile = Builder::new()
            .prefix("netcdf-test-append")
            .suffix(".nc")
            .tempfile()
            .unwrap();

        {
            let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
            trajectory.write(&frame).unwrap();
        }

        {
            let mut trajectory = TrajectoryWriter::append(named_tmpfile.path()).unwrap();
            trajectory.write(&frame).unwrap();
        }

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        assert_eq!(trajectory.len(), 2);
        check_frame(&trajectory.read().unwrap().unwrap());
        check_frame(&trajectory.read().unwrap().unwrap());
    }

    fn assert_same_values(actual: &[f64], expected: &[f64]) {
        assert_eq!(actual.len(), expected.len());
        for (actual, expected) in actual.iter().zip(expected) {
            assert_approx_eq!(actual, expected, 1e-4);
        }
    }

    #[test]
    fn append_to_files_from_other_programs() {
        // LAMMPS with time in femtoseconds, cpptraj without a unit cell, and
        // LAMMPS with scale factors
        for name in ["water.nc", "no-cell.nc", "scaled_traj.nc"] {
            let original = std::fs::read(format!("./src/tests-data/netcdf/{name}")).unwrap();
            let directory = tempfile::tempdir().unwrap();
            let path = directory.path().join(name);
            std::fs::write(&path, &original).unwrap();

            let mut trajectory = TrajectoryReader::open(&path).unwrap();
            let size = trajectory.len();
            let expected = trajectory.read_at(1).unwrap();

            let mut trajectory = TrajectoryWriter::append(&path).unwrap();
            assert!(trajectory.write(&Frame::new()).is_err()); // wrong number of atoms
            trajectory.write(&expected).unwrap();
            trajectory.finish().unwrap();

            // only the number of records in the header can change
            let appended = std::fs::read(&path).unwrap();
            assert_eq!(appended[4..8], (size as u32 + 1).to_be_bytes());
            assert!(appended[8..original.len()] == original[8..]);

            let frame = TrajectoryReader::open(&path)
                .unwrap()
                .read_at(size)
                .unwrap();
            let time = |frame: &Frame| frame.properties.get("time").unwrap().as_double().unwrap();
            let velocities = |frame: &Frame| {
                frame
                    .velocities()
                    .unwrap_or_default()
                    .as_flattened()
                    .to_vec()
            };
            let (cell, expected_cell) = (frame.unit_cell(), expected.unit_cell());
            assert_same_values(
                frame.positions().as_flattened(),
                expected.positions().as_flattened(),
            );
            assert_same_values(&velocities(&frame), &velocities(&expected));
            assert_same_values(&cell.lengths(), &expected_cell.lengths());
            assert_same_values(&cell.angles(), &expected_cell.angles());
            assert_approx_eq!(time(&frame), time(&expected), 1e-9);
        }
    }

    #[test]
    fn append_to_classic_file_in_nanometers() {
        let mut data_set = DataSet::new();
        for (name, value) in [("Conventions", "AMBER"), ("ConventionVersion", "1.0")] {
            data_set.add_global_attr_string(name, value).unwrap();
        }
        data_set.set_unlimited_dim("frame", 0).unwrap();
        data_set.add_fixed_dim("atom", 4).unwrap();
        data_set.add_fixed_dim("spatial", 3).unwrap();
        data_set
            .add_var_f64("coordinates", &["frame", "atom", "spatial"])
            .unwrap();
        data_set
            .add_var_attr_string("coordinates", "units", "nm")
            .unwrap();

        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("classic.nc");
        let mut writer = FileWriter::open(&path).unwrap();
        writer.set_def(&data_set, Version::Classic, 0).unwrap();
        writer.close().unwrap();

        let mut trajectory = TrajectoryWriter::append(&path).unwrap();
        trajectory.write(&generate_frame()).unwrap();
        trajectory.finish().unwrap();

        let mut reader = FileReader::open(&path).unwrap();
        let coordinates = reader.read_record_f64("coordinates", 0).unwrap();
        assert_same_values(&coordinates[3..6], &[0.1, 0.2, 0.3]);
    }

    #[test]
    fn append_to_damaged_file() {
        let original = std::fs::read("./src/tests-data/netcdf/water.nc").unwrap();
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("damaged.nc");

        // wrong magic number, truncated header and truncated frames
        for content in [&original[1..], &original[..400], &original[..100_000]] {
            std::fs::write(&path, content).unwrap();
            assert!(TrajectoryWriter::append(&path).is_err());
            assert!(std::fs::read(&path).unwrap() == content);
        }
    }

    #[test]
    fn append_to_missing_file() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("new.nc");

        let mut trajectory = TrajectoryWriter::append(&path).unwrap();
        trajectory.write(&generate_frame()).unwrap();
        trajectory.finish().unwrap();
        assert_eq!(TrajectoryReader::open(&path).unwrap().len(), 1);
    }

    #[test]
    fn append_to_new_file() {
        let frame = generate_frame();
        let named_tmpfile = Builder::new()
            .prefix("netcdf-test-append")
            .suffix(".nc")
            .tempfile()
            .unwrap();

        {
            let mut trajectory = TrajectoryWriter::append(named_tmpfile.path()).unwrap();
            trajectory.write(&frame).unwrap();
            trajectory.write(&frame).unwrap();
        }

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        assert_eq!(trajectory.len(), 2);
        check_frame(&trajectory.read().unwrap().unwrap());
        check_frame(&trajectory.read().unwrap().unwrap());
    }

    // AMBER restart format

    #[test]
    fn rst_water() {
        let path = Path::new("./src/tests-data/netcdf/water.ncrst");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 297);
        assert_eq!(
            frame.properties.get("name").unwrap().as_str().unwrap(),
            "Cpptraj Generated Restart"
        );
    }
}
