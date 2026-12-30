// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

//! Reader for the trajectories of the Atomic Simulation Environment (ASE), which are
//! [ULM](super::ulm) files with one item per frame.
//!
//! The atomic numbers, the periodic boundary conditions and the masses are only in the first
//! frame, unless they change during the trajectory.

use std::path::Path;

use log::warn;
use serde_json::Value;

use crate::{
    atom::Atom,
    error::{FormatError, FormatResult},
    formats::ulm::{Array, Item, UlmReader},
    frame::Frame,
    property::Property,
    unit_cell::UnitCell,
};

/// Converts from Å / (Å sqrt(u / eV)), the unit of velocity in ASE, to Å / ps.
const VELOCITY_SCALE: f64 = 98.226_947_884_640_63;

/// Calculator results with one value for the whole frame.
const FRAME_RESULTS: [&str; 7] = [
    "energy",
    "free_energy",
    "stress",
    "dipole",
    "magmom",
    "dielectric_tensor",
    "polarization",
];

/// Calculator results with one value per atom.
const ATOM_RESULTS: [&str; 6] = [
    "energies",
    "forces",
    "stresses",
    "charges",
    "magmoms",
    "born_effective_charges",
];

fn error(reason: impl Into<String>) -> FormatError {
    FormatError::Message(reason.into())
}

/// The data that is shared between frames.
#[derive(Debug, Clone)]
struct Header {
    /// The atoms, with only their name, symbol and mass set.
    atoms: Vec<Atom>,
    /// Periodic boundary conditions in the same style as extended XYZ, for example `T T F`.
    pbc: String,
}

impl Header {
    fn read(ulm: &mut UlmReader, item: &Item) -> FormatResult<Self> {
        let pbc = ulm
            .array(item, "pbc")?
            .filter(|pbc| pbc.shape == [3])
            .ok_or_else(|| error("expected three periodic boundary conditions"))?
            .values
            .iter()
            .map(|&periodic| if periodic == 0.0 { "F" } else { "T" })
            .collect::<Vec<_>>()
            .join(" ");

        let numbers = ulm
            .array(item, "numbers")?
            .filter(|numbers| numbers.shape.len() == 1)
            .ok_or_else(|| error("expected a list of atomic numbers"))?;
        let mut atoms = numbers
            .values
            .iter()
            .map(|&number| {
                // `as` saturates, so negative and too large numbers do not pass the comparison
                let index = number as usize;
                let &(symbol, mass) = ELEMENTS
                    .get(index)
                    .filter(|_| index as f64 == number)
                    .ok_or_else(|| error(format!("invalid atomic number {number}")))?;
                let mut atom = Atom::new(symbol);
                atom.mass = mass;
                Ok(atom)
            })
            .collect::<FormatResult<Vec<_>>>()?;

        if let Some(masses) = read_scalars(ulm, item, "masses", atoms.len())? {
            for (atom, mass) in atoms.iter_mut().zip(masses) {
                atom.mass = mass;
            }
        }

        Ok(Self { atoms, pbc })
    }
}

/// ASE trajectory format reader. Writing is not supported.
#[derive(Debug)]
pub(crate) struct ASETrajFormat {
    ulm: UlmReader,
    /// The header in the first frame, used by all the frames without their own header.
    /// `None` if there are no frames.
    header: Option<Header>,
    /// Index of the next frame to read.
    index: usize,
}

impl ASETrajFormat {
    pub(crate) fn open(path: &Path) -> FormatResult<Self> {
        let mut ulm = UlmReader::open(path)?;
        if ulm.tag() != "ASE-Trajectory" {
            return Err(error(format!(
                "this is another kind of ULM file, with the tag '{}'",
                ulm.tag()
            )));
        }

        let header = if ulm.len() == 0 {
            None
        } else {
            let first = ulm.item(0)?;
            Some(Header::read(&mut ulm, &first)?)
        };

        Ok(Self {
            ulm,
            header,
            index: 0,
        })
    }

    pub(crate) fn create(_path: &Path) -> FormatResult<Self> {
        Err(write_not_supported())
    }

    pub(crate) fn write(&mut self, _frame: &Frame) -> FormatResult<()> {
        Err(write_not_supported())
    }

    pub(crate) fn finish(&mut self) -> FormatResult<()> {
        Err(write_not_supported())
    }

    pub(crate) fn len(&self) -> FormatResult<usize> {
        Ok(self.ulm.len())
    }

    pub(crate) fn read(&mut self) -> FormatResult<Frame> {
        self.read_at(self.index)
    }

    pub(crate) fn read_at(&mut self, index: usize) -> FormatResult<Frame> {
        let item = self.ulm.item(index)?;
        let header = if item.contains("numbers") {
            Header::read(&mut self.ulm, &item)?
        } else {
            self.header
                .clone()
                .ok_or_else(|| error("missing atomic numbers"))?
        };

        let mut frame = self.read_atoms(&item, header.atoms)?;
        frame.set_unit_cell(self.read_cell(&item)?);

        if let Some(info) = item.get("info").and_then(Value::as_object) {
            for (name, value) in info {
                if let Some(property) = property_from_json(value) {
                    frame.properties.insert(name.clone(), property);
                } else {
                    warn!("ignoring '{name}' in the info of an ASE trajectory: unsupported type");
                }
            }
        }
        // These come after `info`, as they have the final say if a name is used by both.
        frame.properties.insert("pbc", header.pbc);
        if let Some(calculator) = item.child("calculator") {
            self.read_results(&calculator, &mut frame)?;
        }

        self.index = index + 1;
        Ok(frame)
    }

    /// Create a frame with everything that ASE stores for each atom, except calculator results.
    fn read_atoms(&mut self, item: &Item, atoms: Vec<Atom>) -> FormatResult<Frame> {
        let size = atoms.len();
        let positions = self
            .read_vectors(item, "positions", size)?
            .ok_or_else(|| error("missing positions"))?;
        let momenta = self.read_vectors(item, "momenta", size)?;
        let charges = read_scalars(&mut self.ulm, item, "charges", size)?;

        let mut frame = Frame::new();
        frame.reserve(size);
        for (atom, position) in atoms.into_iter().zip(positions) {
            frame.add_atom(atom, position);
        }

        if let Some(momenta) = momenta {
            let velocities = momenta
                .iter()
                .zip(frame.atoms())
                .map(|(momentum, atom)| {
                    momentum.map(|p| {
                        // Avoid NaN for atoms without a mass
                        if p == 0.0 {
                            0.0
                        } else {
                            p / atom.mass * VELOCITY_SCALE
                        }
                    })
                })
                .collect();
            frame.velocities = Some(velocities);
        }

        for (i, charge) in charges.into_iter().flatten().enumerate() {
            frame[i].charge = charge;
        }
        let tags = read_scalars(&mut self.ulm, item, "tags", size)?;
        for (i, tag) in tags.into_iter().flatten().enumerate() {
            let integer = tag as i64;
            if integer as f64 != tag {
                return Err(error(format!("invalid tag {tag}, expected an integer")));
            }
            frame[i].properties.insert("tags", integer);
        }
        // `magmoms` is the name of the magnetic moments from the calculator
        self.read_atom_property(item, "magmoms", "initial_magmoms", &mut frame)?;

        Ok(frame)
    }

    fn read_cell(&mut self, item: &Item) -> FormatResult<UnitCell> {
        let cell = self
            .ulm
            .array(item, "cell")?
            .filter(|cell| cell.shape == [3, 3])
            .ok_or_else(|| error("expected a 3x3 matrix for the cell"))?;
        Ok(UnitCell::from_matrix(matrix_from_rows(&cell.values))?)
    }

    fn read_results(&mut self, calculator: &Item, frame: &mut Frame) -> FormatResult<()> {
        for name in FRAME_RESULTS {
            if let Some(Array { shape, values }) = self.ulm.array(calculator, name)? {
                let property = property_from_values(&shape, &values);
                frame.properties.insert(name, property);
            }
        }
        for name in ATOM_RESULTS {
            self.read_atom_property(calculator, name, name, frame)?;
        }
        Ok(())
    }

    /// Read the array `name` with one entry per atom, and store it as `property` in the atoms.
    fn read_atom_property(
        &mut self,
        item: &Item,
        name: &str,
        property: &str,
        frame: &mut Frame,
    ) -> FormatResult<()> {
        let Some(Array { shape, values }) = self.ulm.array(item, name)? else {
            return Ok(());
        };
        if shape.first() != Some(&frame.len()) {
            return Err(wrong_shape(name, &shape, frame.len()));
        }
        // the number of values for each atom
        let count = values.len().checked_div(frame.len()).unwrap_or(0);
        for i in 0..frame.len() {
            let value = property_from_values(&shape[1..], &values[i * count..(i + 1) * count]);
            frame[i].properties.insert(property, value);
        }
        Ok(())
    }

    fn read_vectors(
        &mut self,
        item: &Item,
        name: &str,
        size: usize,
    ) -> FormatResult<Option<Vec<[f64; 3]>>> {
        let Some(array) = self.ulm.array(item, name)? else {
            return Ok(None);
        };
        if array.shape != [size, 3] {
            return Err(wrong_shape(name, &array.shape, size));
        }
        Ok(Some(array.values.as_chunks().0.to_vec()))
    }
}

fn read_scalars(
    ulm: &mut UlmReader,
    item: &Item,
    name: &str,
    size: usize,
) -> FormatResult<Option<Vec<f64>>> {
    let Some(array) = ulm.array(item, name)? else {
        return Ok(None);
    };
    if array.shape != [size] {
        return Err(wrong_shape(name, &array.shape, size));
    }
    Ok(Some(array.values))
}

fn wrong_shape(name: &str, shape: &[usize], size: usize) -> FormatError {
    error(format!(
        "unexpected shape {shape:?} of '{name}' in a frame with {size} atoms"
    ))
}

fn write_not_supported() -> FormatError {
    FormatError::Unsupported("writing")
}

/// Returns `None` if no [`Property`] can hold this value.
fn property_from_json(value: &Value) -> Option<Property> {
    match value {
        Value::Bool(value) => Some((*value).into()),
        Value::Number(value) if value.is_i64() => value.as_i64().map(Property::from),
        Value::String(value) => Some(value.as_str().into()),
        _ => Array::from_json(value)
            .map(|Array { shape, values }| property_from_values(&shape, &values)),
    }
}

/// Builds a matrix from its nine values in row-major order.
fn matrix_from_rows(values: &[f64]) -> [[f64; 3]; 3] {
    std::array::from_fn(|row| std::array::from_fn(|column| values[3 * row + column]))
}

/// Arrays that are not a vector or a matrix in 3D are flattened in row-major order.
fn property_from_values(shape: &[usize], values: &[f64]) -> Property {
    match (shape, values) {
        ([], &[value]) => value.into(),
        ([3], &[x, y, z]) => [x, y, z].into(),
        ([3, 3], values) => matrix_from_rows(values).into(),
        _ => values.to_vec().into(),
    }
}

/// Symbols and masses by atomic number. ASE does not write the masses if they are the default
/// ones, so these are the same as in `ase.data` (IUPAC 2016) to get the correct velocities.
const ELEMENTS: [(&str, f64); 119] = [
    ("X", 1.0),
    ("H", 1.008),
    ("He", 4.002602),
    ("Li", 6.94),
    ("Be", 9.0121831),
    ("B", 10.81),
    ("C", 12.011),
    ("N", 14.007),
    ("O", 15.999),
    ("F", 18.998403163),
    ("Ne", 20.1797),
    ("Na", 22.98976928),
    ("Mg", 24.305),
    ("Al", 26.9815385),
    ("Si", 28.085),
    ("P", 30.973761998),
    ("S", 32.06),
    ("Cl", 35.45),
    ("Ar", 39.948),
    ("K", 39.0983),
    ("Ca", 40.078),
    ("Sc", 44.955908),
    ("Ti", 47.867),
    ("V", 50.9415),
    ("Cr", 51.9961),
    ("Mn", 54.938044),
    ("Fe", 55.845),
    ("Co", 58.933194),
    ("Ni", 58.6934),
    ("Cu", 63.546),
    ("Zn", 65.38),
    ("Ga", 69.723),
    ("Ge", 72.63),
    ("As", 74.921595),
    ("Se", 78.971),
    ("Br", 79.904),
    ("Kr", 83.798),
    ("Rb", 85.4678),
    ("Sr", 87.62),
    ("Y", 88.90584),
    ("Zr", 91.224),
    ("Nb", 92.90637),
    ("Mo", 95.95),
    ("Tc", 97.90721),
    ("Ru", 101.07),
    ("Rh", 102.9055),
    ("Pd", 106.42),
    ("Ag", 107.8682),
    ("Cd", 112.414),
    ("In", 114.818),
    ("Sn", 118.71),
    ("Sb", 121.76),
    ("Te", 127.6),
    ("I", 126.90447),
    ("Xe", 131.293),
    ("Cs", 132.90545196),
    ("Ba", 137.327),
    ("La", 138.90547),
    ("Ce", 140.116),
    ("Pr", 140.90766),
    ("Nd", 144.242),
    ("Pm", 144.91276),
    ("Sm", 150.36),
    ("Eu", 151.964),
    ("Gd", 157.25),
    ("Tb", 158.92535),
    ("Dy", 162.5),
    ("Ho", 164.93033),
    ("Er", 167.259),
    ("Tm", 168.93422),
    ("Yb", 173.054),
    ("Lu", 174.9668),
    ("Hf", 178.49),
    ("Ta", 180.94788),
    ("W", 183.84),
    ("Re", 186.207),
    ("Os", 190.23),
    ("Ir", 192.217),
    ("Pt", 195.084),
    ("Au", 196.966569),
    ("Hg", 200.592),
    ("Tl", 204.38),
    ("Pb", 207.2),
    ("Bi", 208.9804),
    ("Po", 208.98243),
    ("At", 209.98715),
    ("Rn", 222.01758),
    ("Fr", 223.01974),
    ("Ra", 226.02541),
    ("Ac", 227.02775),
    ("Th", 232.0377),
    ("Pa", 231.03588),
    ("U", 238.02891),
    ("Np", 237.04817),
    ("Pu", 244.06421),
    ("Am", 243.06138),
    ("Cm", 247.07035),
    ("Bk", 247.07031),
    ("Cf", 251.07959),
    ("Es", 252.083),
    ("Fm", 257.09511),
    ("Md", 258.09843),
    ("No", 259.101),
    ("Lr", 262.11),
    ("Rf", 267.122),
    ("Db", 268.126),
    ("Sg", 271.134),
    ("Bh", 270.133),
    ("Hs", 269.1338),
    ("Mt", 278.156),
    ("Ds", 281.165),
    ("Rg", 281.166),
    ("Cn", 285.177),
    ("Nh", 286.182),
    ("Fl", 289.19),
    ("Mc", 289.194),
    ("Lv", 293.204),
    ("Ts", 293.208),
    ("Og", 294.214),
];

#[cfg(test)]
mod tests {
    use assert_approx_eq::assert_approx_eq;
    use serde_json::json;

    use super::*;
    use crate::{
        format::FormatKind,
        trajectory::{TrajectoryReader, TrajectoryWriter},
        unit_cell::CellShape,
    };

    #[test]
    fn read_atoms() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/water.traj").unwrap();
        assert_eq!(trajectory.len(), 2);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            frame.positions(),
            [[0.0, 0.0, 0.1], [0.0, 0.76, -0.48], [0.0, -0.76, -0.48]]
        );

        let symbols: Vec<_> = frame.iter().map(|atom| atom.symbol.as_str()).collect();
        assert_eq!(symbols, ["O", "H", "H"]);
        let masses: Vec<_> = frame.iter().map(|atom| atom.mass).collect();
        assert_eq!(masses, [15.999, 2.014, 1.008]);
        let charges: Vec<_> = frame.iter().map(|atom| atom.charge).collect();
        assert_eq!(charges, [-0.8, 0.4, 0.4]);
        for (atom, (tag, magmom)) in frame.iter().zip([(0, 1.0), (1, 0.0), (2, -1.0)]) {
            assert_eq!(atom.properties["tags"], tag.into());
            assert_eq!(atom.properties["initial_magmoms"], magmom.into());
        }

        // from `atoms.get_velocities() * 1000 * ase.units.fs`
        let expected = [
            [
                6.139_567_965_787_901,
                12.279_135_931_575_802,
                18.418_703_897_363_703,
            ],
            [
                4.877_206_945_612_743,
                9.754_413_891_225_486,
                14.631_620_836_838_227,
            ],
            [0.0, 0.0, -48.723_684_466_587_62],
        ];
        for (velocity, expected) in frame.velocities().unwrap().iter().zip(expected) {
            for (v, e) in velocity.iter().zip(expected) {
                assert_approx_eq!(v, e, 1e-12);
            }
        }

        let cell = frame.unit_cell();
        assert_eq!(cell.shape(), CellShape::Triclinic);
        assert_eq!(
            cell.matrix(),
            [[10.0, 0.0, 0.0], [1.0, 11.0, 0.0], [2.0, 3.0, 12.0]]
        );
        assert_eq!(frame.properties["pbc"], "T T F".into());
    }

    #[test]
    fn read_calculator_results() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/water.traj").unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let properties = &frame.properties;
        assert_eq!(properties["energy"], (-14.25).into());
        assert_eq!(properties["free_energy"], (-14.5).into());
        assert_eq!(properties["magmom"], 2.0.into());
        assert_eq!(properties["dipole"], [0.0, 0.0, 0.4].into());
        assert_eq!(
            properties["stress"],
            vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0].into()
        );

        let forces: Vec<_> = frame
            .iter()
            .map(|atom| atom.properties["forces"].expect_vector3d())
            .collect();
        assert_eq!(forces, [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]]);
        assert_eq!(frame[0].properties["magmoms"], 1.5.into());
        assert_eq!(frame[0].properties["charges"], (-0.7).into());

        let frame = trajectory.read().unwrap().unwrap();
        assert!(!frame.properties.contains_key("energy"));
        assert!(!frame[0].properties.contains_key("forces"));
    }

    #[test]
    fn read_info() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/water.traj").unwrap();
        let properties = trajectory.read().unwrap().unwrap().properties;

        assert_eq!(properties["name"], "water".into());
        assert_eq!(properties["step"], 7.into());
        assert_eq!(properties["converged"], true.into());
        assert_eq!(properties["field"], [0.1, 0.2, 0.3].into());
        assert_eq!(
            properties["rotation"],
            [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]].into()
        );
        assert_eq!(properties["weights"], vec![1.0, 2.0, 3.0, 4.0].into());
        assert!(properties["gap"].expect_double().is_nan());
        assert_eq!(
            properties["limits"],
            vec![f64::NEG_INFINITY, f64::INFINITY].into()
        );
        assert_eq!(properties["note"], "a \"NaN\" in a string".into());

        // not possible to represent as a property
        assert!(!properties.contains_key("nested"));
        assert!(!properties.contains_key("nothing"));
    }

    #[test]
    fn read_varying_atoms() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/varying.traj").unwrap();
        assert_eq!(trajectory.len(), 3);

        // out of order, since only the first frame uses the shared header
        let frame = trajectory.read_at(1).unwrap();
        assert_eq!(frame.len(), 2);
        assert_eq!(frame[0].symbol, "Au");
        assert_approx_eq!(frame[0].mass, 196.966_569);
        assert_eq!(frame[1].symbol, "X");
        let velocities = frame.velocities().unwrap();
        assert_approx_eq!(velocities[0][0], 98.226_947_884_640_63 / 196.966_569, 1e-12);
        assert_eq!(velocities[1], [0.0; 3]);

        let frame = trajectory.read().unwrap().unwrap();
        assert!(frame.is_empty());
        assert!(trajectory.read().unwrap().is_none());

        let frame = trajectory.read_at(0).unwrap();
        assert_eq!(frame.positions(), [[1.0, 2.0, 3.0]]);
        assert_eq!(frame[0].symbol, "H");
        assert_approx_eq!(frame[0].mass, 1.008);
        assert!(frame.velocities().is_none());
        assert_eq!(frame.unit_cell(), &UnitCell::new());
        assert_eq!(frame.properties["pbc"], "F F F".into());
    }

    #[test]
    fn read_changing_headers() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/headers.traj").unwrap();
        assert_eq!(trajectory.len(), 7);

        let original = ("C", [12.011, 15.999], "F F F");
        let expected = [
            original,
            original,
            ("N", [14.007, 15.999], "F F F"),
            ("C", [12.011, 15.999], "T T T"),
            ("C", [13.0, 18.0], "F F F"),
            // only the constraints are different
            original,
            original,
        ];
        // Backwards as well, since a frame must not depend on the one that was read before it.
        for i in (0..7).chain((0..7).rev()) {
            let (symbol, masses, pbc) = expected[i];
            let frame = trajectory.read_at(i).unwrap();
            assert_eq!(frame.len(), 2, "frame {i}");
            assert_eq!(frame[0].symbol, symbol, "frame {i}");
            assert_eq!(frame[1].symbol, "O", "frame {i}");
            assert_eq!([frame[0].mass, frame[1].mass], masses, "frame {i}");
            assert_eq!(frame.properties["pbc"], pbc.into(), "frame {i}");
        }
    }

    #[test]
    fn read_partial_calculator_results() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/results.traj").unwrap();

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.properties["energy"], (-42.0).into());
        assert!(!frame[0].properties.contains_key("forces"));

        let frame = trajectory.read().unwrap().unwrap();
        assert!(!frame.properties.contains_key("energy"));
        assert_eq!(frame[0].properties["forces"], [1.0, 2.0, 3.0].into());

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            frame.properties["dielectric_tensor"],
            [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0], [6.0, 7.0, 8.0]].into()
        );
        assert_eq!(frame.properties["polarization"], [1.0, 2.0, 3.0].into());
        let properties = &frame[1].properties;
        assert_eq!(properties["energies"], 2.0.into());
        assert_eq!(
            properties["stresses"],
            vec![6.0, 7.0, 8.0, 9.0, 10.0, 11.0].into()
        );
        assert_eq!(
            properties["born_effective_charges"],
            [[9.0, 10.0, 11.0], [12.0, 13.0, 14.0], [15.0, 16.0, 17.0]].into()
        );
    }

    #[test]
    fn read_files_from_old_versions() {
        for (version, magic) in [("3.10.0", b"AFFormat"), ("3.18.1", b"- of Ulm")] {
            let path = format!("./src/tests-data/ase/ase-{version}.traj");
            assert!(std::fs::read(&path).unwrap().starts_with(magic));

            let mut trajectory = TrajectoryReader::open(&path).unwrap();
            assert_eq!(trajectory.len(), 1);
            let frame = trajectory.read().unwrap().unwrap();

            assert_eq!(frame[0].symbol, "H");
            assert_eq!(frame[1].symbol, "Li");
            assert_eq!(frame.positions(), [[0.0; 3], [0.0, 0.0, 1.5]]);
            assert_eq!(
                frame.unit_cell().matrix(),
                [[4.0, 0.0, 0.0], [1.0, 5.0, 0.0], [0.0, 1.0, 6.0]]
            );
            assert_eq!(frame.properties["pbc"], "T T T".into());
            assert_eq!(frame.properties["energy"], (-1.5).into());
            assert_eq!(frame[1].properties["forces"], [3.0, 4.0, 5.0].into());
            let velocities = frame.velocities().unwrap();
            assert_approx_eq!(velocities[0][0], VELOCITY_SCALE / 1.008, 1e-12);
            assert_approx_eq!(velocities[1][1], 2.0 * VELOCITY_SCALE / 6.94, 1e-12);
        }
    }

    #[test]
    fn read_many_frames() {
        let trajectory = TrajectoryReader::open("./src/tests-data/ase/many.traj").unwrap();
        assert_eq!(trajectory.len(), 45);
        let mut count = 0;
        for (i, frame) in trajectory.enumerate() {
            let frame = frame.unwrap();
            assert_eq!(frame.index(), Some(i));
            assert_eq!(frame[0].symbol, "He");
            assert_eq!(frame.positions(), [[i as f64, 0.0, 0.0]]);
            count += 1;
        }
        assert_eq!(count, 45);
    }

    #[test]
    fn read_no_frames() {
        let mut trajectory = TrajectoryReader::open("./src/tests-data/ase/no-frames.traj").unwrap();
        assert!(trajectory.is_empty());
        assert!(trajectory.read().unwrap().is_none());
    }

    #[test]
    fn writing_is_not_supported() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("new.traj");
        assert!(TrajectoryWriter::create(&path).is_err());
        assert!(TrajectoryWriter::append(&path).is_err());
        assert!(!path.exists());
    }

    /// Read a trajectory with a single frame.
    fn read_json(tag: &str, frame: &Value) -> crate::Result<Frame> {
        let json = frame.to_string();
        let mut content = format!("- of Ulm{tag:16}").into_bytes();
        for int in [3, 1, 48, 56, json.len() as i64] {
            content.extend(int.to_le_bytes());
        }
        content.extend(json.as_bytes());
        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(file.path(), content).unwrap();

        let mut trajectory = TrajectoryReader::open_with_format(file.path(), FormatKind::AseTraj)?;
        trajectory.read().map(|frame| frame.expect("has one frame"))
    }

    #[test]
    fn default_masses() {
        // From `ase.data.atomic_masses`, which is not the same as the current IUPAC values: for
        // example, Yb is now 173.045.
        for (number, symbol, mass) in [
            (0, "X", 1.0),
            (70, "Yb", 173.054),
            (84, "Po", 208.98243),
            (118, "Og", 294.214),
        ] {
            let frame = json!({
                "pbc": [false, false, false],
                "numbers": [number],
                "positions": [[0, 0, 0]],
                "cell": [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
            });
            let frame = read_json("ASE-Trajectory", &frame).unwrap();
            assert_eq!(frame[0].symbol, symbol);
            assert_eq!(frame[0].mass, mass);
        }
    }

    #[test]
    fn read_malformed_frames() {
        let frame = json!({
            "pbc": [true, true, true],
            "numbers": [1, 8],
            "positions": [[0, 0, 0], [0, 0, 1]],
            "cell": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        });
        assert_eq!(read_json("ASE-Trajectory", &frame).unwrap().len(), 2);
        assert!(read_json("GPAW", &frame).is_err());

        for name in ["pbc", "numbers", "positions", "cell"] {
            let mut frame = frame.clone();
            frame.as_object_mut().unwrap().remove(name);
            assert!(read_json("ASE-Trajectory", &frame).is_err(), "no {name}");
        }

        for (name, value) in [
            ("pbc", json!([true])),
            ("numbers", json!([1])),
            ("numbers", json!([1, 119])),
            ("numbers", json!([1, -1])),
            ("numbers", json!([1, 1.5])),
            ("positions", json!([[0, 0, 0]])),
            ("positions", json!([0, 0, 0])),
            ("cell", json!([1, 1, 1])),
            ("masses", json!([1])),
            ("momenta", json!([[0, 0, 0]])),
            ("charges", json!([1, 2, 3])),
            ("tags", json!([1])),
            ("tags", json!([1, 1.5])),
            ("magmoms", json!(1)),
            ("calculator.", json!({"energy": "low"})),
            ("calculator.", json!({"forces": [[0, 0, 0]]})),
        ] {
            let mut frame = frame.clone();
            frame[name] = value;
            assert!(read_json("ASE-Trajectory", &frame).is_err(), "{frame}");
        }
    }
}
