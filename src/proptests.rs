// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

//! Write random molecules in each format, and check that reading them back
//! gives the same molecule. Each test only compares what its format can store.
//!
//! When a test fails, proptest shrinks the molecule and saves its seed in
//! `proptest-regressions/`. Commit that file, so the case is always tested.

// Some of the helpers are only used by some of the formats. Builds with all
// features still get these lints.
#![cfg_attr(
    not(all(
        feature = "xyz",
        feature = "pdb",
        feature = "sdf",
        feature = "smi",
        feature = "amber"
    )),
    allow(dead_code, unused_imports)
)]

use std::collections::BTreeMap;

use proptest::prelude::*;
use proptest::sample::{Index, select};

use crate::{Atom, Bond, BondOrder, Frame, Property, Result, Trajectory, UnitCell};

fn atom() -> impl Strategy<Value = Atom> {
    let symbols = select(vec!["C", "H", "N", "O", "S", "Cl", "Br", "Fe", "Na"]);
    (symbols, -3..=3).prop_map(|(symbol, charge)| {
        let mut atom = Atom::new(symbol);
        atom.charge = f64::from(charge);
        atom
    })
}

/// Coordinates that fit in the 8 columns of the PDB format, the narrowest one.
fn vector() -> impl Strategy<Value = [f64; 3]> {
    prop::array::uniform3(-999.0..999.0)
}

/// The bond orders that both SDF and SMILES can store.
fn bond_order() -> impl Strategy<Value = BondOrder> {
    select(vec![
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
    ])
}

/// A molecule with 1 to 29 atoms and at most `max_rings` ring closures. It can
/// have several fragments. Valences are ignored, as the formats do not check them.
///
/// An [`Index`] is a random number that is mapped to a valid index once the
/// number of atoms is known. This way, proptest can remove atoms while shrinking
/// and the bonds stay valid.
fn molecule(max_rings: usize) -> impl Strategy<Value = Frame> {
    // each atom is bonded to one of the previous atoms, or starts a new fragment
    let parent = prop::option::weighted(0.9, (any::<Index>(), bond_order()));
    let atoms = prop::collection::vec((atom(), vector(), parent), 1..30);
    let ring = (any::<Index>(), any::<Index>(), bond_order());
    let rings = prop::collection::vec(ring, 0..=max_rings);

    (atoms, rings).prop_map(|(atoms, rings)| {
        let mut frame = Frame::new();
        for (i, (atom, position, parent)) in atoms.into_iter().enumerate() {
            frame.add_atom(atom, position);
            if let Some((parent, order)) = parent
                && i > 0
            {
                frame.add_bond(parent.index(i), i, order).unwrap();
            }
        }
        for (i, j, order) in rings {
            let (i, j) = (i.index(frame.len()), j.index(frame.len()));
            // skip atoms that are already bonded, to keep the order of that bond
            if i != j && frame.topology().bond_order(i, j).is_err() {
                frame.add_bond(i, j, order).unwrap();
            }
        }
        frame
    })
}

/// Write `frame` to a file with this extension, and read it back.
fn round_trip(frame: &Frame, extension: &str) -> Result<Frame> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("molecule").with_extension(extension);

    let mut writer = Trajectory::create(&path)?;
    writer.write(frame)?;
    writer.finish()?;

    let mut reader = Trajectory::open(&path)?;
    assert_eq!(reader.len(), 1);
    Ok(reader.read()?.expect("the file has one frame"))
}

fn symbols(frame: &Frame) -> Vec<&str> {
    frame.iter().map(|atom| atom.symbol.as_str()).collect()
}

fn charges(frame: &Frame) -> Vec<f64> {
    frame.iter().map(|atom| atom.charge).collect()
}

fn bonds(frame: &Frame) -> BTreeMap<Bond, BondOrder> {
    let topology = frame.topology();
    topology
        .bonds()
        .into_iter()
        .zip(topology.bond_orders())
        .collect()
}

/// Check that `actual` is `expected` rounded to this number of decimals.
fn check_rounded(
    actual: &[[f64; 3]],
    expected: &[[f64; 3]],
    decimals: i32,
) -> Result<(), TestCaseError> {
    // slightly more than half of the last digit, for the floating point errors
    let tolerance = 0.5001 * 10f64.powi(-decimals);
    prop_assert_eq!(actual.len(), expected.len());
    for (a, b) in actual.as_flattened().iter().zip(expected.as_flattened()) {
        prop_assert!((a - b).abs() <= tolerance, "{a} is not {b} rounded");
    }
    Ok(())
}

/// The values after storing them as `f32`.
fn as_f32(values: &[[f64; 3]]) -> Vec<[f64; 3]> {
    values
        .iter()
        .map(|value| value.map(|x| f64::from(x as f32)))
        .collect()
}

proptest! {
    #[test]
    #[cfg(feature = "xyz")]
    fn xyz(frame in molecule(3)) {
        let read = round_trip(&frame, "xyz")?;
        prop_assert_eq!(symbols(&read), symbols(&frame));
        prop_assert_eq!(read.positions(), frame.positions());
    }

    #[test]
    #[cfg(feature = "sdf")]
    fn sdf(frame in molecule(3)) {
        let read = round_trip(&frame, "sdf")?;
        prop_assert_eq!(symbols(&read), symbols(&frame));
        prop_assert_eq!(charges(&read), charges(&frame));
        prop_assert_eq!(bonds(&read), bonds(&frame));
        check_rounded(read.positions(), frame.positions(), 4)?;
    }

    #[test]
    #[cfg(feature = "pdb")]
    fn pdb(frame in molecule(3)) {
        let read = round_trip(&frame, "pdb")?;
        prop_assert_eq!(symbols(&read), symbols(&frame));
        // PDB files have no bond orders
        prop_assert_eq!(read.topology().bonds(), frame.topology().bonds());
        check_rounded(read.positions(), frame.positions(), 3)?;
    }

    /// AMBER files have no topology, so this only needs the number of atoms.
    #[test]
    #[cfg(feature = "amber")]
    fn amber(
        atoms in prop::collection::vec((vector(), vector()), 1..30),
        lengths in prop::array::uniform3(1.0..999.0),
    ) {
        let mut frame = Frame::from_unitcell(UnitCell::new_from_lengths(lengths.into()));
        frame.add_velocities();
        for (position, velocity) in atoms {
            frame.add_atom_with_velocity(Atom::new("X"), position, velocity);
        }

        let read = round_trip(&frame, "nc")?;
        prop_assert_eq!(read.positions(), as_f32(frame.positions()));
        prop_assert_eq!(read.velocities().unwrap(), as_f32(frame.velocities().unwrap()));
        prop_assert_eq!(read.unit_cell().lengths(), as_f32(&[lengths])[0].into());
    }

    #[test]
    #[cfg(feature = "smi")]
    fn smi_without_rings(frame in molecule(0)) {
        check_smi_bonds(frame)?;
    }

    #[test]
    #[cfg(feature = "smi")]
    #[ignore = "known bug: some branches of ring atoms are written on the wrong atom"]
    fn smi_with_rings(frame in molecule(3)) {
        check_smi_bonds(frame)?;
    }

    #[test]
    #[cfg(feature = "smi")]
    #[ignore = "known bugs: `H` is written without brackets, and a charge of -2 as `--2`"]
    fn smi_charges(frame in molecule(0)) {
        // the order of the atoms can change, so sort them
        let atoms = |frame: &Frame| {
            let mut atoms: Vec<_> = frame
                .iter()
                .map(|atom| (atom.symbol.clone(), atom.charge as i64))
                .collect();
            atoms.sort();
            atoms
        };
        let read = round_trip(&frame, "smi")?;
        prop_assert_eq!(atoms(&read), atoms(&frame));
    }
}

/// Writing SMILES can change the order of the atoms. To compare the bonds, number
/// the atoms with their class (the 7 in `[C:7]`), which is kept by the round trip.
#[cfg(feature = "smi")]
fn check_smi_bonds(mut frame: Frame) -> Result<(), TestCaseError> {
    for i in 0..frame.len() {
        // the class is written before the charge, and this can not be read back
        frame[i].charge = 0.0;
        // start at 1, as a class of 0 is not written
        let class = Property::Double((i + 1) as f64);
        frame[i].properties.insert("smiles_class".into(), class);
    }

    let read = round_trip(&frame, "smi")?;
    prop_assert_eq!(read.len(), frame.len());

    // index in `frame` of each atom in `read`
    let original: Vec<usize> = read
        .iter()
        .map(|atom| {
            let class = atom.properties["smiles_class"].expect_string();
            class.parse::<usize>().unwrap() - 1
        })
        .collect();

    for (atom, &i) in read.iter().zip(&original) {
        prop_assert_eq!(&atom.symbol, &frame[i].symbol);
    }
    let read_bonds: BTreeMap<_, _> = bonds(&read)
        .into_iter()
        .map(|(bond, order)| (Bond::new(original[bond[0]], original[bond[1]]), order))
        .collect();
    prop_assert_eq!(read_bonds, bonds(&frame));
    Ok(())
}
