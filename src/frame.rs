// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::bond::BondOrder;
use crate::error::{Error, Result};
use crate::property::Properties;
use crate::residue::{Residue, ResidueMut};
use crate::unit_cell::UnitCell;
use crate::{atom::Atom, topology::Topology};
use std::ops::{Index, IndexMut};
use std::slice;

#[derive(Clone, Debug, Default)]
pub struct Frame {
    /// Index of the frame in the file it was read from
    index: Option<usize>,

    /// Unit cell of the system
    unit_cell: UnitCell,

    /// Properties stored in this frame
    pub properties: Properties,

    /// Positions of the particles
    positions: Vec<[f64; 3]>,

    /// Velocities of the particles.
    pub(crate) velocities: Option<Vec<[f64; 3]>>,

    /// Topology of the described system
    topology: Topology,
}

impl Frame {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    #[must_use]
    pub fn from_unit_cell(unit_cell: UnitCell) -> Self {
        Self {
            unit_cell,
            ..Self::default()
        }
    }

    /// Creates a frame with the atoms, bonds and residues of `topology`. The
    /// positions are zero.
    #[cfg(feature = "amber")]
    pub(crate) fn from_topology(topology: Topology) -> Self {
        Self {
            positions: vec![[0.0; 3]; topology.len()],
            topology,
            ..Self::default()
        }
    }

    /// Returns the index of this frame in the file it was read from, or `None`
    /// if it was not read from a file.
    ///
    /// This is set by [`TrajectoryReader`](crate::TrajectoryReader) when reading.
    ///
    #[cfg_attr(feature = "xyz", doc = "```")]
    #[cfg_attr(not(feature = "xyz"), doc = "```ignore")]
    /// use molio::{Frame, TrajectoryReader};
    ///
    /// let mut reader = TrajectoryReader::open("./src/tests-data/xyz/extended.xyz")?;
    /// assert_eq!(reader.read_at(2)?.index(), Some(2));
    /// assert_eq!(Frame::new().index(), None);
    /// # Ok::<(), molio::Error>(())
    /// ```
    #[must_use]
    pub fn index(&self) -> Option<usize> {
        self.index
    }

    /// Sets the index of this frame in the file it was read from.
    pub(crate) fn set_index(&mut self, index: usize) {
        self.index = Some(index);
    }

    /// Get a const reference to the topology of this frame
    ///
    /// It is not possible to get a modifiable reference to the topology,
    /// because it would then be possible to remove/add atoms without changing
    /// the actual positions and velocity storage. Instead, all the mutating
    /// functionalities of the topology are mirrored on the frame (adding and
    /// removing bonds, adding residues, *etc.*)
    #[must_use]
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Replaces the topology of this frame.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidTopology`] if `topology` does not contain as
    /// many atoms as this frame.
    pub fn set_topology(&mut self, topology: Topology) -> Result<()> {
        if topology.len() != self.len() {
            return Err(Error::InvalidTopology {
                message: format!(
                    "the topology contains {} atoms, but the frame contains {} atoms",
                    topology.len(),
                    self.len(),
                ),
            });
        }

        self.topology = topology;

        Ok(())
    }

    /// Get a reference to the unit cell of this [`Frame`]
    #[must_use]
    pub fn unit_cell(&self) -> &UnitCell {
        &self.unit_cell
    }

    /// Set the unit cell of this frame to `cell`
    pub fn set_unit_cell(&mut self, cell: UnitCell) {
        self.unit_cell = cell;
    }

    /// Returns the atoms in this frame.
    #[must_use]
    pub fn atoms(&self) -> &[Atom] {
        self.topology.atoms()
    }

    #[must_use]
    pub fn positions(&self) -> &[[f64; 3]] {
        &self.positions
    }

    pub fn positions_mut(&mut self) -> &mut [[f64; 3]] {
        self.positions.as_mut_slice()
    }

    #[must_use]
    pub fn velocities(&self) -> Option<&[[f64; 3]]> {
        self.velocities.as_deref()
    }

    pub fn velocities_mut(&mut self) -> Option<&mut [[f64; 3]]> {
        self.velocities.as_deref_mut()
    }

    /// Adds an atom at the given position.
    ///
    /// If this frame has velocities, the velocity of the new atom is set to zero.
    pub fn add_atom(&mut self, atom: Atom, position: [f64; 3]) {
        self.add_atom_with_velocity(atom, position, [0.0; 3]);
    }

    /// Adds an atom at the given position, with the given velocity.
    ///
    /// The velocity is ignored if this frame has no velocities. Call
    /// [`Self::add_velocities`] first to store them.
    pub fn add_atom_with_velocity(&mut self, atom: Atom, position: [f64; 3], velocity: [f64; 3]) {
        self.topology.add_atom(atom);
        self.positions.push(position);
        if let Some(velocities) = self.velocities.as_mut() {
            velocities.push(velocity);
        }
    }

    /// Remove all connectivity information in the frame's topology
    pub fn clear_bonds(&mut self) {
        self.topology.clear_bonds();
    }

    /// Adds a residue to this frame.
    ///
    /// # Errors
    ///
    /// Returns [`Error::AtomOutOfBounds`] if any atom in the given [`Residue`] is out of
    /// bounds, or [`Error::InvalidTopology`] if it is already part of another residue.
    pub fn add_residue(&mut self, residue: Residue) -> Result<()> {
        self.topology.add_residue(residue)
    }

    /// Returns mutable access to the name, id and properties of the residue at
    /// `index` in [`Topology::residues`], or `None` if `index` is out of bounds.
    ///
    /// ```
    /// use molio::{Atom, Frame, Residue};
    ///
    /// let mut frame = Frame::new();
    /// frame.add_atom(Atom::new("C"), [0.0; 3]);
    /// let mut residue = Residue::with_id("ALA", 1);
    /// residue.add_atom(0);
    /// frame.add_residue(residue)?;
    ///
    /// if let Some(residue) = frame.residue_mut(0) {
    ///     *residue.name = "GLY".into();
    ///     residue.properties.insert("chainid", "A");
    /// }
    /// assert_eq!(frame.topology().residues()[0].name, "GLY");
    /// # Ok::<(), molio::Error>(())
    /// ```
    pub fn residue_mut(&mut self, index: usize) -> Option<ResidueMut<'_>> {
        self.topology.residue_mut(index)
    }

    /// Removes the residue at `index` in [`Topology::residues`] and returns it, or
    /// returns `None` if `index` is out of bounds.
    ///
    /// The atoms of the residue stay in the frame. The residues after it move
    /// one index down.
    pub fn remove_residue(&mut self, index: usize) -> Option<Residue> {
        self.topology.remove_residue(index)
    }

    /// Removes all residues. Their atoms stay in the frame.
    pub fn clear_residues(&mut self) {
        self.topology.clear_residues();
    }

    /// Resizes this frame to contain `size` atoms.
    ///
    /// New atoms have no name and no symbol, and their positions and velocities
    /// are zero.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidTopology`] if any existing bond or residue contains an atom
    /// index >= `size`, and leaves the frame unchanged. Remove them first:
    ///
    /// ```
    /// use molio::{Atom, Frame, Residue};
    ///
    /// let mut frame = Frame::new();
    /// frame.add_atom(Atom::new("C"), [0.0; 3]);
    /// frame.add_atom(Atom::new("O"), [1.0; 3]);
    /// let mut water = Residue::with_id("HOH", 1);
    /// water.add_atom(1);
    /// frame.add_residue(water)?;
    ///
    /// assert!(frame.resize(1).is_err());
    /// frame.remove_residue(0);
    /// frame.resize(1)?;
    /// # Ok::<(), molio::Error>(())
    /// ```
    pub fn resize(&mut self, size: usize) -> Result<()> {
        self.topology.resize(size)?;
        self.positions.resize(size, [0.0; 3]);
        if let Some(velocities) = self.velocities.as_mut() {
            velocities.resize(size, [0.0; 3]);
        }
        Ok(())
    }

    /// Reserves capacity for at least `size` more atoms in this frame's
    /// [`Topology`], [positions](Self::positions) and
    /// [velocities](Self::velocities), if any.
    ///
    /// # Panics
    /// Panics if the new capacity of the underlying `Vec`s exceed `isize::MAX` bytes
    pub fn reserve(&mut self, size: usize) {
        self.topology.reserve(size);
        self.positions.reserve(size);
        if let Some(velocities) = &mut self.velocities {
            velocities.reserve(size);
        }
    }

    /// Add a bond in the system, between the atoms at index `i` and
    /// `j`.
    ///
    /// If there is already a bond between them, its order is set to
    /// `bond_order`:
    ///
    /// ```
    /// use molio::{Atom, BondOrder, Frame};
    ///
    /// let mut frame = Frame::new();
    /// frame.add_atom(Atom::new("C"), [0.0; 3]);
    /// frame.add_atom(Atom::new("O"), [1.2, 0.0, 0.0]);
    ///
    /// frame.add_bond(0, 1, BondOrder::Unknown)?;
    /// frame.add_bond(0, 1, BondOrder::Triple)?;
    /// assert_eq!(frame.topology().bond_order(0, 1), Some(BondOrder::Triple));
    /// # Ok::<(), molio::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`Error::AtomOutOfBounds`] if `i` or `j` is out of bounds, or
    /// [`Error::InvalidTopology`] if `i == j`.
    pub fn add_bond(&mut self, i: usize, j: usize, bond_order: BondOrder) -> Result<()> {
        self.topology.add_bond(i, j, bond_order)
    }

    /// Removes the bond between the atoms at index `i` and `j` and returns
    /// its [`BondOrder`], or returns `None` if there is no bond between them.
    ///
    /// ```
    /// use molio::{Atom, BondOrder, Frame};
    ///
    /// let mut frame = Frame::new();
    /// frame.add_atom(Atom::new("C"), [0.0; 3]);
    /// frame.add_atom(Atom::new("O"), [1.2, 0.0, 0.0]);
    /// frame.add_bond(0, 1, BondOrder::Triple)?;
    ///
    /// assert_eq!(frame.remove_bond(1, 0), Some(BondOrder::Triple));
    /// assert_eq!(frame.remove_bond(1, 0), None);
    /// # Ok::<(), molio::Error>(())
    /// ```
    pub fn remove_bond(&mut self, i: usize, j: usize) -> Option<BondOrder> {
        self.topology.remove_bond(i, j)
    }

    /// Adds velocities to this frame, set to zero for the atoms it already has.
    ///
    /// If this frame already has velocities, this does nothing.
    ///
    /// ```
    /// use molio::{Atom, Frame};
    ///
    /// let mut frame = Frame::new();
    /// frame.add_atom(Atom::new("O"), [0.0; 3]);
    /// assert_eq!(frame.velocities(), None);
    ///
    /// frame.add_velocities();
    /// frame.add_atom_with_velocity(Atom::new("H"), [1.0, 0.0, 0.0], [0.0, 0.5, 0.0]);
    /// assert_eq!(frame.velocities(), Some([[0.0; 3], [0.0, 0.5, 0.0]].as_slice()));
    /// ```
    pub fn add_velocities(&mut self) {
        if self.velocities.is_none() {
            self.velocities = Some(vec![[0.0; 3]; self.len()]);
        }
    }

    /// Returns the number of atoms in this frame.
    #[must_use]
    pub fn len(&self) -> usize {
        debug_assert_eq!(self.positions.len(), self.topology.len());

        if let Some(velocities) = self.velocities.as_ref() {
            debug_assert_eq!(self.positions.len(), velocities.len());
        }

        self.positions.len()
    }

    /// Returns `true` if this frame contains no atoms.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns an iterator over the atoms in this frame.
    pub fn iter(&self) -> slice::Iter<'_, Atom> {
        self.atoms().iter()
    }
}

impl Index<usize> for Frame {
    type Output = Atom;

    fn index(&self, index: usize) -> &Self::Output {
        &self.topology[index]
    }
}

impl IndexMut<usize> for Frame {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.topology[index]
    }
}

impl<'a> IntoIterator for &'a Frame {
    type Item = &'a Atom;
    type IntoIter = slice::Iter<'a, Atom>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

#[cfg(test)]
mod tests {
    use assert_approx_eq::assert_approx_eq;

    use super::*;
    use crate::{angle::Angle, bond::Bond};

    #[test]
    fn test_frame_indexing() {
        let mut frame = Frame::new();
        let atom1 = Atom {
            symbol: "H".to_string(),
            name: "hydrogen".to_string(),
            charge: 0.0,
            mass: 0.0,
            properties: Properties::new(),
        };
        let atom2 = Atom {
            symbol: "O".to_string(),
            name: "oxygen".to_string(),
            charge: 0.0,
            mass: 0.0,
            properties: Properties::new(),
        };

        frame.add_atom(atom1, [1.0, 2.0, 3.0]);
        frame.add_atom(atom2, [4.0, 5.0, 6.0]);

        // Test read access
        assert_eq!(frame[0].symbol, "H");
        assert_eq!(frame[1].symbol, "O");
        let pos = frame.positions();
        assert_approx_eq!(pos[0][0], 1.0);
        assert_approx_eq!(pos[1][0], 4.0);
    }

    #[test]
    fn test_frame_atoms() {
        let mut frame = Frame::new();
        assert!(frame.is_empty());

        frame.add_atom(Atom::new("H"), [1.0, 2.0, 3.0]);
        frame.add_atom(Atom::new("O"), [4.0, 5.0, 6.0]);

        assert_eq!(frame.len(), 2);
        assert!(!frame.is_empty());

        let symbols: Vec<_> = frame.atoms().iter().map(|atom| &atom.symbol).collect();
        assert_eq!(symbols, ["H", "O"]);
        assert!(frame.iter().eq(frame.atoms()));
        assert!((&frame).into_iter().eq(frame.atoms()));
    }

    #[test]
    fn test_frame_clone() {
        let mut frame = Frame::from_unit_cell(UnitCell::from_lengths([10.0, 10.0, 10.0]).unwrap());
        frame.add_atom(Atom::new("H"), [1.0, 2.0, 3.0]);
        frame.properties.insert("name", "water");

        let mut clone = frame.clone();
        clone.positions_mut()[0] = [0.0; 3];

        assert_eq!(frame.positions(), [[1.0, 2.0, 3.0]]);
        assert_eq!(clone.atoms(), frame.atoms());
        assert_eq!(clone.unit_cell(), frame.unit_cell());
        assert_eq!(clone.properties, frame.properties);
    }

    #[test]
    fn test_add_atom_velocities() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        assert!(frame.velocities().is_none());

        frame.add_velocities();
        frame.add_atom_with_velocity(Atom::new("H"), [0.0; 3], [1.0, 2.0, 3.0]);
        frame.add_atom(Atom::new("O"), [0.0; 3]);
        assert_eq!(frame.len(), 3);
        assert_eq!(
            frame.velocities().unwrap(),
            [[0.0; 3], [1.0, 2.0, 3.0], [0.0; 3]]
        );
    }

    #[test]
    fn test_reserve_velocities() {
        let mut frame = Frame::new();
        frame.add_velocities();
        frame.reserve(10);
        assert!(frame.velocities.as_ref().unwrap().capacity() >= 10);
    }

    #[test]
    fn test_bonds() {
        fn angles(frame: &Frame) -> Vec<Angle> {
            frame.topology().angles()
        }

        let mut frame = Frame::new();
        for symbol in ["C", "C", "C"] {
            frame.add_atom(Atom::new(symbol), [0.0; 3]);
        }
        frame.add_bond(0, 1, BondOrder::Single).unwrap();
        frame.add_bond(1, 2, BondOrder::Single).unwrap();
        assert_eq!(angles(&frame), [Angle::new(0, 1, 2)]);

        assert_eq!(frame.remove_bond(1, 0), Some(BondOrder::Single));
        assert_eq!(
            frame.topology().bonds().collect::<Vec<_>>(),
            [(Bond::new(1, 2), BondOrder::Single)]
        );
        assert!(angles(&frame).is_empty());

        assert_eq!(frame.remove_bond(0, 3), None);
        assert_eq!(frame.remove_bond(1, 1), None);
    }

    #[test]
    #[should_panic(expected = "index out of bounds")]
    fn test_frame_indexing_out_of_bounds() {
        let frame = Frame::new();
        let _ = frame[0];
    }
}
