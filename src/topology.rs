// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use std::{
    collections::{HashMap, btree_map},
    ops::{Index, IndexMut},
};

use crate::{
    angle::Angle,
    atom::Atom,
    bond::{Bond, BondOrder},
    connectivity::Connectivity,
    dihedral::Dihedral,
    error::{Error, Result},
    improper::Improper,
    residue::{Residue, ResidueMut},
};

#[derive(Default, Debug, Clone)]
pub struct Topology {
    /// Atoms in the system
    atoms: Vec<Atom>,

    /// Connectivity of the system
    connect: Connectivity,

    /// List of residues in the system
    residues: Vec<Residue>,

    /// Association between atom indices and residues indices
    residue_mapping: HashMap<usize, usize>,
}

impl Index<usize> for Topology {
    type Output = Atom;

    fn index(&self, index: usize) -> &Self::Output {
        &self.atoms[index]
    }
}

impl IndexMut<usize> for Topology {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.atoms[index]
    }
}

impl Topology {
    /// Returns the atoms in this topology.
    #[must_use]
    pub fn atoms(&self) -> &[Atom] {
        &self.atoms
    }

    /// Returns the residues in this topology.
    #[must_use]
    pub fn residues(&self) -> &[Residue] {
        &self.residues
    }

    /// Returns mutable access to the name, id and properties of the residue at
    /// `index`, or `None` if `index` is out of bounds.
    pub fn residue_mut(&mut self, index: usize) -> Option<ResidueMut<'_>> {
        let residue = self.residues.get_mut(index)?;
        Some(ResidueMut {
            name: &mut residue.name,
            id: &mut residue.id,
            properties: &mut residue.properties,
        })
    }

    /// Returns the current number of atoms in the topology.
    #[must_use]
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Checks whether [`Self`] is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Resizes the topology to contain `size` atoms.
    ///
    /// If `size` is larger than the current number of atoms, new atoms without
    /// a name or a symbol are appended.
    ///
    /// # Errors
    /// Returns [`Error::InvalidTopology`] if any existing bond or residue contains an atom
    /// index >= `size`. Remove them first with [`Self::remove_bond`] and
    /// [`Self::remove_residue`].
    pub fn resize(&mut self, size: usize) -> Result<()> {
        for bond in self.connect.bonds.keys() {
            if bond[0] >= size || bond[1] >= size {
                return Err(Error::InvalidTopology {
                    message: format!(
                        "can not resize the topology to contain {size} atoms as there is a bond between atoms {} and {}",
                        bond[0], bond[1]
                    ),
                });
            }
        }
        if let Some(atom_id) = self.residue_mapping.keys().find(|&&i| i >= size) {
            return Err(Error::InvalidTopology {
                message: format!(
                    "can not resize the topology to contain {size} atoms as atom {atom_id} is in a residue"
                ),
            });
        }
        self.atoms.resize(size, Atom::default());
        Ok(())
    }

    /// Reserves capacity for at least `size` more atoms.
    ///
    /// # Panics
    /// Panics if the new capacity exceeds `isize::MAX` bytes
    pub fn reserve(&mut self, size: usize) {
        self.atoms.reserve(size);
    }

    /// Returns an iterator over the bonds in the topology and their orders,
    /// sorted by bond.
    ///
    /// ```
    /// use molio::{Atom, Bond, BondOrder, Frame};
    ///
    /// let mut frame = Frame::new();
    /// for symbol in ["O", "C", "O"] {
    ///     frame.add_atom(Atom::new(symbol), [0.0; 3]);
    /// }
    /// frame.add_bond(1, 2, BondOrder::Double)?;
    /// frame.add_bond(1, 0, BondOrder::Double)?;
    ///
    /// let bonds: Vec<_> = frame.topology().bonds().collect();
    /// assert_eq!(
    ///     bonds,
    ///     [
    ///         (Bond::new(0, 1), BondOrder::Double),
    ///         (Bond::new(1, 2), BondOrder::Double),
    ///     ]
    /// );
    /// # Ok::<(), molio::Error>(())
    /// ```
    pub fn bonds(&self) -> Bonds<'_> {
        Bonds(self.connect.bonds.iter())
    }

    /// Returns all angles formed by the bonds in the topology, sorted.
    ///
    /// They are computed from the bonds on each call, so keep the result if
    /// you need it more than once.
    #[must_use]
    pub fn angles(&self) -> Vec<Angle> {
        self.connect.angles()
    }

    /// Returns all dihedrals formed by the bonds in the topology, sorted.
    ///
    /// They are computed from the bonds on each call, so keep the result if
    /// you need it more than once.
    #[must_use]
    pub fn dihedrals(&self) -> Vec<Dihedral> {
        self.connect.dihedrals()
    }

    /// Returns all improper torsions formed by the bonds in the topology,
    /// sorted.
    ///
    /// They are computed from the bonds on each call, so keep the result if
    /// you need it more than once.
    #[must_use]
    pub fn impropers(&self) -> Vec<Improper> {
        self.connect.impropers()
    }

    /// Adds an [`Atom`] to the end of this topology.
    pub fn add_atom(&mut self, atom: Atom) {
        self.atoms.push(atom);
    }

    /// Remove all bonding information in the `Topology` (bonds, angles, and dihedrals)
    pub fn clear_bonds(&mut self) {
        self.connect = Connectivity::default();
    }

    /// Adds a residue to this topology.
    ///
    /// # Errors
    ///
    /// Returns [`Error::AtomOutOfBounds`] if any atom in the given [`Residue`] is out of
    /// bounds, or [`Error::InvalidTopology`] if it is already part of another residue.
    pub fn add_residue(&mut self, residue: Residue) -> Result<()> {
        for atom_id in &residue {
            if atom_id >= self.len() {
                return Err(Error::AtomOutOfBounds {
                    index: atom_id,
                    len: self.len(),
                });
            }
            if self.residue_mapping.contains_key(&atom_id) {
                return Err(Error::InvalidTopology {
                    message: format!(
                        "can not add this residue: atom {atom_id} is already in another residue"
                    ),
                });
            }
        }

        let res_index = self.residues.len();
        self.residues.push(residue);

        // Update the mapping
        for atom_id in &self.residues[res_index] {
            self.residue_mapping.insert(atom_id, res_index);
        }

        Ok(())
    }

    /// Removes the residue at `index` in [`Self::residues`] and returns it, or
    /// returns `None` if `index` is out of bounds.
    ///
    /// The atoms of the residue stay in the topology. The residues after it
    /// move one index down.
    pub fn remove_residue(&mut self, index: usize) -> Option<Residue> {
        if index >= self.residues.len() {
            return None;
        }
        let removed = self.residues.remove(index);
        self.residue_mapping.retain(|_, residue_index| {
            if *residue_index == index {
                return false;
            }
            if *residue_index > index {
                *residue_index -= 1;
            }
            true
        });
        Some(removed)
    }

    /// Removes all residues. Their atoms stay in the topology.
    pub fn clear_residues(&mut self) {
        self.residues.clear();
        self.residue_mapping.clear();
    }

    /// Checks that `i` and `j` can form a bond: both are in bounds, and they
    /// are different atoms ([`Bond::new`] panics otherwise).
    // TODO: should this check be moved to Connectivity?
    fn check_bond_indices(&self, i: usize, j: usize) -> Result<()> {
        let len = self.len();
        if let Some(index) = [i, j].into_iter().find(|&index| index >= len) {
            return Err(Error::AtomOutOfBounds { index, len });
        }
        if i == j {
            return Err(Error::InvalidTopology {
                message: format!("can not have a bond between atom {i} and itself"),
            });
        }
        Ok(())
    }

    /// Adds a bond between the atoms at index `i` and `j`.
    ///
    /// If there is already a bond between them, its order is set to
    /// `bond_order`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::AtomOutOfBounds`] if `i` or `j` is out of bounds, or
    /// [`Error::InvalidTopology`] if `i == j`.
    pub fn add_bond(&mut self, i: usize, j: usize, bond_order: BondOrder) -> Result<()> {
        self.check_bond_indices(i, j)?;
        self.connect.add_bond(i, j, bond_order);
        Ok(())
    }

    /// Removes the bond between the atoms at index `i` and `j` and returns
    /// its [`BondOrder`], or returns `None` if there is no bond between them.
    pub fn remove_bond(&mut self, i: usize, j: usize) -> Option<BondOrder> {
        self.connect.remove_bond(i, j)
    }

    /// Returns the [`BondOrder`] of the bond between the atoms at index `i`
    /// and `j`, or `None` if there is no bond between them.
    ///
    /// ```
    /// use molio::{Atom, BondOrder, Frame};
    ///
    /// let mut frame = Frame::new();
    /// for symbol in ["O", "C", "O"] {
    ///     frame.add_atom(Atom::new(symbol), [0.0; 3]);
    /// }
    /// frame.add_bond(0, 1, BondOrder::Double)?;
    ///
    /// let topology = frame.topology();
    /// assert_eq!(topology.bond_order(1, 0), Some(BondOrder::Double));
    /// assert_eq!(topology.bond_order(1, 2), None);
    /// // an atom that does not exist has no bonds
    /// assert_eq!(topology.bond_order(1, 7), None);
    /// # Ok::<(), molio::Error>(())
    /// ```
    #[must_use]
    pub fn bond_order(&self, i: usize, j: usize) -> Option<BondOrder> {
        self.connect.bond_order(i, j)
    }

    /// Returns the [`Residue`] containing the specified atom index, if any.
    #[must_use]
    pub fn residue_for_atom(&self, index: usize) -> Option<&Residue> {
        self.residue_mapping
            .get(&index)
            .map(|&residue_index| &self.residues[residue_index])
    }

    /// Returns `true` if a bond links an atom of the residue at index `first`
    /// in [`Self::residues`] to an atom of the residue at index `second`.
    ///
    /// A residue is linked to itself. Returns `false` if `first` or `second`
    /// is out of bounds.
    ///
    /// ```
    /// use molio::{Atom, BondOrder, Frame, Residue};
    ///
    /// let mut frame = Frame::new();
    /// for (index, name) in ["ALA", "GLY", "HOH"].into_iter().enumerate() {
    ///     frame.add_atom(Atom::new("C"), [0.0; 3]);
    ///     let mut residue = Residue::new(name);
    ///     residue.add_atom(index);
    ///     frame.add_residue(residue)?;
    /// }
    /// frame.add_bond(0, 1, BondOrder::Single)?;
    ///
    /// let topology = frame.topology();
    /// assert!(topology.are_linked(0, 1));
    /// assert!(!topology.are_linked(1, 2));
    /// # Ok::<(), molio::Error>(())
    /// ```
    #[must_use]
    pub fn are_linked(&self, first: usize, second: usize) -> bool {
        let (Some(first_residue), Some(second_residue)) =
            (self.residues.get(first), self.residues.get(second))
        else {
            return false;
        };
        if first == second {
            return true;
        }

        first_residue.iter().any(|i| {
            second_residue
                .iter()
                .any(|j| self.connect.bond_order(i, j).is_some())
        })
    }
}

/// Iterator over the bonds of a [`Topology`] and their orders, sorted by bond.
/// It is returned by [`Topology::bonds`].
#[derive(Clone, Debug)]
pub struct Bonds<'a>(btree_map::Iter<'a, Bond, BondOrder>);

impl Iterator for Bonds<'_> {
    type Item = (Bond, BondOrder);

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next().map(|(&bond, &order)| (bond, order))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.0.size_hint()
    }
}

impl DoubleEndedIterator for Bonds<'_> {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.0.next_back().map(|(&bond, &order)| (bond, order))
    }
}

impl ExactSizeIterator for Bonds<'_> {}

#[cfg(test)]
mod tests {
    use super::{Atom, BondOrder, Error, Residue, Topology};

    #[test]
    fn check_size() {
        let mut topology = Topology::default();
        assert_eq!(topology.len(), 0);

        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));
        assert_eq!(topology.len(), 2);
    }

    #[test]
    fn resize_success() {
        let mut topology = Topology::default();
        topology.add_atom(Atom::new("C"));

        // Resize to a larger size should succeed
        assert!(topology.resize(3).is_ok());
        assert_eq!(topology.len(), 3);
        assert_eq!(topology[0], Atom::new("C"));
        assert_eq!(topology[2], Atom::default());

        // Resize to the same size should succeed
        assert!(topology.resize(3).is_ok());
        assert_eq!(topology.len(), 3);

        // Resize to a smaller size should succeed when no bonds exist
        assert!(topology.resize(2).is_ok());
        assert_eq!(topology.len(), 2);
    }

    #[test]
    fn check_resize_with_bonds() {
        let mut topology = Topology::default();

        // Add three atoms
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));
        topology.add_atom(Atom::new("O"));

        // Add a bond
        assert!(topology.add_bond(0, 2, BondOrder::Single).is_ok());

        // Resize to a smaller size that would break the bond should fail
        let result = topology.resize(2);
        assert!(result.is_err());

        // Topology size should remain unchanged
        assert_eq!(topology.len(), 3);
    }

    #[test]
    fn add_bond() {
        let mut topology = Topology::default();

        // Add atoms
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));

        // Adding a valid bond should succeed
        assert!(topology.add_bond(0, 1, BondOrder::Single).is_ok());

        // Adding it again sets its order
        assert!(topology.add_bond(1, 0, BondOrder::Double).is_ok());
        assert_eq!(topology.bonds().len(), 1);
        assert_eq!(topology.bond_order(0, 1), Some(BondOrder::Double));

        // Adding an out-of-bounds bond should fail
        let error = topology.add_bond(0, 2, BondOrder::Single).unwrap_err();
        assert!(matches!(error, Error::AtomOutOfBounds { index: 2, len: 2 }));
        assert_eq!(
            error.to_string(),
            "atom index 2 is out of bounds for 2 atoms"
        );
    }

    #[test]
    fn remove_bond() {
        let mut topology = Topology::default();

        // Add atoms
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));

        // Add a bond
        assert!(topology.add_bond(0, 1, BondOrder::Single).is_ok());

        // Removing an existing bond returns its order
        assert_eq!(topology.remove_bond(1, 0), Some(BondOrder::Single));

        // Bond should no longer exist
        assert_eq!(topology.bond_order(0, 1), None);

        // There is nothing to remove without a bond
        assert_eq!(topology.remove_bond(0, 1), None);

        // An atom that is out of bounds has no bonds
        assert_eq!(topology.remove_bond(0, 2), None);
    }

    #[test]
    fn add_residue() {
        let mut topology = Topology::default();

        // Add atoms
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));
        topology.add_atom(Atom::new("O"));

        // Create a residue
        let mut residue = Residue::with_id("ALA", 1);
        residue.add_atom(0);
        residue.add_atom(1);

        // Adding a valid residue should succeed
        assert!(topology.add_residue(residue).is_ok());
        assert_eq!(topology.residues().len(), 1);

        // Create another residue with an atom already assigned to the first residue
        let mut residue2 = Residue::with_id("GLY", 2);
        residue2.add_atom(1); // Already in first residue
        residue2.add_atom(2);

        // Adding a residue with overlapping atoms should fail
        let error = topology.add_residue(residue2).unwrap_err();
        assert!(matches!(error, Error::InvalidTopology { .. }));
        assert_eq!(
            error.to_string(),
            "can not add this residue: atom 1 is already in another residue"
        );
        assert_eq!(topology.residues().len(), 1);
    }

    #[test]
    fn add_residue_out_of_bounds() {
        let mut topology = Topology::default();
        topology.add_atom(Atom::new("C"));

        let mut residue = Residue::with_id("ALA", 1);
        residue.add_atom(0);
        residue.add_atom(1);

        let error = topology.add_residue(residue.clone()).unwrap_err();
        assert!(matches!(error, Error::AtomOutOfBounds { index: 1, len: 1 }));
        assert!(topology.residues().is_empty());
        assert!(topology.residue_for_atom(0).is_none());

        // the same residue is fine once the atom exists
        topology.add_atom(Atom::new("H"));
        topology.add_residue(residue).unwrap();
    }

    #[test]
    fn check_resize_with_residues() {
        let mut topology = Topology::default();
        topology.resize(3).unwrap();
        let mut residue = Residue::with_id("ALA", 1);
        residue.add_atom(1);
        topology.add_residue(residue).unwrap();

        let error = topology.resize(1).unwrap_err();
        assert!(matches!(error, Error::InvalidTopology { .. }));
        assert!(error.to_string().contains("atom 1 is in a residue"));
        assert_eq!(topology.len(), 3);

        // atoms outside of the residue can still be removed
        topology.resize(2).unwrap();
        assert_eq!(topology.len(), 2);
        topology.resize(4).unwrap();
        assert_eq!(topology.residues()[0].iter().collect::<Vec<_>>(), [1]);
    }

    #[test]
    fn remove_residues() {
        let mut topology = Topology::default();
        topology.resize(6).unwrap();
        for (name, first) in [("ALA", 0), ("GLY", 2), ("HOH", 4)] {
            let mut residue = Residue::new(name);
            residue.add_atom(first);
            residue.add_atom(first + 1);
            topology.add_residue(residue).unwrap();
        }
        let name = |topology: &Topology, atom| {
            topology
                .residue_for_atom(atom)
                .map(|residue| residue.name.clone())
        };

        assert!(topology.remove_residue(3).is_none());
        assert_eq!(topology.residues().len(), 3);

        let mut removed = topology.remove_residue(1).unwrap();
        assert_eq!(removed.name, "GLY");
        assert_eq!(topology.len(), 6);
        assert_eq!(topology.residues().len(), 2);
        assert_eq!(name(&topology, 0).unwrap(), "ALA");
        assert_eq!(name(&topology, 2), None);
        assert_eq!(name(&topology, 4).unwrap(), "HOH");

        // its atoms can be in another residue now
        removed.name = "SER".into();
        topology.add_residue(removed).unwrap();
        assert_eq!(name(&topology, 3).unwrap(), "SER");

        // the last atoms can be removed once they are not in a residue
        assert!(topology.resize(4).is_err());
        topology.remove_residue(1).unwrap();
        topology.resize(4).unwrap();

        topology.clear_residues();
        assert!(topology.residues().is_empty());
        assert_eq!(name(&topology, 0), None);
        assert_eq!(topology.len(), 4);
        topology.resize(0).unwrap();
    }

    #[test]
    fn residue_for_atom() {
        let mut topology = Topology::default();

        // Add atoms
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));

        // Create and add a residue
        let mut residue = Residue::with_id("ALA", 1);
        residue.add_atom(0);
        assert!(topology.add_residue(residue).is_ok());

        // Should find residue for atom 0
        let found = topology.residue_for_atom(0);
        assert!(found.is_some());
        assert_eq!(found.unwrap().name, "ALA");

        // Should not find residue for atom 1
        assert!(topology.residue_for_atom(1).is_none());
    }

    #[test]
    fn residue_mut() {
        let mut topology = Topology::default();
        topology.add_atom(Atom::new("C"));
        let mut residue = Residue::with_id("ALA", 1);
        residue.add_atom(0);
        topology.add_residue(residue).unwrap();

        let residue = topology.residue_mut(0).unwrap();
        *residue.name = "GLY".into();
        *residue.id = Some(7);
        residue.properties.insert("chainid", "A");

        let residue = topology.residue_for_atom(0).unwrap();
        assert_eq!(residue.name, "GLY");
        assert_eq!(residue.id, Some(7));
        assert_eq!(residue.properties["chainid"].expect_str(), "A");

        assert!(topology.residue_mut(1).is_none());
    }

    #[test]
    fn are_linked() {
        let mut topology = Topology::default();

        // Add atoms
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));
        topology.add_atom(Atom::new("O"));
        topology.add_atom(Atom::new("N"));

        // Create and add two residues
        let mut residue1 = Residue::with_id("ALA", 1);
        residue1.add_atom(0);
        residue1.add_atom(1);
        assert!(topology.add_residue(residue1).is_ok());

        let mut residue2 = Residue::with_id("GLY", 2);
        residue2.add_atom(2);
        residue2.add_atom(3);
        assert!(topology.add_residue(residue2).is_ok());

        // Initially residues are not linked
        assert!(!topology.are_linked(0, 1));

        // Add a bond between atoms in different residues
        assert!(topology.add_bond(1, 2, BondOrder::Single).is_ok());

        // Now residues should be linked
        assert!(topology.are_linked(0, 1));
        assert!(topology.are_linked(1, 0));

        // Same residue is always linked to itself
        assert!(topology.are_linked(0, 0));

        // A residue that does not exist is not linked to anything
        assert!(!topology.are_linked(0, 2));
        assert!(!topology.are_linked(2, 2));
    }

    #[test]
    fn bond_with_itself_is_an_error() {
        let mut topology = Topology::default();
        topology.add_atom(Atom::new("C"));
        topology.add_atom(Atom::new("H"));
        topology.add_bond(0, 1, BondOrder::Single).unwrap();

        let error = topology.add_bond(0, 0, BondOrder::Single).unwrap_err();
        assert!(matches!(error, Error::InvalidTopology { .. }));
        assert_eq!(topology.remove_bond(1, 1), None);
        assert_eq!(topology.bond_order(0, 0), None);

        // the existing bond is untouched
        assert_eq!(topology.bond_order(0, 1), Some(BondOrder::Single));
    }
}
