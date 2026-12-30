// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use std::collections::BTreeMap;

use crate::{
    angle::Angle,
    bond::{Bond, BondOrder},
    dihedral::Dihedral,
    improper::Improper,
};

/// The bonds of a system, and the angles, dihedrals and impropers they form.
///
/// Only the bonds are stored. Angles, dihedrals and impropers are computed
/// from them each time they are requested.
#[derive(Default, Debug, Clone)]
pub struct Connectivity {
    /// Bonds and their orders in this connectivity (sorted by Bond for consistent iteration)
    pub(crate) bonds: BTreeMap<Bond, BondOrder>,
}

impl Connectivity {
    /// Returns the angles formed by the bonds, sorted.
    ///
    /// They are computed from the bonds on each call.
    #[must_use]
    pub fn angles(&self) -> Vec<Angle> {
        let neighbors = self.neighbors();
        let mut angles = Vec::new();
        // an angle is a central atom `j` and two of its neighbors
        for (j, around) in neighbors.iter().enumerate() {
            for (n, &i) in around.iter().enumerate() {
                for &k in &around[n + 1..] {
                    angles.push(Angle::new(i, j, k));
                }
            }
        }
        angles.sort_unstable();
        angles
    }

    /// Returns the dihedrals formed by the bonds, sorted.
    ///
    /// They are computed from the bonds on each call.
    #[must_use]
    pub fn dihedrals(&self) -> Vec<Dihedral> {
        let neighbors = self.neighbors();
        let mut dihedrals = Vec::new();
        // a dihedral is a central bond `j-k`, a neighbor `i` of `j` and a
        // neighbor `m` of `k`. `i == m` would be a 3-membered ring, not a
        // dihedral.
        for bond in self.bonds.keys() {
            let (j, k) = (bond[0], bond[1]);
            for &i in neighbors[j].iter().filter(|&&i| i != k) {
                for &m in neighbors[k].iter().filter(|&&m| m != j && m != i) {
                    dihedrals.push(Dihedral::new(i, j, k, m));
                }
            }
        }
        dihedrals.sort_unstable();
        dihedrals
    }

    /// Returns the impropers formed by the bonds, sorted.
    ///
    /// They are computed from the bonds on each call.
    #[must_use]
    pub fn impropers(&self) -> Vec<Improper> {
        let neighbors = self.neighbors();
        let mut impropers = Vec::new();
        // an improper is a central atom `j` and three of its neighbors
        for (j, around) in neighbors.iter().enumerate() {
            for (a, &i) in around.iter().enumerate() {
                for (b, &k) in around.iter().enumerate().skip(a + 1) {
                    for &m in &around[b + 1..] {
                        impropers.push(Improper::new(i, j, k, m));
                    }
                }
            }
        }
        impropers.sort_unstable();
        impropers
    }

    /// Returns, for each atom index, the atoms bonded to it.
    fn neighbors(&self) -> Vec<Vec<usize>> {
        // `bond[1]` is the larger index of a bond
        let len = self.bonds.keys().map(|bond| bond[1] + 1).max().unwrap_or(0);
        let mut neighbors = vec![Vec::new(); len];
        for bond in self.bonds.keys() {
            neighbors[bond[0]].push(bond[1]);
            neighbors[bond[1]].push(bond[0]);
        }
        neighbors
    }

    /// Add a bond between the atoms `i` and `j`. If the bond already exists,
    /// its bond order is set to `bond_order`.
    pub fn add_bond(&mut self, i: usize, j: usize, bond_order: BondOrder) {
        self.bonds.insert(Bond::new(i, j), bond_order);
    }

    /// Remove the bond between the atoms `i` and `j`, and return its bond
    /// order if they were bonded
    pub fn remove_bond(&mut self, i: usize, j: usize) -> Option<BondOrder> {
        // `Bond::new` panics for a bond between an atom and itself
        if i == j {
            return None;
        }
        self.bonds.remove(&Bond::new(i, j))
    }

    /// Get the bond order of the bond between `i` and `j`, if they are bonded
    pub fn bond_order(&self, i: usize, j: usize) -> Option<BondOrder> {
        // `Bond::new` panics for a bond between an atom and itself
        if i == j {
            return None;
        }
        self.bonds.get(&Bond::new(i, j)).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_add_bond() {
        let mut connectivity = Connectivity::default();
        // Add a bond
        connectivity.add_bond(1, 2, BondOrder::Single);

        // Check that the bond was added
        assert_eq!(connectivity.bonds.len(), 1);
        assert!(connectivity.bonds.contains_key(&Bond::new(1, 2)));

        // Check bond order
        assert_eq!(connectivity.bond_order(1, 2), Some(BondOrder::Single));

        // Adding the same bond again should not increase count
        connectivity.add_bond(1, 2, BondOrder::Double);
        assert_eq!(connectivity.bonds.len(), 1);

        // Check that the bond order was updated
        assert_eq!(connectivity.bond_order(1, 2), Some(BondOrder::Double));

        // Adding the same bond in reverse order should not increase count
        connectivity.add_bond(2, 1, BondOrder::Triple);
        assert_eq!(connectivity.bonds.len(), 1);

        // Check the bond order was updated
        assert_eq!(connectivity.bond_order(1, 2), Some(BondOrder::Triple));
    }

    #[test]
    fn test_remove_bond() {
        let mut connectivity = Connectivity::default();
        connectivity.add_bond(1, 2, BondOrder::Single);
        connectivity.add_bond(2, 3, BondOrder::Double);
        connectivity.add_bond(3, 4, BondOrder::Triple);

        assert_eq!(connectivity.bonds.len(), 3);

        // Remove a bond
        assert_eq!(connectivity.remove_bond(2, 1), Some(BondOrder::Single));
        assert_eq!(connectivity.bonds.len(), 2);
        assert!(!connectivity.bonds.contains_key(&Bond::new(1, 2)));

        // Removing a non-existent bond should do nothing
        assert_eq!(connectivity.remove_bond(1, 2), None);
        assert_eq!(connectivity.remove_bond(3, 3), None);
        assert_eq!(connectivity.bonds.len(), 2);
    }

    #[test]
    fn test_bond_order() {
        let mut connectivity = Connectivity::default();
        connectivity.add_bond(1, 2, BondOrder::Single);
        connectivity.add_bond(2, 3, BondOrder::Double);
        connectivity.add_bond(3, 4, BondOrder::Triple);

        // Check bond orders
        assert_eq!(connectivity.bond_order(1, 2), Some(BondOrder::Single));
        assert_eq!(connectivity.bond_order(2, 3), Some(BondOrder::Double));
        assert_eq!(connectivity.bond_order(3, 4), Some(BondOrder::Triple));

        // Check bond orders with reversed indices
        assert_eq!(connectivity.bond_order(2, 1), Some(BondOrder::Single));
        assert_eq!(connectivity.bond_order(3, 2), Some(BondOrder::Double));
        assert_eq!(connectivity.bond_order(4, 3), Some(BondOrder::Triple));

        // There is no bond order without a bond
        assert_eq!(connectivity.bond_order(1, 3), None);
        assert_eq!(connectivity.bond_order(1, 1), None);
    }

    #[test]
    fn test_angles_generation() {
        let mut connectivity = Connectivity::default();

        // Create a simple chain: 1-2-3
        connectivity.add_bond(1, 2, BondOrder::Single);
        connectivity.add_bond(2, 3, BondOrder::Single);

        let angles = connectivity.angles();
        assert_eq!(angles.len(), 1);
        assert!(angles.contains(&Angle::new(1, 2, 3)));

        // Add another atom to create a branch: 1-2-3
        //                                         |
        //                                         4
        connectivity.add_bond(2, 4, BondOrder::Single);

        let angles = connectivity.angles();
        assert_eq!(angles.len(), 3);
        assert!(angles.contains(&Angle::new(1, 2, 3)));
        assert!(angles.contains(&Angle::new(1, 2, 4)));
        assert!(angles.contains(&Angle::new(3, 2, 4)));
    }

    #[test]
    fn test_dihedrals_generation() {
        let mut connectivity = Connectivity::default();

        // Create a simple chain: 1-2-3-4
        connectivity.add_bond(1, 2, BondOrder::Single);
        connectivity.add_bond(2, 3, BondOrder::Single);
        connectivity.add_bond(3, 4, BondOrder::Single);

        let dihedrals = connectivity.dihedrals();
        assert_eq!(dihedrals.len(), 1);
        assert!(dihedrals.contains(&Dihedral::new(1, 2, 3, 4)));

        // Add another atom to create a branch: 1-2-3-4
        //                                          |
        //                                          5
        connectivity.add_bond(3, 5, BondOrder::Single);

        let dihedrals = connectivity.dihedrals();
        let impropers = connectivity.impropers();
        assert_eq!(dihedrals.len(), 2);
        assert_eq!(impropers.len(), 1);
        assert!(dihedrals.contains(&Dihedral::new(1, 2, 3, 4)));
        assert!(dihedrals.contains(&Dihedral::new(1, 2, 3, 5)));
        assert!(impropers.contains(&Improper::new(2, 3, 4, 5)));
    }

    #[test]
    fn test_dihedrals_in_both_directions() {
        // `dihedrals` starts from the central bond, which is stored with the
        // smaller atom first. That matches the order of the chain 3-0-1-2, but
        // not of the chain 12-19-18-16. Both must be found.
        let mut connectivity = Connectivity::default();

        connectivity.add_bond(3, 0, BondOrder::Single);
        connectivity.add_bond(0, 1, BondOrder::Single);
        connectivity.add_bond(1, 2, BondOrder::Single);

        connectivity.add_bond(12, 19, BondOrder::Single);
        connectivity.add_bond(19, 18, BondOrder::Single);
        connectivity.add_bond(18, 16, BondOrder::Single);

        assert_eq!(
            connectivity.dihedrals(),
            [Dihedral::new(3, 0, 1, 2), Dihedral::new(12, 19, 18, 16)]
        );
    }

    #[test]
    fn test_impropers_generation() {
        let mut connectivity = Connectivity::default();

        // Create a structure with potential improper:
        //       1
        //       |
        //   4---2---3
        connectivity.add_bond(1, 2, BondOrder::Single);
        connectivity.add_bond(2, 3, BondOrder::Single);
        connectivity.add_bond(2, 4, BondOrder::Single);

        let impropers = connectivity.impropers();
        assert_eq!(impropers.len(), 1);
        assert!(impropers.contains(&Improper::new(1, 2, 3, 4)));

        // Add another branch
        //       1
        //       |
        //   4---2---3
        //       |
        //       5
        connectivity.add_bond(2, 5, BondOrder::Single);

        let impropers = connectivity.impropers();
        assert_eq!(impropers.len(), 4);
        // All possible combinations with 2 as the central atom
        assert!(impropers.contains(&Improper::new(1, 2, 3, 4)));
        assert!(impropers.contains(&Improper::new(1, 2, 3, 5)));
        assert!(impropers.contains(&Improper::new(1, 2, 4, 5)));
        assert!(impropers.contains(&Improper::new(3, 2, 4, 5)));
    }

    #[test]
    fn test_rings() {
        let mut connectivity = Connectivity::default();

        // 3-membered ring: three angles, but no dihedral, since both ends of
        // one would be the same atom
        connectivity.add_bond(0, 1, BondOrder::Single);
        connectivity.add_bond(1, 2, BondOrder::Single);
        connectivity.add_bond(2, 0, BondOrder::Single);

        // 4-membered ring: one dihedral around each bond
        connectivity.add_bond(10, 11, BondOrder::Single);
        connectivity.add_bond(11, 12, BondOrder::Single);
        connectivity.add_bond(12, 13, BondOrder::Single);
        connectivity.add_bond(13, 10, BondOrder::Single);

        let angles = connectivity.angles();
        assert_eq!(angles.len(), 7);
        for angle in [
            Angle::new(1, 0, 2),
            Angle::new(0, 1, 2),
            Angle::new(0, 2, 1),
            Angle::new(13, 10, 11),
            Angle::new(10, 11, 12),
            Angle::new(11, 12, 13),
            Angle::new(12, 13, 10),
        ] {
            assert!(angles.contains(&angle));
        }

        let dihedrals = connectivity.dihedrals();
        assert_eq!(dihedrals.len(), 4);
        for dihedral in [
            Dihedral::new(13, 10, 11, 12),
            Dihedral::new(10, 11, 12, 13),
            Dihedral::new(11, 12, 13, 10),
            Dihedral::new(12, 13, 10, 11),
        ] {
            assert!(dihedrals.contains(&dihedral));
        }

        assert!(connectivity.impropers().is_empty());

        // Opening the 3-membered ring leaves one of its angles, around atom 2
        connectivity.remove_bond(0, 1);
        let angles = connectivity.angles();
        assert_eq!(angles.len(), 5);
        assert!(angles.contains(&Angle::new(0, 2, 1)));
        assert!(!angles.contains(&Angle::new(1, 0, 2)));
    }
}
