// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::property::{Properties, Property};
use std::collections::{BTreeSet, btree_set};
use std::iter::Copied;

#[cfg(feature = "pdb")]
#[derive(Default, Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
// the specific order of the struct matters in the following when deriving `[Ord]`
// if resname is not compared last, tests will fail
pub(crate) struct FullResidueId {
    /// Chain identifier
    pub chain: char,

    /// Residue id
    pub resid: i64,

    /// Insertion code of the residue
    pub insertion_code: char,

    /// Residue name
    // This needs to come after `insertion_code`
    pub resname: String,
}

#[derive(Default, Debug, Clone, PartialEq)]
pub struct Residue {
    /// Name of the residue
    pub name: String,

    /// Index of the residue in the initial topology file
    pub id: Option<i64>,

    /// Indexes of the atoms in this residue. These indexes refers to the
    /// associated topology.
    atoms: BTreeSet<usize>,

    /// Additional properties of this residue
    pub properties: Properties,
}

/// Mutable access to a [`Residue`] that is part of a topology, returned by
/// [`Frame::residue_mut`](crate::Frame::residue_mut) and
/// [`Topology::residue_mut`](crate::Topology::residue_mut).
///
/// The atoms of the residue can not be changed, because the topology keeps
/// track of which residue each atom belongs to.
#[derive(Debug)]
pub struct ResidueMut<'a> {
    /// Name of the residue
    pub name: &'a mut String,

    /// Index of the residue in the initial topology file
    pub id: &'a mut Option<i64>,

    /// Additional properties of this residue
    pub properties: &'a mut Properties,
}

impl Residue {
    /// Creates a residue called `name`, without an id.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            ..Default::default()
        }
    }

    /// Creates a residue called `name` with the given `id`.
    #[must_use]
    pub fn with_id(name: impl Into<String>, id: i64) -> Self {
        Self {
            name: name.into(),
            id: Some(id),
            ..Default::default()
        }
    }

    /// Add an atom with index `i` to this residue.
    ///
    /// If the atom is already in the residue, this does nothing.
    pub fn add_atom(&mut self, index: usize) {
        self.atoms.insert(index);
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Checks whether [`Self`] is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Returns an iterator over the indexes of the atoms in this residue, in
    /// increasing order.
    pub fn iter(&self) -> ResidueIter<'_> {
        ResidueIter(self.atoms.iter().copied())
    }

    /// Check if the residue contains a given atom with index `i`
    #[must_use]
    pub fn contains(&self, index: usize) -> bool {
        self.atoms.contains(&index)
    }

    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Property> {
        self.properties.get(name)
    }
}

impl<'a> IntoIterator for &'a Residue {
    type Item = usize;
    type IntoIter = ResidueIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Iterator over the indexes of the atoms in a [`Residue`], in increasing
/// order. It is returned by [`Residue::iter`].
#[derive(Clone, Debug)]
pub struct ResidueIter<'a>(Copied<btree_set::Iter<'a, usize>>);

impl Iterator for ResidueIter<'_> {
    type Item = usize;

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next()
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.0.size_hint()
    }
}

impl DoubleEndedIterator for ResidueIter<'_> {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.0.next_back()
    }
}

impl ExactSizeIterator for ResidueIter<'_> {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iter_yields_atoms_in_order() {
        let mut residue = Residue::new("ALA");
        residue.add_atom(3);
        residue.add_atom(1);
        residue.add_atom(2);

        assert_eq!(residue.iter().collect::<Vec<_>>(), [1, 2, 3]);
        assert_eq!(residue.iter().rev().collect::<Vec<_>>(), [3, 2, 1]);
        assert_eq!(residue.iter().len(), 3);
        assert!(residue.iter().eq(&residue));
    }
}
