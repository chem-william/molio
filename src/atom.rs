// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::periodic_table;
use crate::property::Properties;

#[derive(Debug, Default, Clone, PartialEq)]
pub struct Atom {
    pub name: String,
    pub symbol: String,
    pub mass: f64,
    pub charge: f64,
    pub properties: Properties,
}

impl Atom {
    /// Creates an atom whose name and symbol are both `name`.
    ///
    /// See [`Self::with_symbol`] for the mass of the atom.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        let name = name.into();
        Self::with_symbol(name.clone(), name)
    }

    /// Creates an atom with the given `name` and `symbol`.
    ///
    /// If `symbol` is the symbol of an element, the mass of the atom is the
    /// mass of this element. Otherwise it is zero. The case of a symbol of
    /// one or two letters does not matter.
    ///
    /// ```
    /// use molio::Atom;
    ///
    /// assert_eq!(Atom::new("O").mass, 15.999);
    /// assert_eq!(Atom::with_symbol("CA", "C").mass, 12.011);
    /// assert_eq!(Atom::new("CA").mass, 40.078); // calcium
    /// assert_eq!(Atom::new("OW1").mass, 0.0);
    /// ```
    ///
    /// The mass is only set here: changing [`symbol`](Self::symbol) afterwards
    /// does not change it.
    #[must_use]
    pub fn with_symbol(name: impl Into<String>, symbol: impl Into<String>) -> Self {
        let symbol = symbol.into();
        Self {
            name: name.into(),
            mass: periodic_table::mass(&symbol).unwrap_or(0.0),
            symbol,
            charge: 0.0,
            properties: Properties::new(),
        }
    }
}
