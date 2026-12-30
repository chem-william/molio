// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

// The README examples use XYZ files, so only run them as doctests when `xyz` is enabled.
#![cfg_attr(any(not(doctest), feature = "xyz"), doc = include_str!("../README.md"))]
mod angle;
mod atom;
mod bond;
mod connectivity;
mod dihedral;
mod error;
#[cfg(feature = "xyz")]
mod extendedxyzparser;
mod format;
mod formats;
mod frame;
mod improper;
mod periodic_table;
mod property;
mod residue;
mod topology;
mod trajectory;
mod unit_cell;

pub use crate::angle::Angle;
pub use crate::atom::Atom;
pub use crate::bond::{Bond, BondOrder};
pub use crate::dihedral::Dihedral;
pub use crate::error::{Error, Result};
pub use crate::format::FormatKind;
pub use crate::frame::Frame;
pub use crate::improper::Improper;
pub use crate::property::{Properties, PropertiesIter, PropertiesIterMut, Property, PropertyKind};
pub use crate::residue::{Residue, ResidueIter, ResidueMut};
pub use crate::topology::{Bonds, Topology};
pub use crate::trajectory::{Trajectory, TrajectoryReader, TrajectoryWriter};
pub use crate::unit_cell::{CellShape, UnitCell};
