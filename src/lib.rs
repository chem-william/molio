// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

// The README examples use XYZ files, so only run them as doctests when `xyz` is enabled.
#![cfg_attr(any(not(doctest), feature = "xyz"), doc = include_str!("../README.md"))]
pub mod angle;
pub mod atom;
pub mod bond;
pub mod connectivity;
pub mod dihedral;
pub mod error;
pub mod extendedxyzparser;
pub mod format;
pub mod formats;
pub mod frame;
pub mod improper;
pub mod property;
#[cfg(test)]
mod proptests;
pub mod residue;
pub mod topology;
pub mod trajectory;
pub mod unit_cell;

pub use crate::angle::Angle;
pub use crate::atom::Atom;
pub use crate::bond::{Bond, BondOrder};
pub use crate::connectivity::Connectivity;
pub use crate::dihedral::Dihedral;
pub use crate::error::{Error, Result};
pub use crate::format::FormatKind;
pub use crate::frame::Frame;
pub use crate::improper::Improper;
pub use crate::property::{Properties, Property, PropertyKind};
pub use crate::residue::{Residue, ResidueMut};
pub use crate::topology::Topology;
pub use crate::trajectory::{FrameIndex, Trajectory, TrajectoryReader, TrajectoryWriter};
pub use crate::unit_cell::{CellShape, UnitCell};
