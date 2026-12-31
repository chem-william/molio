// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::atom::Atom;
use crate::bond::BondOrder;
use crate::periodic_table;
use crate::property::Property;
use crate::residue::Residue;
use crate::topology::Topology;
use crate::{
    error::{FormatError, FormatResult},
    format::{Codec, TextFile},
    frame::Frame,
};
use log::warn;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufWriter, Seek, Write};
use yowl::feature::BondKind;
use yowl::feature::{AtomKind, Symbol};
use yowl::graph::Builder;
use yowl::read::Trace;
use yowl::read::read;

/// Currently, we're not handling '`CurlySMILES`'
pub struct SMIFormat;

/// A step in writing a molecule as SMILES.
enum WriteStep {
    /// Write the atom `current`, bonded to the already written atom `previous`.
    /// They are the same for the first atom of a molecule.
    Atom {
        previous: usize,
        current: usize,
        starts_branch: bool,
    },
    /// Close the branch after all of its atoms are written.
    EndBranch,
}

/// The SMILES symbol of a bond. Bond orders that SMILES can not represent are
/// written like single bonds, without a symbol.
fn bond_symbol(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Unknown => "~",
        BondOrder::Double => "=",
        BondOrder::Triple => "#",
        BondOrder::Quadruple => "$",
        BondOrder::Down => "\\",
        BondOrder::Up => "/",
        BondOrder::Single
        | BondOrder::DativeR
        | BondOrder::DativeL
        | BondOrder::Amide
        | BondOrder::Quintuple => "",
        BondOrder::Aromatic => ":",
    }
}

/// Returns `order` as seen when going from the atom `from` to the atom `to`.
/// The direction of a [`BondOrder::Up`] or [`BondOrder::Down`] bond is the one
/// from the atom with the lower index.
fn directed(order: BondOrder, from: usize, to: usize) -> BondOrder {
    match order {
        BondOrder::Up if from > to => BondOrder::Down,
        BondOrder::Down if from > to => BondOrder::Up,
        order => order,
    }
}

impl From<BondKind> for BondOrder {
    fn from(value: BondKind) -> Self {
        match value {
            BondKind::Elided | BondKind::Single => BondOrder::Single,
            BondKind::Double => BondOrder::Double,
            BondKind::Triple => BondOrder::Triple,
            BondKind::Quadruple => BondOrder::Quadruple,
            BondKind::Aromatic => BondOrder::Aromatic,
            BondKind::Up => BondOrder::Up,
            BondKind::Down => BondOrder::Down,
        }
    }
}

impl SMIFormat {
    /// Returns whether `s` is an element that a SMILES can have without
    /// brackets. Hydrogen is not one of them.
    fn is_aliphatic_organic(s: &str) -> bool {
        matches!(
            s,
            "B" | "C" | "N" | "O" | "S" | "P" | "F" | "Cl" | "Br" | "I"
        )
    }

    fn is_chirality_tag(s: &str) -> bool {
        matches!(s, "TH" | "SP" | "TB" | "OH" | "AL")
    }

    fn find_rings(adj_list: &[Vec<usize>]) -> HashMap<usize, usize> {
        let mut ring_atoms = HashMap::new();

        let n_atoms = adj_list.len();

        let mut hit_atoms = vec![false; n_atoms];
        let mut ring_bonds: HashSet<(usize, usize)> = HashSet::new();

        // Start from the first atom that was not processed yet.
        while let Some(current_atom) = hit_atoms.iter().position(|&b| !b) {
            // Mark it as processed.
            hit_atoms[current_atom] = true;

            // If this atom has no neighbors, it cannot be part of any ring → skip.
            if adj_list[current_atom].is_empty() {
                continue;
            }

            // We'll perform a DFS starting from `current_atom`, treating `(current, previous)` as the state.
            // Initialize stack with (start, previous = start).
            let mut stack: Vec<(usize, usize)> = Vec::new();
            stack.push((current_atom, current_atom));

            // As long as there are atoms to process in this connected component...
            while let Some((cur, prev)) = stack.pop() {
                let current = cur;
                let previous = prev;

                // For each neighbor of `current`, in reverse order to match C++'s use of a reverse‐iterator:
                for &neighbor in adj_list[current].iter().rev() {
                    // Skip backtracking to the immediate parent.
                    if neighbor == previous {
                        continue;
                    }

                    // If we have already “hit” this neighbor and have **not** yet marked `current` as hit,
                    // that means we've found a ring bond coming “backward” to an already‐seen vertex.
                    //
                    // In the original C++, they checked `if (hit_atoms[neighbor] && !hit_atoms[current_atom])`
                    // to ensure they only count each ring once, in the moment they first discover that bond.
                    if hit_atoms[neighbor] && !hit_atoms[current] {
                        // Canonicalize the unordered pair as (min, max).
                        let bond = if neighbor < current {
                            (neighbor, current)
                        } else {
                            (current, neighbor)
                        };

                        // If this bond has already been recorded, skip it.
                        if ring_bonds.contains(&bond) {
                            continue;
                        }

                        // Otherwise, insert it and increment ring‐count for `neighbor`.
                        ring_bonds.insert(bond);

                        // Increment ring count for `neighbor`:
                        let count = ring_atoms.entry(neighbor).or_insert(0);
                        *count += 1;

                        // We do NOT re‐push neighbor, because that “branch” of search is done—it closed a loop.
                        continue;
                    }

                    // If the neighbor has not been hit yet, push it onto the stack to continue DFS.
                    if !hit_atoms[neighbor] {
                        stack.push((neighbor, current));
                    }
                }

                // Now that all neighbors of `current` have been considered, mark `current` as hit.
                hit_atoms[current] = true;
            }
        }

        ring_atoms
    }

    /// Returns, for each atom, the atoms to write as its continuations, in order,
    /// and its position in the order in which all atoms are written.
    ///
    /// These are the bonds of a depth-first walk. The remaining bonds close
    /// rings, so a neighbor reached first through a ring is not included.
    fn find_children(adj_list: &[Vec<usize>]) -> (Vec<Vec<usize>>, Vec<usize>) {
        let mut children = vec![Vec::new(); adj_list.len()];
        let mut visited = vec![false; adj_list.len()];
        let mut positions = vec![0; adj_list.len()];
        let mut count = 0;

        for start in 0..adj_list.len() {
            if visited[start] {
                continue;
            }
            let mut stack = vec![(start, start)];
            while let Some((previous, current)) = stack.pop() {
                if visited[current] {
                    continue;
                }
                visited[current] = true;
                positions[current] = count;
                count += 1;
                if current != previous {
                    children[previous].push(current);
                }
                for &neighbor in adj_list[current].iter().rev() {
                    stack.push((current, neighbor));
                }
            }
        }

        (children, positions)
    }

    /// Returns the chirality tag to write for the atom `current`, or an empty
    /// string if it has none. Warns if there is one that can not be written.
    fn written_chirality<'a>(
        atom: &'a Atom,
        current: usize,
        previous: Option<usize>,
        neighbors: &[usize],
        children: &[usize],
        positions: &[usize],
    ) -> Cow<'a, str> {
        let chirality = atom
            .properties
            .get("chirality")
            .and_then(Property::as_str)
            .unwrap_or_default();
        if chirality.is_empty() {
            return "".into();
        }
        let Some(tag) = SMIFormat::chirality_tag(chirality) else {
            warn!("invalid chirality tag '{chirality}'");
            return "".into();
        };

        // The rings come before the children. The ones that start at this atom
        // are first, numbered in the order in which they are closed.
        let is_ring = |atom: &&usize| Some(**atom) != previous && !children.contains(atom);
        let mut rings: Vec<usize> = neighbors.iter().filter(is_ring).copied().collect();
        rings.sort_by_key(|&atom| {
            let starts_here = positions[atom] > positions[current];
            (
                !starts_here,
                if starts_here { positions[atom] } else { atom },
            )
        });

        let after = rings.into_iter().chain(children.iter().copied());
        let has_hydrogen = SMIFormat::has_hydrogen(atom);
        match SMIFormat::reorder_chirality(&tag, current, has_hydrogen, previous, after) {
            Some(reordered) if reordered == tag => tag,
            Some(reordered) => reordered.to_string().into(),
            None => {
                warn!("the chirality '{chirality}' can not be written for this order of the atoms");
                "".into()
            }
        }
    }

    /// Returns `true` if `atom` has hydrogens that are not atoms of the frame.
    fn has_hydrogen(atom: &Atom) -> bool {
        let count = atom.properties.get("hydrogen_count");
        count
            .and_then(SMIFormat::integer_property)
            .is_some_and(|count| count > 0)
    }

    /// Converts the `chirality` of the atom `center` between two orders of its
    /// neighbors: the one of a SMILES, given in `before` and `after`, and the
    /// one of their indexes, which is the order for the property of the atom.
    ///
    /// In a SMILES, the implicit hydrogen (or lone pair) of the atom comes
    /// between `before`, the atom in front of it if any, and `after`. In the
    /// order of the indexes, it has the index of the atom itself.
    ///
    /// Returns `None` if there is no chirality in the other order that we know.
    fn reorder_chirality(
        chirality: &str,
        center: usize,
        has_hydrogen: bool,
        before: Option<usize>,
        after: impl Iterator<Item = usize>,
    ) -> Option<&str> {
        let mut order: Vec<usize> = before.into_iter().chain([center]).chain(after).collect();
        let neighbors = order.len() - 1;
        if neighbors < 3 {
            return Some(chirality);
        }
        if neighbors > 3 && !has_hydrogen {
            order.retain(|&index| index != center);
        }

        // swapping two neighbors gives the mirror image
        let swaps: usize = (0..order.len())
            .map(|i| order[i..].iter().filter(|&&j| j < order[i]).count())
            .sum();
        match chirality {
            _ if swaps == 0 => Some(chirality),
            "@" | "@@" if swaps % 2 == 0 => Some(chirality),
            "@" => Some("@@"),
            "@@" => Some("@"),
            _ => None,
        }
    }

    /// Returns the SMILES of a `chirality` property, which is either written
    /// like in a SMILES (`@`, `@@`, `@SP1`), or like in chemfiles (`CCW`, `CW`,
    /// `CCW SP1`). Returns `None` if it is not valid.
    fn chirality_tag(chirality: &str) -> Option<Cow<'_, str>> {
        match chirality {
            "@" | "CCW" => return Some("@".into()),
            "@@" | "CW" => return Some("@@".into()),
            _ => {}
        }
        let class = chirality
            .strip_prefix("CCW ")
            .or_else(|| chirality.strip_prefix('@'))?;
        let (name, number) = class.split_at_checked(2)?;
        let is_valid = SMIFormat::is_chirality_tag(name)
            && matches!(number.len(), 1 | 2)
            && number.bytes().all(|c| c.is_ascii_digit());
        is_valid.then(|| format!("@{class}").into())
    }

    /// Returns the symbol of the element of `atom` in the case that SMILES
    /// needs, as other formats also have symbols like `FE`.
    fn element_symbol(atom: &Atom) -> FormatResult<Cow<'_, str>> {
        let symbol = atom.symbol.as_str();
        if symbol == "*" {
            return Ok(symbol.into());
        }
        if periodic_table::mass(symbol).is_none() {
            return Err(FormatError::Message(format!(
                "'{}' is not the symbol of an element, it can not be written in SMILES format",
                symbol.escape_debug()
            )));
        }

        // all of these have one or two ASCII letters
        let (first, second) = symbol.split_at(1);
        if first.bytes().all(|c| c.is_ascii_uppercase())
            && second.bytes().all(|c| c.is_ascii_lowercase())
        {
            return Ok(symbol.into());
        }
        Ok((first.to_ascii_uppercase() + &second.to_ascii_lowercase()).into())
    }

    /// Returns `Some(int_part)` if `value` has no fractional part;
    /// otherwise returns `None`.
    fn as_integer(value: f64) -> Option<i32> {
        if value.fract() == 0.0 && value != 0.0 {
            // Casting is safe because we know there’s no fractional portion.
            Some(value as i32)
        } else {
            None
        }
    }

    /// Returns the value of `property` if it is a number without a fractional
    /// part, or a string with one. The reader stores the class of an atom as a
    /// string.
    fn integer_property(property: &Property) -> Option<i64> {
        match *property {
            Property::Integer(value) => Some(value),
            Property::Double(value) => (value.fract() == 0.0).then_some(value as i64),
            Property::String(ref value) => value.parse().ok(),
            _ => None,
        }
    }

    /// Writes `atom` with its `symbol` from [`Self::element_symbol`]. The
    /// `chirality` is a tag for the order in which its neighbors are written.
    fn write_atom_smiles(
        writer: &mut BufWriter<File>,
        atom: &Atom,
        mut symbol: Cow<'_, str>,
        chirality: &str,
    ) -> FormatResult<()> {
        let mut needs_brackets = false;

        // An integer mass is an isotope, unless it is the atomic weight of the
        // element, which is an integer for some radioactive elements.
        let mass_int = SMIFormat::as_integer(atom.mass)
            .filter(|_| periodic_table::mass(&atom.symbol) != Some(atom.mass));
        if mass_int.is_some() {
            needs_brackets = true;
        }

        // If any of these values are set / not a default value
        needs_brackets |= atom
            .properties
            .get("chirality")
            .and_then(Property::as_str)
            .is_some_and(|value| !value.is_empty());

        let non_negative = |name: &str| {
            let value = atom
                .properties
                .get(name)
                .and_then(SMIFormat::integer_property)?;
            if value < 0 {
                warn!("the '{name}' property must be an integer >= 0: {value}");
                return None;
            }
            Some(value)
        };
        // 0 is the same as no class
        let smi_class = non_negative("smiles_class").filter(|&class| class != 0);
        // With 0 hydrogens the atom still needs brackets, as it would get
        // implicit hydrogens without them.
        let explicit_h = non_negative("hydrogen_count");
        needs_brackets |= smi_class.is_some() || explicit_h.is_some();

        // Charge is similar to mass. It must be an integer, otherwise it is ignored
        let charge_int = SMIFormat::as_integer(atom.charge);
        needs_brackets |= charge_int.is_some();

        // Before the atom is printed, we must know if we are prining a property set.
        if !SMIFormat::is_aliphatic_organic(&symbol) {
            needs_brackets = true;
        }

        let is_aromatic = atom
            .properties
            .get("is_aromatic")
            .and_then(Property::as_bool)
            .unwrap_or_default();
        if is_aromatic {
            // We need to print brackets for aromatic Te, Se, As, and Si
            // Note, we allow aromatic Boron to be bare (no brackets) in following
            // ChemAxon's standard.
            if symbol.len() > 1 {
                needs_brackets = true;
            }
            symbol = Cow::Owned(symbol.to_ascii_lowercase());
        }

        if needs_brackets {
            write!(writer, "[")?;
        }

        // Mass must be first, before the element is printed
        if let Some(mass_int) = mass_int {
            write!(writer, "{mass_int}")?;
        }

        write!(writer, "{symbol}")?;

        write!(writer, "{chirality}")?;

        if let Some(val) = explicit_h {
            match val {
                0 => {}
                1 => write!(writer, "H")?,
                _ => write!(writer, "H{val}")?,
            }
        }

        if let Some(val) = charge_int {
            if val < 0 {
                write!(writer, "-")?;
            } else {
                write!(writer, "+")?;
            }

            // the sign is already there
            if val.unsigned_abs() != 1 {
                write!(writer, "{}", val.unsigned_abs())?;
            }
        }

        // OpenSMILES only allows the class at the end
        if let Some(smi_class) = smi_class {
            write!(writer, ":{smi_class}")?;
        }

        if needs_brackets {
            write!(writer, "]")?;
        }

        Ok(())
    }
}

// TODO: support dative bonds (<- and ->)
// otherwise, we can't parse something like
// N->Co(<-N)(<-N)(<-N)
// CCl.[O-]>C(Cl)Cl>CO.[Cl-]
impl Codec for SMIFormat {
    fn read_next(&mut self, reader: &mut TextFile) -> FormatResult<Frame> {
        let mut frame = Frame::new();
        let mut topology = Topology::default();
        let mut residues = vec![Residue::new("group 1")];

        let mut line = String::new();
        reader.read_line(&mut line)?;
        let mut smiles = line.trim();
        while smiles.is_empty() {
            line.clear();
            reader.read_line(&mut line)?;
            smiles = line.trim();
        }

        let mut parts = smiles.split_whitespace();
        let smiles_part = parts.next().unwrap_or("");
        let name_part = parts.collect::<Vec<_>>().join(" ");

        if !name_part.is_empty() {
            frame.properties.insert("name", name_part);
        }

        let smiles = smiles_part;

        let mut builder = Builder::default();
        let mut trace = Trace::default();
        let parse_error = |e: &dyn std::fmt::Display| {
            FormatError::Message(format!("could not parse the SMILES '{smiles}': {e}"))
        };
        read(smiles, &mut builder, Some(&mut trace)).map_err(|e| parse_error(&e))?;
        let mut parsed_smiles = builder.build().map_err(|e| parse_error(&e))?;

        topology.reserve(parsed_smiles.len());
        for (i, yowl_atom) in parsed_smiles.iter_mut().enumerate() {
            // The first atom of a molecule has no parent. `yowl` stores the
            // configuration of all others as seen from the child, which is the
            // mirror image of the one in the SMILES, so we invert it back. This
            // can't panic, because `build` returns an error for the configurations
            // that can't be inverted.
            let start = trace.atom(i).unwrap().start;
            let has_parent = i > 0 && !smiles[..start].ends_with('.');
            if has_parent {
                yowl_atom.kind.invert_configuration();
            }

            if i > 0 {
                // XXX: `yowl` does not emit information about '.' (that is, splits), we
                // manually parse part of the SMILES to add the residues
                let prev_range_end = trace.atom(i - 1).unwrap().end;
                let curr_range_start = trace.atom(i).unwrap().start;
                if curr_range_start - prev_range_end > 1 {
                    let check_hole = &smiles[prev_range_end + 1..curr_range_start];
                    if check_hole == "." {
                        residues.push(Residue::new("group 1"));
                    }
                }
            }

            let symbol = match yowl_atom.kind {
                AtomKind::Symbol(symbol) | AtomKind::Bracket { symbol, .. } => symbol,
            };
            let (name, is_aromatic) = match symbol {
                Symbol::Star => ("*", false),
                Symbol::Aliphatic(element) => (element.symbol(), false),
                Symbol::Aromatic(element) => (element.symbol(), true),
            };
            let mut new_atom = Atom::new(name);
            if is_aromatic {
                new_atom.properties.insert("is_aromatic", true);
            }

            if let AtomKind::Bracket {
                isotope,
                configuration,
                hcount,
                charge,
                map,
                ..
            } = yowl_atom.kind
            {
                if let Some(isotope) = isotope {
                    new_atom.mass = f64::from(isotope);
                }

                // an atom in brackets has no implicit hydrogens
                let hcount = hcount.map_or(0, |hcount| u8::from(&hcount));
                new_atom
                    .properties
                    .insert("hydrogen_count", i64::from(hcount));

                if let Some(charge) = charge {
                    new_atom.charge = f64::from(i8::from(charge));
                }

                if let Some(map) = map {
                    new_atom.properties.insert("smiles_class", map.to_string());
                }

                if let Some(configuration) = configuration {
                    let chirality = configuration.to_string();
                    let has_hydrogen = SMIFormat::has_hydrogen(&new_atom);
                    // `yowl` gives the neighbors in the order of the SMILES
                    let mut after = yowl_atom.bonds.iter().map(|bond| bond.tid);
                    let before = if has_parent { after.next() } else { None };
                    match SMIFormat::reorder_chirality(&chirality, i, has_hydrogen, before, after) {
                        Some(chirality) => {
                            new_atom.properties.insert("chirality", chirality);
                        }
                        None => warn!(
                            "ignoring the chirality '{chirality}' of atom {i} in '{smiles}', this is not supported for its ring bonds"
                        ),
                    }
                }
            }
            residues
                .last_mut()
                .expect("at least one residue")
                .add_atom(topology.len());
            topology.add_atom(new_atom);

            // For each neighbor index < i, add a bond.
            for j in &yowl_atom.bonds {
                if j.tid < i {
                    // `yowl` gives the bond as seen from this atom, and the
                    // direction of a bond is the one from its first atom
                    topology.add_bond(j.tid, i, j.kind.reverse().into())?;
                }
            }
        }

        for residue in residues {
            topology
                .add_residue(residue)
                .expect("able to add residues to topology");
        }

        frame.resize(topology.len())?;
        frame.set_topology(topology)?;
        Ok(frame)
    }

    fn write_next(&mut self, writer: &mut BufWriter<File>, frame: &Frame) -> FormatResult<()> {
        if frame.is_empty() {
            // Without a SMILES in front of it, the name would be read as one
            writeln!(writer)?;
            return Ok(());
        }

        // before anything is written, as this can fail
        let symbols = frame
            .iter()
            .map(SMIFormat::element_symbol)
            .collect::<FormatResult<Vec<_>>>()?;

        let mut adj_list = vec![Vec::new(); frame.len()];
        for (bond, _) in frame.topology().bonds() {
            adj_list[bond[0]].push(bond[1]);
            adj_list[bond[1]].push(bond[0]);
        }

        let ring_atoms = SMIFormat::find_rings(&adj_list);
        let (children, positions) = SMIFormat::find_children(&adj_list);
        let mut written = vec![false; frame.len()];

        let mut ring_stack: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut ring_count = 0;

        let mut first_atom = true;

        while let Some(start_atom) = written.iter().position(|&b| !b) {
            if !first_atom {
                write!(writer, ".")?;
            }
            // We have found an atom that has not yet been printed! Now we must print it out
            // along with all of its connections (the entire component).

            // The steps left to write, last one first.
            let mut steps = vec![WriteStep::Atom {
                previous: start_atom,
                current: start_atom,
                starts_branch: false,
            }];

            while let Some(step) = steps.pop() {
                let WriteStep::Atom {
                    previous: previous_atom,
                    current: current_atom,
                    starts_branch,
                } = step
                else {
                    write!(writer, ")")?;
                    continue;
                };

                let current_atom_bonds = &adj_list[current_atom];
                written[current_atom] = true;

                if starts_branch {
                    write!(writer, "(")?;
                }

                // Print the bond symbol unless this is the very first atom in this chain
                if current_atom != previous_atom {
                    // the atoms are neighbors, so there is a bond between them
                    let order = frame
                        .topology()
                        .bond_order(previous_atom, current_atom)
                        .unwrap_or_default();
                    let order = directed(order, previous_atom, current_atom);
                    write!(writer, "{}", bond_symbol(order))?;
                }
                let atom = &frame[current_atom];
                let chirality = SMIFormat::written_chirality(
                    atom,
                    current_atom,
                    (current_atom != previous_atom).then_some(previous_atom),
                    current_atom_bonds,
                    &children[current_atom],
                    &positions,
                );
                let symbol = symbols[current_atom].clone();
                SMIFormat::write_atom_smiles(writer, atom, symbol, &chirality)?;

                // We already know all rings in the structure, so the number of potential rings
                // for the current atom can be printed.
                let any_rings = ring_atoms.get(&current_atom);
                if let Some(&count) = any_rings {
                    for _ in 0..count {
                        ring_count += 1;

                        if ring_count >= 10 {
                            write!(writer, "%{ring_count}")?;
                        } else {
                            write!(writer, "{ring_count}")?;
                        }

                        ring_stack.entry(current_atom).or_default().push(ring_count);
                    }
                }

                // Find all ring connections first
                for &neighbor in current_atom_bonds {
                    // avoid 'trivial' rings
                    if neighbor == previous_atom {
                        continue;
                    }

                    // We must have a ring to terminate
                    if written[neighbor]
                        && let Some(rings) = ring_stack.get_mut(&neighbor)
                        && !rings.is_empty()
                    {
                        // Remove the first element
                        let ring_num = rings.remove(0);

                        let order = frame
                            .topology()
                            .bond_order(current_atom, neighbor)
                            .unwrap_or_default();
                        let order = directed(order, current_atom, neighbor);
                        write!(writer, "{}", bond_symbol(order))?;

                        // Print the ring index (with "%" if ≥10)
                        if ring_num >= 10 {
                            write!(writer, "%{ring_num}")?;
                        } else {
                            write!(writer, "{ring_num}")?;
                        }

                        // If that Vec is now empty, drop the key entirely
                        if rings.is_empty() {
                            ring_stack.remove(&neighbor);
                        }
                    }
                }

                // Every continuation but the last one is a branch
                if let Some((&last, branches)) = children[current_atom].split_last() {
                    steps.push(WriteStep::Atom {
                        previous: current_atom,
                        current: last,
                        starts_branch: false,
                    });
                    for &branch in branches.iter().rev() {
                        steps.push(WriteStep::EndBranch);
                        steps.push(WriteStep::Atom {
                            previous: current_atom,
                            current: branch,
                            starts_branch: true,
                        });
                    }
                }
            }
            first_atom = false;
        }

        let name = frame.properties.get("name");
        if let Some(name) = name
            && name.as_str().is_some()
        {
            write!(writer, "\t{}", name.expect_str())?;
        }

        writeln!(writer)?;
        Ok(())
    }

    fn forward(&mut self, reader: &mut TextFile) -> FormatResult<Option<u64>> {
        let pos: u64;

        let mut line = String::new();
        loop {
            match reader.read_line(&mut line)? {
                0 => return Ok(None),             // EOF
                _ if line.trim().is_empty() => {} // skip blank
                _ => {
                    pos = reader.stream_position()?; // position after this line
                    break;
                }
            }
        }

        Ok(Some(pos))
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        atom::Atom,
        bond::BondOrder,
        frame::Frame,
        property::Property,
        trajectory::{TrajectoryReader, TrajectoryWriter},
    };
    use std::{hint::black_box, path::Path};

    #[test]
    fn check_nsteps() {
        let path = Path::new("./src/tests-data/smi/test.smi");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 6);
    }

    #[test]
    fn check_nsteps_with_newlines() {
        let path = Path::new("./src/tests-data/smi/spaces.smi");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 8);
    }

    #[test]
    fn read_next_frame() {
        let path = Path::new("./src/tests-data/smi/test.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        // Check to make sure things aren't exploding
        // reading: C1CC2C1CC2
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 6);
        assert_eq!(frame.topology().bonds().len(), 7);

        // reading: c1ccccc1	Benzene
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 6);
        assert_eq!(frame.topology().bonds().len(), 6);

        // reading: C(Cl)(Cl)(Cl)
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 4);
        let topology = frame.topology();
        let bonds: Vec<_> = topology.bonds().map(|(bond, _)| bond).collect();
        assert_eq!(bonds.len(), 3);
        assert!(bonds[0][0] == 0 && bonds[0][1] == 1);
        assert!(bonds[1][0] == 0 && bonds[1][1] == 2);
        assert!(bonds[2][0] == 0 && bonds[2][1] == 3);
        assert_eq!(frame[0].symbol, "C");
        assert_eq!(frame[1].symbol, "Cl");
        assert_eq!(frame[2].symbol, "Cl");
        assert_eq!(frame[3].symbol, "Cl");
    }

    #[test]
    fn read_specific_step() {
        let path = Path::new("./src/tests-data/smi/test.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read_at(1).unwrap();
        assert_eq!(frame.len(), 6);
        let topology = frame.topology();
        assert_eq!(topology.bonds().len(), 6);

        // TODO: requires correct parsing of dative bonds (<- and ->)
        // let frame = trajectory.read_at(7).unwrap();
        // assert_eq!(frame.len(), 9);
        // let topology = frame.topology();
        // assert_eq!(topology.bonds().len(), 6);

        let frame = trajectory.read_at(5).unwrap();
        assert_eq!(frame.len(), 6);
    }

    #[test]
    fn read_specific_step_with_whitespace() {
        let path = Path::new("./src/tests-data/smi/spaces.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read_at(1).unwrap();
        assert_eq!(frame.len(), 6);
        let topology = frame.topology();
        assert_eq!(topology.bonds().len(), 6);

        // TODO: requires correct parsing of dative bonds (<- and ->)
        // let frame = trajectory.read_at(7).unwrap();
        // assert_eq!(frame.len(), 9);
        // let topology = frame.topology();
        // assert_eq!(topology.bonds().len(), 6);

        let frame = trajectory.read_at(5).unwrap();
        assert_eq!(frame.len(), 6);
        let topology = frame.topology();
        assert_eq!(topology.bonds().len(), 6);

        // Check that calling trajectory.read() repeatedly is the same as frame.read_at()
        let path = Path::new("./src/tests-data/smi/spaces.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        trajectory.read().unwrap().unwrap();
        trajectory.read().unwrap().unwrap();
        trajectory.read().unwrap().unwrap();
        trajectory.read().unwrap().unwrap();
        trajectory.read().unwrap().unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.len(), 6);
        let topology = frame.topology();
        assert_eq!(topology.bonds().len(), 6);
    }

    // we've removed the following test case as `yowl` does not support single-quotation
    // marks in the SMILES string
    // ['Db']['Sg']['Bh']['Hs']['Mt']['Ds']['Rg']['Cn']['Nh']['Fl']['Mc']['Lv']['Ts']['Og']
    #[test]
    fn read_entire_file() {
        let path = Path::new("./src/tests-data/smi/rdkit_problems.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 66);

        let mut frame = Frame::new();
        while let Some(next_frame) = trajectory.read().unwrap() {
            frame = next_frame;
        }
        assert_eq!(frame.len(), 14);
        assert_eq!(frame[0].symbol, "Db");
        assert_eq!(frame[13].symbol, "Og");
    }

    #[test]
    fn check_parsing_results() {
        let path = Path::new("./src/tests-data/smi/details.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 5);
        assert_eq!(frame[0].charge, 0.0);
        assert_eq!(frame[0].symbol, "O");
        assert_eq!(frame[4].charge, -1.0);
        assert_eq!(frame[4].symbol, "O");
    }

    #[test]
    fn ugly_smiles_strings() {
        let path = Path::new("./src/tests-data/smi/ugly.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 3);

        // C1(CC1CC1CC1)
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 7);
        let bonds: Vec<_> = frame.topology().bonds().map(|(bond, _)| bond).collect();
        assert_eq!(bonds.len(), 8);
        assert!((bonds[0][0] == 0 && bonds[0][1] == 1));
        assert!((bonds[1][0] == 0 && bonds[1][1] == 2));
        assert!((bonds[2][0] == 1 && bonds[2][1] == 2));
        assert!((bonds[3][0] == 2 && bonds[3][1] == 3));
        assert!((bonds[4][0] == 3 && bonds[4][1] == 4));
        assert!((bonds[5][0] == 4 && bonds[5][1] == 5));
        assert!((bonds[6][0] == 4 && bonds[6][1] == 6));
        assert!((bonds[7][0] == 5 && bonds[7][1] == 6));

        // C1.C1CC1CC1
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 6);
        let bonds: Vec<_> = frame.topology().bonds().map(|(bond, _)| bond).collect();
        assert_eq!(bonds.len(), 6);
        assert!((bonds[0][0] == 0 && bonds[0][1] == 1));
        assert!((bonds[1][0] == 1 && bonds[1][1] == 2));
        assert!((bonds[2][0] == 2 && bonds[2][1] == 3));
        assert!((bonds[3][0] == 3 && bonds[3][1] == 4));
        assert!((bonds[4][0] == 3 && bonds[4][1] == 5));
        assert!((bonds[5][0] == 4 && bonds[5][1] == 5));
        let topology = frame.topology();
        assert_eq!(topology.residues().len(), 2);
        assert!(topology.are_linked(0, 1));

        // C1CC11CC1
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 5);
        let bonds: Vec<_> = frame.topology().bonds().map(|(bond, _)| bond).collect();
        assert_eq!(bonds.len(), 6);

        assert!((bonds[0][0] == 0 && bonds[0][1] == 1));
        assert!((bonds[1][0] == 0 && bonds[1][1] == 2));
        assert!((bonds[2][0] == 1 && bonds[2][1] == 2));
        assert!((bonds[3][0] == 2 && bonds[3][1] == 3));
        assert!((bonds[4][0] == 2 && bonds[4][1] == 4));
        assert!((bonds[5][0] == 3 && bonds[5][1] == 4));
    }

    #[test]
    fn rdkit_problems() {
        let path = Path::new("./src/tests-data/smi/rdkit_problems.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 66);

        // C1CC2C1CC2
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 6);
        let bonds: Vec<_> = frame.topology().bonds().map(|(bond, _)| bond).collect();
        assert_eq!(bonds.len(), 7);
        assert!((bonds[0][0] == 0 && bonds[0][1] == 1));
        assert!((bonds[1][0] == 0 && bonds[1][1] == 3));
        assert!((bonds[2][0] == 1 && bonds[2][1] == 2));
        assert!((bonds[3][0] == 2 && bonds[3][1] == 3));
        assert!((bonds[4][0] == 2 && bonds[4][1] == 5));
        assert!((bonds[5][0] == 3 && bonds[5][1] == 4));
        assert!((bonds[6][0] == 4 && bonds[6][1] == 5));

        // [CH2+]C[CH+2]
        let frame = trajectory.read_at(6).unwrap();
        assert_eq!(
            *frame[0].properties.get("hydrogen_count").unwrap(),
            Property::Integer(2)
        );
        assert_eq!(frame[0].charge, 1.0);
        assert_eq!(
            *frame[2].properties.get("hydrogen_count").unwrap(),
            Property::Integer(1)
        );
        assert_eq!(frame[2].charge, 2.0);

        // C1CC=1
        let frame = trajectory.read_at(8).unwrap();
        let bond_orders: Vec<_> = frame.topology().bonds().map(|(_, order)| order).collect();
        assert_eq!(bond_orders[0], BondOrder::Single);
        assert_eq!(bond_orders[1], BondOrder::Double);

        // C=1CC1
        let frame = trajectory.read_at(9).unwrap();
        let bond_orders: Vec<_> = frame.topology().bonds().map(|(_, order)| order).collect();
        assert_eq!(bond_orders[0], BondOrder::Single);
        assert_eq!(bond_orders[1], BondOrder::Double);
    }

    #[test]
    fn chirality() {
        let path = Path::new("./src/tests-data/smi/chiral.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            *frame[1].properties.get("chirality").unwrap(),
            Property::String("@TB1".to_string())
        );
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            *frame[1].properties.get("chirality").unwrap(),
            Property::String("@TB15".to_string())
        );
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            *frame[1].properties.get("chirality").unwrap(),
            Property::String("@@".to_string())
        );
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            *frame[1].properties.get("chirality").unwrap(),
            Property::String("@OH15".to_string())
        );
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            *frame[1].properties.get("chirality").unwrap(),
            Property::String("@@".to_string())
        );
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(
            *frame[1].properties.get("chirality").unwrap(),
            Property::String("@".to_string())
        );
    }

    #[test]
    fn other_tests() {
        let path = Path::new("./src/tests-data/smi/test.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        trajectory.read().unwrap().unwrap();
        let mut frame = trajectory.read().unwrap().unwrap();

        assert_eq!(
            *frame[0].properties.get("is_aromatic").unwrap(),
            Property::Bool(true)
        );
        assert_eq!(
            *frame.properties.get("name").unwrap(),
            Property::String("Benzene".to_string())
        );

        while let Some(next_frame) = trajectory.read().unwrap() {
            frame = next_frame;
        }

        black_box(frame);
    }

    #[test]
    fn issue_303() {
        let path = Path::new("./src/tests-data/smi/issue_303.smi");
        let mut trajectory = TrajectoryReader::open(path).unwrap();

        // In issue 303 (from the original c++ chemfiles lib), this failed due to the "%11" marker
        trajectory.read().unwrap().unwrap();

        // No explicit hydrogens, so the size should be 26 atoms
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 26);

        // Converting the original SDF file using MarvinSketch preverses the explicit hydrogens
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 30);

        // For the next test, too many bonds were parsed
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.topology().bonds().len(), 34);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.topology().bonds().len(), 182);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.topology().bonds().len(), 171);
    }

    #[test]
    fn malformed_smiles() {
        for (file, message) in [
            ("bad_element", "'CCW': Unexpected character: 2"),
            ("bad_paren", "'C(H)N(C': Unexpected character: 2"),
            (
                "bad_percentage_sign",
                "'c%05cccc%5': Unexpected end of input",
            ),
            ("bad_ring", "'C(H)N(C)C4C': Unexpected character: 2"),
            ("bad_symbol", "'CCC`CC^': Unexpected character: 3"),
            (
                "misplaced_property",
                "'CC@(F)(Cl)(Br)': Unexpected character: 2",
            ),
        ] {
            let path = format!("./src/tests-data/smi/{file}.smi");
            let mut trajectory = TrajectoryReader::open(path).unwrap();
            let error = trajectory.read().unwrap_err().to_string();
            assert!(error.contains(message), "{file}: {error}");
        }
    }

    /// Reads the first frame of a file with only this SMILES.
    fn read_smiles(smiles: &str) -> crate::Result<Frame> {
        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        std::fs::write(file.path(), smiles).unwrap();
        TrajectoryReader::open(file.path()).unwrap().read_at(0)
    }

    #[test]
    fn malformed_or_unsupported_chirality() {
        for (smiles, message) in [
            ("C[C@T](F)Cl", "Unexpected character: 5"),
            ("C[C@A", "Unexpected end of input"),
            ("C[C@O1]", "Unexpected character: 5"),
            ("C[C@Sé]", "Unexpected character: 5"),
            ("C[Co@SP1H](F)Cl", "configuration of atom 1"),
            ("C[Co@OH12H2](F)Cl", "configuration of atom 1"),
            ("C[C@THH](F)Cl", "configuration of atom 1"),
        ] {
            let error = read_smiles(smiles).unwrap_err().to_string();
            assert!(error.contains(message), "{smiles}: {error}");
        }
    }

    #[test]
    fn chirality_follows_the_order_of_the_atoms() {
        for (smiles, atom, chirality) in [
            ("C[C@H](F)Cl", 1, "@"),
            ("C[C@@H](F)Cl", 1, "@@"),
            ("C[C@TH1H](F)Cl", 1, "@"),
            ("C[Co@SP1](F)Cl", 1, "@SP1"),
            ("C[Co@SP1H0](F)Cl", 1, "@SP1"),
            // atoms without a parent
            ("[C@H](F)(Cl)Br", 0, "@"),
            ("[C@@H](F)(Cl)Br", 0, "@@"),
            ("[Co@SP1H](F)(Cl)Br", 0, "@SP1"),
            ("CC.[C@H](F)(Cl)Br", 2, "@"),
            ("C(.[C@H](F)(Cl)Br)C", 1, "@"),
            // the neighbors in the order of their indexes, which for a ring
            // is not always the one in the SMILES
            ("C1.[C@H]1(F)Cl", 1, "@@"),
            ("O[C@H]1CCCCN1", 1, "@@"),
            ("O[C@]1(F)CCCCN1", 1, "@"),
        ] {
            let frame = read_smiles(smiles).unwrap();
            assert_eq!(
                frame[atom].properties.get("chirality"),
                Some(&Property::String(chirality.to_string())),
                "{smiles}"
            );
        }
    }

    #[test]
    fn invalid_bonds() {
        for smiles in ["C1CC", "C11", "C=1CC#1", r"C/C(\F)=C/C"] {
            let error = read_smiles(smiles).unwrap_err().to_string();
            assert!(error.contains(smiles), "{smiles}: {error}");
        }
    }

    #[test]
    fn reading_ends_after_a_malformed_smiles() {
        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        std::fs::write(file.path(), "C(((\nCC\n").unwrap();
        let trajectory = TrajectoryReader::open(file.path()).unwrap();
        let sizes: Vec<_> = trajectory.map(|f| f.ok().map(|f| f.len())).collect();
        assert_eq!(sizes, [None, Some(2)]);
    }

    #[test]
    fn write_properties_of_another_kind() {
        let mut atom = Atom::new("C");
        atom.properties.insert("chirality", 1.5);
        atom.properties.insert("is_aromatic", "yes");
        let mut frame = Frame::new();
        frame.add_atom(atom, [0.0; 3]);

        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();
        assert_eq!(std::fs::read_to_string(file.path()).unwrap(), "C\n");
    }

    #[test]
    fn write_smi_file() {
        const EXPECTED_CONTENT: &str = r"C(C)(C)(C)C
C
C~N
C~N(P)=O
C~N(P(#F)$B)=O
C1~N(P(#F:1)$B)=O
C12~N(P(#F:1)$B\2)=O	test
C12(~N(P(#F:1)$B\2)=O)~I	test
C12(~N(P(#F:1)$B\2)(=O)~S)~I	test
[WH5+3].[35Cl-][c@H:1][te@SP3]\[C@@]
O.O.O
";
        let named_tmpfile = tempfile::Builder::new()
            .prefix("test-smi")
            .suffix(".smi")
            .tempfile()
            .unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        let mut frame = Frame::new();
        for _ in 0..5 {
            frame.add_atom(Atom::new("C"), [0.0, 0.0, 0.0]);
        }

        frame.add_bond(0, 1, BondOrder::Single).unwrap();
        frame.add_bond(0, 2, BondOrder::Single).unwrap();
        frame.add_bond(0, 3, BondOrder::Single).unwrap();
        frame.add_bond(0, 4, BondOrder::Single).unwrap();

        trajectory.write(&frame).unwrap();

        let mut frame = Frame::new();
        frame.add_atom(Atom::new("C"), [0.0, 0.0, 0.0]);
        trajectory.write(&frame).unwrap();

        frame.add_atom(Atom::new("N"), [0.0, 0.0, 0.0]);
        frame.add_bond(0, 1, BondOrder::Unknown).unwrap();
        trajectory.write(&frame).unwrap();

        frame.add_atom(Atom::new("P"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("O"), [0.0, 0.0, 0.0]);
        frame.add_bond(1, 2, BondOrder::Single).unwrap();
        frame.add_bond(1, 3, BondOrder::Double).unwrap();
        trajectory.write(&frame).unwrap();

        frame.add_atom(Atom::new("F"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("B"), [0.0, 0.0, 0.0]);
        frame.add_bond(2, 4, BondOrder::Triple).unwrap();
        frame.add_bond(2, 5, BondOrder::Quadruple).unwrap();
        trajectory.write(&frame).unwrap();

        frame.add_bond(0, 4, BondOrder::Aromatic).unwrap();
        trajectory.write(&frame).unwrap();

        frame.add_bond(0, 5, BondOrder::Up).unwrap();
        frame.properties.insert("name", "test");
        trajectory.write(&frame).unwrap();

        frame.add_atom(Atom::new("I"), [0.0, 0.0, 0.0]);
        frame.add_bond(0, 6, BondOrder::Unknown).unwrap();
        trajectory.write(&frame).unwrap();

        frame.add_atom(Atom::new("S"), [0.0, 0.0, 0.0]);
        frame.add_bond(1, 7, BondOrder::Unknown).unwrap();
        trajectory.write(&frame).unwrap();

        // Reinitialize
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("W"), [0.0, 0.0, 0.0]);
        frame[0].charge = 3.0;
        frame[0].properties.insert("hydrogen_count", 5.0);
        frame[0].properties.insert("chirality", "CCW TX99");

        frame.add_atom(Atom::new("Cl"), [0.0, 0.0, 0.0]);
        frame[1].charge = -1.0;
        frame[1].mass = 35.0;
        frame[1].properties.insert("hydrogen_count", -1.0); // warning
        frame[1].properties.insert("smiles_class", "35-chloride"); // warning
        frame[1].properties.insert("chirality", "CXX"); // warning

        frame.add_atom(Atom::new("C"), [0.0, 0.0, 0.0]);
        frame[2].properties.insert("is_aromatic", true);
        frame[2].properties.insert("smiles_class", 1);
        frame[2].properties.insert("hydrogen_count", 1);
        frame[2].properties.insert("chirality", "CCW");

        frame.add_atom(Atom::new("Te"), [0.0, 0.0, 0.0]);
        frame[3].properties.insert("is_aromatic", true);
        frame[3].properties.insert("chirality", "CCW SP3");

        frame.add_atom(Atom::new("C"), [0.0, 0.0, 0.0]);
        frame[4].properties.insert("chirality", "CW");

        frame.add_bond(1, 2, BondOrder::Single).unwrap(); // in chemfiles, this was DATIVE_R
        frame.add_bond(2, 3, BondOrder::Single).unwrap(); // in chemfiles, this was DATIVE_L
        frame.add_bond(3, 4, BondOrder::Down).unwrap();

        trajectory.write(&frame).unwrap();

        // Reinitialize and test for discrete molecules
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("O"), [0.0, 0.0, 0.0]);
        frame.add_atom(Atom::new("O"), [0.0, 0.0, 0.0]);
        trajectory.write(&frame).unwrap();

        trajectory.finish().unwrap();

        let contents = std::fs::read_to_string(named_tmpfile.path()).unwrap();
        assert_eq!(EXPECTED_CONTENT, contents);
    }

    #[test]
    fn directional_bonds() {
        // with the bond of a ring closure, and one written at its opening
        const SMILES: &str = "\
F/C=C/F
F/C=C\\F
C/C=C1\\CCN\\1
C/C=C/1\\CCN1
C/C(/C=C2\\Sc1ccc(cc1N\\2C))=C5\\SC4=NccN4C\\5=O
";
        let input = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        std::fs::write(input.path(), SMILES).unwrap();
        let mut reader = TrajectoryReader::open(input.path()).unwrap();

        // the direction is the one from the atom with the lower index
        let frame = reader.read_at(1).unwrap();
        assert_eq!(frame.topology().bond_order(0, 1), Some(BondOrder::Up));
        assert_eq!(frame.topology().bond_order(2, 3), Some(BondOrder::Down));
        let frame = reader.read_at(2).unwrap();
        assert_eq!(frame.topology().bond_order(2, 5), Some(BondOrder::Up));
        assert!(
            reader
                .read_at(3)
                .unwrap()
                .topology()
                .bonds()
                .eq(frame.topology().bonds())
        );

        let output = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(output.path()).unwrap();
        reader.rewind();
        let frames: Vec<Frame> = reader.map(Result::unwrap).collect();
        assert_eq!(frames.len(), 5);
        for frame in &frames {
            writer.write(frame).unwrap();
        }
        writer.finish().unwrap();

        let reread = TrajectoryReader::open(output.path()).unwrap();
        for (frame, reread) in frames.iter().zip(reread) {
            assert!(
                reread
                    .unwrap()
                    .topology()
                    .bonds()
                    .eq(frame.topology().bonds())
            );
        }
    }

    #[test]
    fn write_hydrogen_in_brackets() {
        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(file.path()).unwrap();
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        frame.add_atom(Atom::new("H"), [0.0; 3]);
        frame.add_bond(0, 1, BondOrder::Single).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();

        assert_eq!(std::fs::read_to_string(file.path()).unwrap(), "[H][H]\n");
        let frame = TrajectoryReader::open(file.path())
            .unwrap()
            .read_at(0)
            .unwrap();
        assert_eq!(frame.len(), 2);
    }

    #[test]
    fn write_charges() {
        const SMILES: &str = "[O-2].[O-].[Na+].[Fe+3]\n";
        let input = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        std::fs::write(input.path(), SMILES).unwrap();
        let frame = TrajectoryReader::open(input.path())
            .unwrap()
            .read_at(0)
            .unwrap();

        let output = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(output.path()).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();
        assert_eq!(std::fs::read_to_string(output.path()).unwrap(), SMILES);
    }

    #[test]
    fn write_isotopes() {
        // the atomic weight of polonium is 209, which is not an isotope
        const SMILES: &str = "[13C].[Po].[210Po]\n";
        let input = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        std::fs::write(input.path(), SMILES).unwrap();
        let frame = TrajectoryReader::open(input.path())
            .unwrap()
            .read_at(0)
            .unwrap();
        let masses: Vec<_> = frame.iter().map(|atom| atom.mass).collect();
        assert_eq!(masses, [13.0, 209.0, 210.0]);

        let output = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(output.path()).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();
        assert_eq!(std::fs::read_to_string(output.path()).unwrap(), SMILES);
    }

    #[test]
    fn write_frame_without_atoms() {
        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(file.path()).unwrap();

        let mut frame = Frame::new();
        frame.properties.insert("name", "empty");
        trajectory.write(&frame).unwrap();
        frame.add_atom(Atom::new("C"), [0.0; 3]);
        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        // the name of the first frame is not there to be read as a SMILES
        let contents = std::fs::read_to_string(file.path()).unwrap();
        assert_eq!(contents, "\nC\tempty\n");
        let mut trajectory = TrajectoryReader::open(file.path()).unwrap();
        assert_eq!(trajectory.len(), 1);
        assert_eq!(trajectory.read_at(0).unwrap().len(), 1);
    }

    #[test]
    fn write_branches_on_ring_atoms() {
        // a substituent of a ring atom must not end up on another substituent
        const SMILES: &str = "\
C1(CCCC1)(O)CC
C1(C(C1)C)(C)C
C12(CC1C2)(C)CC
C1(CC(C1)(F)Cl)(O)CC(N)C.C(F)(Cl)Br
";
        let input = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        std::fs::write(input.path(), SMILES).unwrap();

        let output = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(output.path()).unwrap();
        for frame in TrajectoryReader::open(input.path()).unwrap() {
            writer.write(&frame.unwrap()).unwrap();
        }
        writer.finish().unwrap();

        assert_eq!(std::fs::read_to_string(output.path()).unwrap(), SMILES);
    }

    #[test]
    fn write_class_after_the_other_parts_of_an_atom() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("N"), [0.0; 3]);
        frame[0].mass = 15.0;
        frame[0].charge = 1.0;
        frame[0].properties.insert("hydrogen_count", 4);
        frame[0].properties.insert("smiles_class", 2);

        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(file.path()).unwrap();
        writer.write(&frame).unwrap();
        writer.finish().unwrap();
        assert_eq!(
            std::fs::read_to_string(file.path()).unwrap(),
            "[15NH4+:2]\n"
        );

        let read = TrajectoryReader::open(file.path())
            .unwrap()
            .read()
            .unwrap()
            .unwrap();
        assert_eq!(read[0].charge, 1.0);
        assert_eq!(read[0].properties["smiles_class"].expect_str(), "2");
    }

    /// Reads `smiles`, and returns what the writer makes of it.
    fn rewrite(smiles: &str) -> String {
        let mut frame = read_smiles(smiles).unwrap();
        write_smiles(&mut frame).unwrap()
    }

    fn write_smiles(frame: &mut Frame) -> crate::Result<String> {
        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(file.path()).unwrap();
        writer.write(frame)?;
        writer.finish()?;
        let contents = std::fs::read_to_string(file.path()).unwrap();
        Ok(contents.trim_end().to_string())
    }

    #[test]
    fn write_the_class_of_a_file() {
        for smiles in ["[CH4:1]", "C[NH3+:2]", "[13CH3:12]O"] {
            assert_eq!(rewrite(smiles), smiles);
        }
    }

    #[test]
    fn write_chirality_and_class() {
        for smiles in [
            "C[C@H](F)Cl",
            "C[C@@H:7]([NH3+:2])Cl",
            "[C@H](F)(Cl)Br",
            "C[S@](=O)CC",
            "[S@](C)(=O)CC",
            "O[C@H]1CCCC[C@@H]1N",
            "S[As@TB15](F)(Cl)(Br)N",
        ] {
            assert_eq!(rewrite(smiles), smiles);
        }

        // these are written with the neighbors of an atom in another order,
        // checked with RDKit to be the same molecule
        for (smiles, expected) in [
            ("C1.[C@H]1(F)Cl", "C[C@@H](F)Cl"),
            (
                "F[C@]12C[C@H]([C@](CC2)(C)O)CC1",
                "F[C@@]12C[C@H]([C@](CC1)(C)O)CC2",
            ),
        ] {
            assert_eq!(rewrite(smiles), expected);
        }

        // only `@` and `@@` can be changed to another order
        assert_eq!(rewrite("C1.[Pt@SP1]1(F)(Cl)Br"), "C[Pt@SP1](F)(Cl)Br");
        assert_eq!(rewrite("[Pt@SP1]1(F)(Cl)OC1"), "[Pt]1(F)(Cl)OC1");
    }

    #[test]
    fn chirality_of_chemfiles() {
        for (chirality, expected) in [
            ("CCW", "C[C@](F)(Cl)Br"),
            ("CW", "C[C@@](F)(Cl)Br"),
            ("CCW SP2", "C[C@SP2](F)(Cl)Br"),
            ("CCW OH12", "C[C@OH12](F)(Cl)Br"),
            ("CCW OH123", "C[C](F)(Cl)Br"),
            ("CCW \u{e9}1", "C[C](F)(Cl)Br"),
            ("@\u{e9}", "C[C](F)(Cl)Br"),
        ] {
            let mut frame = read_smiles("C[C](F)(Cl)Br").unwrap();
            frame[1].properties.insert("chirality", chirality);
            assert_eq!(write_smiles(&mut frame).unwrap(), expected, "{chirality}");
        }
    }

    #[test]
    fn write_only_symbols_of_elements() {
        for (symbol, expected) in [
            ("C", "C"),
            ("FE", "[Fe]"),
            ("zn", "[Zn]"),
            ("CL", "Cl"),
            ("*", "[*]"),
        ] {
            let mut frame = Frame::new();
            frame.add_atom(Atom::new(symbol), [0.0; 3]);
            assert_eq!(write_smiles(&mut frame).unwrap(), expected);
            assert_eq!(rewrite(expected), expected);
        }

        let file = tempfile::Builder::new().suffix(".smi").tempfile().unwrap();
        let mut writer = TrajectoryWriter::create(file.path()).unwrap();
        for symbol in ["", "X", "D", "HOP32", "C1", "C]", "C\n"] {
            let mut frame = Frame::new();
            frame.add_atom(Atom::new("C"), [0.0; 3]);
            frame.add_atom(Atom::new(symbol), [0.0; 3]);
            let error = writer.write(&frame).unwrap_err();
            assert!(
                error.message().contains("is not the symbol of an element"),
                "{symbol:?}: {error}"
            );
        }

        // nothing of the rejected frames is in the file
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O"), [0.0; 3]);
        writer.write(&frame).unwrap();
        writer.finish().unwrap();
        assert_eq!(std::fs::read_to_string(file.path()).unwrap(), "O\n");
    }

    #[test]
    fn brackets_without_hydrogens() {
        for (smiles, expected) in [
            // without the brackets, these would get implicit hydrogens:
            // methane, propane and hydrogen peroxide
            ("[C]", "[C]"),
            ("[CH0]", "[C]"),
            ("C[C]C", "C[C]C"),
            ("[O][O]", "[O][O]"),
            // the nitrogen of pyridine has no hydrogen, with or without them
            ("c1cc[n]cc1", "c1cc[n]cc1"),
            // the charge already needs brackets
            ("[Na+].[Cl-]", "[Na+].[Cl-]"),
            // no brackets are added
            ("CC", "CC"),
        ] {
            assert_eq!(rewrite(smiles), expected);
        }

        let frame = read_smiles("[C]C").unwrap();
        assert_eq!(frame[0].properties["hydrogen_count"].expect_integer(), 0);
        assert_eq!(frame[1].properties.get("hydrogen_count"), None);
    }
}
