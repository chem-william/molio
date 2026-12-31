// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use super::pdb_connectivity::{self, find};
use crate::atom::Atom;
use crate::bond::BondOrder;
use crate::error::{FormatError, FormatResult};
use crate::format::{Codec, TextFile};
use crate::frame::Frame;
use crate::property::Property;
use crate::residue::{FullResidueId, Residue};
use crate::unit_cell::UnitCell;
use log::warn;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufWriter, Seek, SeekFrom, Write};

/// Maximum value for a width 4 number
const MAX_HYBRID36_W4_NUMBER: i64 = 2_436_111;

/// Maximum value for a width 5 number
const MAX_HYBRID36_W5_NUMBER: i64 = 87_440_031;

#[derive(Debug, PartialEq, Eq)]
// the variants are spelled like the record names in the files
#[allow(clippy::upper_case_acronyms)]
pub enum Record {
    // Records containing summary data
    HEADER,
    TITLE,
    // Records containing useful data
    CRYST1,
    ATOM,
    HETATM,
    CONECT,
    // Beginning of model
    MODEL,
    // End of model
    ENDMDL,
    // End of chain. May increase atom count
    TER,
    // End of file
    END,
    // Secondary structure
    HELIX,
    SHEET,
    TURN,
    // Ignored records
    IGNORED_,
    // Unknown record type
    UNKNOWN_,
}

/// Returns the description of the helix type `n`, counting from 0.
///
/// See <http://www.wwpdb.org/documentation/file-format-content/format23/sect5.html>
/// for definitions of helix types
fn helix_type_name(n: usize) -> Option<&'static str> {
    match n {
        0 => Some("right-handed alpha helix"),
        1 => Some("right-handed omega helix"),
        2 => Some("right-handed pi helix"),
        3 => Some("right-handed gamma helix"),
        4 => Some("right-handed 3-10 helix"),
        5 => Some("left-handed alpha helix"),
        6 => Some("left-handed omega helix"),
        7 => Some("left-handed gamma helix"),
        8 => Some("two 7 ribbon helix"),
        9 => Some("polyproline"),
        _ => None,
    }
}

#[must_use]
pub fn get_record(line: &[u8]) -> Record {
    let rec = if line.len() >= 6 { &line[..6] } else { line };

    match rec {
        b"ENDMDL" => Record::ENDMDL,
        _ if rec.starts_with(b"END") => Record::END,
        b"CRYST1" => Record::CRYST1,
        b"ATOM  " => Record::ATOM,
        b"HETATM" => Record::HETATM,
        b"CONECT" => Record::CONECT,
        _ if rec.starts_with(b"MODEL") => Record::MODEL,
        _ if rec.starts_with(b"TER") => Record::TER,
        b"HELIX " => Record::HELIX,
        b"SHEET " => Record::SHEET,
        b"TURN  " => Record::TURN,
        b"HEADER" => Record::HEADER,
        b"TITLE " => Record::TITLE,
        b"REMARK" | b"MASTER" | b"AUTHOR" | b"CAVEAT" | b"COMPND" | b"EXPDTA" | b"KEYWDS"
        | b"OBSLTE" | b"SOURCE" | b"SPLIT " | b"SPRSDE" | b"JRNL  " | b"SEQRES" | b"HET   "
        | b"REVDAT" | b"SCALE1" | b"SCALE2" | b"SCALE3" | b"ORIGX1" | b"ORIGX2" | b"ORIGX3"
        | b"ANISOU" | b"SITE  " | b"FORMUL" | b"DBREF " | b"HETNAM" | b"HETSYN" | b"SSBOND"
        | b"LINK  " | b"SEQADV" | b"MODRES" | b"CISPEP" => Record::IGNORED_,
        _ if line.trim_ascii().is_empty() => Record::IGNORED_,
        _ => Record::UNKNOWN_,
    }
}

const DIGITS_UPPER: &[u8] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
const DIGITS_LOWER: &[u8] = b"0123456789abcdefghijklmnopqrstuvwxyz";

/// Convert a byte slice to a str, for the values that are stored in a frame.
fn as_str(b: &[u8]) -> FormatResult<&str> {
    std::str::from_utf8(b)
        .map_err(|e| FormatError::Message(format!("'{}' is not valid UTF-8: {e}", lossy(b))))
}

/// Convert a byte slice to text for a message, even if it is not valid UTF-8.
fn lossy(b: &[u8]) -> Cow<'_, str> {
    String::from_utf8_lossy(b.trim_ascii_end())
}

/// Parse a floating point value, ignoring the spaces around it.
fn parse_double(b: &[u8]) -> FormatResult<f64> {
    let text = as_str(b.trim_ascii())?;
    text.parse()
        .map_err(|e| FormatError::Message(format!("expected a number, got '{text}': {e}")))
}

fn decode_pure(s: &[u8]) -> i64 {
    let mut result: i64 = 0;
    let base = 36; // Supports 0-9, A-Z, a-z, but lowercase maps like uppercase

    for &c in s {
        result *= base;
        result += i64::from(byte_to_value(c));
    }

    result
}

fn encode_pure(digits: &[u8], value: i64) -> String {
    if value == 0 {
        return (digits[1] as char).to_string();
    }

    let n = i64::try_from(digits.len()).unwrap();
    let mut result = String::new();
    let mut val = value;

    while val != 0 {
        let rest = val / n;
        let rem = usize::try_from(val - rest * n).unwrap();
        let ch = digits[rem] as char;
        result.push(ch);
        val = rest;
    }

    result.chars().rev().collect()
}

fn byte_to_value(c: u8) -> i32 {
    match c {
        b'0'..=b'9' => i32::from(c - b'0'),
        b'A'..=b'Z' => i32::from(c - b'A') + 10,
        b'a'..=b'z' => i32::from(c - b'a') + 10,
        _ => panic!("Invalid character: {}", c as char),
    }
}

fn pow_int(base: usize, power: usize) -> i64 {
    (base.pow(power as u32)) as i64
}

pub(crate) fn decode_hybrid36(width: usize, line: &[u8]) -> FormatResult<i64> {
    if line.len() > width {
        return Err(FormatError::Message(format!(
            "length of '{}' is greater than the width '{width}'. this is a bug",
            lossy(line)
        )));
    }
    let trimmed_line = line.trim_ascii();

    if trimmed_line.is_empty() {
        return Ok(0);
    }

    let f = trimmed_line[0];
    if f == b' ' {
        // Space-prefixed numbers are not encoded => return 0
        return Ok(0);
    } else if f == b'-' || f.is_ascii_digit() {
        // Try to parse as a number
        return as_str(trimmed_line)?.parse().map_err(|_e| {
            FormatError::Message(format!("expected negative number. got '{}'", f as char))
        });
    }

    if DIGITS_UPPER.contains(&f) {
        let is_valid = trimmed_line
            .iter()
            .all(|c| c.is_ascii_digit() || c.is_ascii_uppercase());

        if !is_valid {
            return Err(FormatError::Message(format!(
                "the value '{}' is not a valid hybrid 36 number",
                lossy(trimmed_line)
            )));
        }

        return Ok(decode_pure(trimmed_line) - 10 * pow_int(36, width - 1) + pow_int(10, width));
    }

    if DIGITS_LOWER.contains(&f) {
        let is_valid = trimmed_line
            .iter()
            .all(|c| c.is_ascii_digit() || c.is_ascii_lowercase());

        if !is_valid {
            return Err(FormatError::Message(format!(
                "the value '{}' is not a valid hybrid 36 number",
                lossy(trimmed_line)
            )));
        }

        return Ok(decode_pure(trimmed_line) + 16 * pow_int(36, width - 1) + pow_int(10, width));
    }

    Err(FormatError::Message(format!(
        "the value '{}' is not a valid hybrid 36 number",
        lossy(line)
    )))
}

pub(crate) fn encode_hybrid36(width: usize, value: i64) -> String {
    // the number is too negative to be encoded
    if value < (1 - pow_int(10, width - 1)) {
        return "*".repeat(width);
    }

    // no need to encode
    if value < pow_int(10, width) {
        return value.to_string();
    }

    // use upper case set
    let mut val = value;
    val -= pow_int(10, width);
    if val < 26 * pow_int(36, width - 1) {
        val += 10 * pow_int(36, width - 1);
        return encode_pure(DIGITS_UPPER, val);
    }

    // use lower case set
    val -= 26 * pow_int(36, width - 1);
    if val < 26 * pow_int(36, width - 1) {
        val += 10 * pow_int(36, width - 1);
        return encode_pure(DIGITS_LOWER, val);
    }

    // too large to be encoded
    "*".repeat(width)
}

/// The final residue of a secondary structure, and its written description
type SecondaryStructure = (FullResidueId, &'static str);

#[derive(Default)]
pub struct PDBFormat {
    /// Residue information in the current step
    pub residues: Vec<(FullResidueId, Residue)>,

    /// List of all atom offsets. This maybe pushed in `parse_atom` or if a TER
    /// record is found. It is reset every time a frame is read.
    pub atom_offsets: Vec<usize>,

    /// This will be None when no secondary structure information should be
    /// read. Else it is set to the final residue of a secondary structure and
    /// the text description which should be set.
    pub current_secinfo: Option<SecondaryStructure>,

    /// Secondary structure information of the whole file, collected when it is
    /// opened. A record also counts for the frames after it, so the frame with
    /// the record might not be read. Keys are the starting residue of the
    /// secondary structure, and values are the records for it by their
    /// position in the file.
    pub secinfo: BTreeMap<FullResidueId, BTreeMap<u64, SecondaryStructure>>,

    /// Number of models read/written to the file
    models: usize,
}

impl PDBFormat {
    /// Parses an ATOM or HETATM record that ends at `position` in the file.
    fn parse_atom(
        &mut self,
        frame: &mut Frame,
        line: &[u8],
        position: u64,
        is_hetatm: bool,
    ) -> FormatResult<()> {
        debug_assert!(&line[..6] == b"ATOM  " || &line[..6] == b"HETATM");

        if line.len() < 54 {
            return Err(FormatError::Message(format!(
                "ATOM record '{}': line too short",
                lossy(line)
            )));
        }

        if self.atom_offsets.is_empty() {
            let serial = decode_hybrid36(5, &line[6..11]).unwrap_or_else(|e| {
                warn!("invalid atom id, assuming it is '1': {e}");
                1
            });
            let offset = serial
                .checked_sub(1)
                .and_then(|offset| usize::try_from(offset).ok())
                .unwrap_or_else(|| {
                    warn!("'{serial}' is too small, assuming id is '1'");
                    0
                });
            self.atom_offsets.push(offset);
        }

        let name = as_str(line[12..16].trim_ascii())?;
        let mut atom = if line.len() >= 78 {
            Atom::with_symbol(name, as_str(line[76..78].trim_ascii())?)
        } else {
            // Read just the atom name and hope for the best
            Atom::new(name)
        };

        let altloc = &line[16..17];
        if altloc != b" " {
            atom.properties.insert("altloc", as_str(altloc)?);
        }

        let x = parse_double(&line[30..38])?;
        let y = parse_double(&line[38..46])?;
        let z = parse_double(&line[46..54])?;
        frame.add_atom(atom, [x, y, z]);

        let atom_id = frame.len() - 1;
        let insertion_code = line[26] as char;
        // If there's no residue information so return early
        let Ok(resid) = decode_hybrid36(4, &line[22..26]) else {
            return Ok(());
        };

        let chain = line[21] as char;
        let resname = as_str(line[17..20].trim_ascii())?;

        // `self.residues` is sorted by resid, so the residues with this resid
        // are next to each other.
        let start = self.residues.partition_point(|(id, _)| id.resid < resid);
        let end = start + self.residues[start..].partition_point(|(id, _)| id.resid == resid);
        if let Some((_, residue)) = self.residues[start..end].iter_mut().find(|(id, _)| {
            id.chain == chain && id.insertion_code == insertion_code && id.resname == resname
        }) {
            // Add atom to the first matching residue
            residue.add_atom(atom_id);
        } else {
            let full_residue_id = FullResidueId {
                chain,
                resid,
                resname: resname.to_string(),
                insertion_code,
            };
            let mut residue = Residue::with_id(resname, resid);
            residue.add_atom(atom_id);

            if insertion_code != ' ' {
                residue
                    .properties
                    .insert("insertion_code", insertion_code.to_string());
            }

            // Set whether or not the residue is standardized
            residue.properties.insert("is_standard_pdb", !is_hetatm);

            // This is saved as a string (instead of a number) on purpose
            // to match MMTF format
            residue
                .properties
                .insert("chainid", (line[21] as char).to_string());

            // PDB format makes no distinction between chainid and chainname
            residue
                .properties
                .insert("chainname", (line[21] as char).to_string());

            // segment name is not part of the standard, but something added by
            // CHARM/NAMD in the un-used character range 73-76
            if line.len() > 72 {
                let segname = line[72..line.len().min(76)].trim_ascii();
                if !segname.is_empty() {
                    residue.properties.insert("segname", as_str(segname)?);
                }
            }

            // Are we within a secondary information sequence?
            if let Some((end_residue_id, description)) = self.current_secinfo.as_ref() {
                residue
                    .properties
                    .insert("secondary_structure", (*description).to_string());

                // Are we at the end of a secondary information sequence?
                if *end_residue_id == full_residue_id {
                    // we drop the current borrow to allow the mutable borrow
                    self.current_secinfo = None;
                }
            }

            // Are we at the start of a secondary information sequence?
            if let Some((_, secinfo_for_residue)) = self
                .secinfo
                .get(&full_residue_id)
                .and_then(|records| records.range(..position).next_back())
            {
                self.current_secinfo = Some(secinfo_for_residue.clone());
                residue
                    .properties
                    .insert("secondary_structure", secinfo_for_residue.1.to_string());
            }

            // Keep the residues sorted: this one goes after the others with its resid.
            self.residues.insert(end, (full_residue_id, residue));
        }

        Ok(())
    }

    fn parse_cryst1(frame: &mut Frame, line: &[u8]) -> FormatResult<()> {
        assert_eq!(&line[..6], b"CRYST1");
        if line.len() < 54 {
            return Err(FormatError::Message(format!(
                "CRYST1 record '{}': line too short",
                lossy(line)
            )));
        }

        let a = parse_double(&line[6..15])?;
        let b = parse_double(&line[15..24])?;
        let c = parse_double(&line[24..33])?;
        let alpha = parse_double(&line[33..40])?;
        let beta = parse_double(&line[40..47])?;
        let gamma = parse_double(&line[47..54])?;

        let unit_cell = UnitCell::from_lengths_angles([a, b, c], [alpha, beta, gamma])?;
        frame.set_unit_cell(unit_cell);

        if line.len() >= 55 {
            let space_group = lossy(&line[55..line.len().min(65)]);
            if !space_group.contains("P 1") && !space_group.contains("P1") {
                warn!("ignoring custom space group ({space_group}), using P1 instead");
            }
        }

        Ok(())
    }

    /// Reads the atom serial number that starts at column `initial`, and returns
    /// the index of its atom, or `None` if it comes before the first atom.
    fn read_index(&self, line: &[u8], initial: usize) -> FormatResult<Option<usize>> {
        let end = line.len().min(initial + 5);
        let serial = decode_hybrid36(5, &line[initial.min(end)..end])?;

        // The first offset is one less than the serial of the first atom, and the
        // others are the serials of the TER records, which do not have an atom.
        let Ok(serial) = usize::try_from(serial) else {
            return Ok(None);
        };
        let offsets_before = self.atom_offsets.partition_point(|&offset| offset < serial);
        Ok(match self.atom_offsets.first() {
            Some(first) if offsets_before > 0 => serial.checked_sub(offsets_before + first),
            _ => None,
        })
    }

    fn add_bond(
        frame: &mut Frame,
        line: &[u8],
        i: Option<usize>,
        j: Option<usize>,
    ) -> FormatResult<()> {
        match (i, j) {
            (Some(i), Some(j)) if i < frame.len() && j < frame.len() => {
                Ok(frame.add_bond(i, j, BondOrder::Unknown)?)
            }
            _ => {
                warn!(
                    "ignoring CONECT ('{}') with atoms that are not in the frame, which has {} atoms",
                    lossy(line),
                    frame.len()
                );
                Ok(())
            }
        }
    }

    fn parse_conect(&self, frame: &mut Frame, line: &[u8]) -> FormatResult<()> {
        debug_assert_eq!(&line[..6], b"CONECT");

        let line_length = line.trim_ascii().len();

        let index_i = self.read_index(line, 6)?;

        for start in [11, 16, 21, 26] {
            if line_length > start {
                let index_j = self.read_index(line, start)?;
                PDBFormat::add_bond(frame, line, index_i, index_j)?;
            }
        }

        Ok(())
    }

    /// Parses a HELIX record. Returns its first residue and the rest of the
    /// secondary structure, or `None` with a warning if it is malformed.
    fn parse_helix(line: &[u8]) -> FormatResult<Option<(FullResidueId, SecondaryStructure)>> {
        // the helix class in columns 39-40 is the last field we need
        if line.len() < 40 {
            warn!("HELIX record too short: {}", lossy(line));
            return Ok(None);
        }

        let chain_start = line[19] as char;
        let chain_end = line[31] as char;
        let inscode_start = line[25] as char;
        let inscode_end = line[37] as char;
        let resname_start = line[15..18].trim_ascii();
        let resname_end = line[27..30].trim_ascii();

        let (Ok(resid_start), Ok(resid_end)) = (
            decode_hybrid36(4, &line[21..25]),
            decode_hybrid36(4, &line[33..37]),
        ) else {
            warn!("HELIX record contains invalid numbers: '{}'", lossy(line));
            return Ok(None);
        };

        if chain_start != chain_end {
            warn!("HELIX chain {chain_start} and {chain_end} are not the same");
            return Ok(None);
        }

        let start = FullResidueId {
            chain: chain_start,
            resid: resid_start,
            resname: as_str(resname_start)?.to_string(),
            insertion_code: inscode_start,
        };

        let end = FullResidueId {
            chain: chain_end,
            resid: resid_end,
            resname: as_str(resname_end)?.to_string(),
            insertion_code: inscode_end,
        };

        let helix_type = lossy(line[38..40].trim_ascii());
        let Ok(helix_type) = helix_type.parse::<usize>() else {
            warn!("could not parse helix type: '{helix_type}'");
            return Ok(None);
        };

        let Some(helix) = helix_type.checked_sub(1).and_then(helix_type_name) else {
            warn!("invalid HELIX type {helix_type}");
            return Ok(None);
        };

        Ok(Some((start, (end, helix))))
    }

    /// Parses a SHEET or TURN record like [`Self::parse_helix`]. `start` and
    /// `end` are the columns of its first and last residue.
    fn parse_secondary(
        line: &[u8],
        start: usize,
        end: usize,
    ) -> FormatResult<Option<(FullResidueId, SecondaryStructure)>> {
        if line.len() < end + 10 {
            warn!("secondary structure record too short: '{}'", lossy(line));
            return Ok(None);
        }

        let resname_start = line[start..start + 3].trim_ascii();
        let resname_end = line[end..end + 3].trim_ascii();
        let chain_start = line[start + 4] as char;
        let chain_end = line[end + 4] as char;

        if chain_start != chain_end {
            warn!("secondary structure chain {chain_start} and {chain_end} are not the same");
            return Ok(None);
        }

        let (Ok(resid_start), Ok(resid_end)) = (
            decode_hybrid36(4, &line[start + 5..start + 9]),
            decode_hybrid36(4, &line[end + 5..end + 9]),
        ) else {
            warn!(
                "secondary structure record contains invalid numbers: '{}'",
                lossy(line)
            );
            return Ok(None);
        };
        let inscode_start = line[start + 9] as char;
        let inscode_end = line[end + 9] as char;

        let start = FullResidueId {
            chain: chain_start,
            resid: resid_start,
            resname: as_str(resname_start)?.to_string(),
            insertion_code: inscode_start,
        };

        let end = FullResidueId {
            chain: chain_end,
            resid: resid_end,
            resname: as_str(resname_end)?.to_string(),
            insertion_code: inscode_end,
        };

        Ok(Some((start, (end, "extended"))))
    }

    /// Parses `line` if it is a HELIX, SHEET or TURN record.
    fn parse_secinfo(
        record: &Record,
        line: &[u8],
    ) -> FormatResult<Option<(FullResidueId, SecondaryStructure)>> {
        match record {
            Record::HELIX => Self::parse_helix(line),
            Record::SHEET => Self::parse_secondary(line, 17, 28),
            Record::TURN => Self::parse_secondary(line, 15, 26),
            _ => Ok(None),
        }
    }

    fn chain_ended(&mut self, frame: &mut Frame) {
        // We drain as a 'hack' to allow for badly formatted PDB files which restart
        // the residue ID after a TER residue in cases where they should not.
        // IE a metal Ion given the chain ID of A and residue ID of 1 even though
        // this residue already exists.
        for (_, residue) in self.residues.drain(..) {
            let _ = frame.add_residue(residue);
        }
    }

    /// Returns whether the frame ends at the ENDMDL record that was just read.
    ///
    /// It does not if the next record is an END, as that one ends it then. Any
    /// repeated ENDMDL records in between are ignored.
    fn is_end_of_frame(reader: &mut TextFile) -> FormatResult<bool> {
        let mut buf = Vec::new();
        let mut bytes = 0;
        let next = loop {
            buf.clear();
            bytes += reader.read_until(b'\n', &mut buf)?;
            match get_record(&buf) {
                Record::ENDMDL => {}
                record => break record,
            }
        };
        reader.seek_relative(-(i64::try_from(bytes).expect("failed to convert bytes offset")))?;
        Ok(next != Record::END)
    }

    fn link_standard_residue_bonds(frame: &mut Frame) {
        let mut link_previous_peptide = false;
        let mut link_previous_nucleic = false;
        let mut previous_residue_id = 0;
        let mut previous_carboxylic_id = 0;

        let residues = frame.topology().residues();

        // Collect all the bonds we need to add first
        // We need at least `residues.len()` bonds to add + fudge factor
        let mut bonds_to_add = Vec::with_capacity(residues.len() * 3);

        for residue in residues {
            let Some(residue_table) = find(&residue.name) else {
                continue;
            };

            let mut atom_name_to_index = HashMap::<&str, usize>::new();
            for atom in residue {
                atom_name_to_index.insert(frame[atom].name.as_str(), atom);
            }

            let amide_nitrogen = atom_name_to_index.get("N");
            let amide_carbon = atom_name_to_index.get("C");

            // Check if the residue has an ID
            let Some(resid) = residue.id else {
                warn!("got a residue without id, this should not happen");
                return;
            };

            if link_previous_peptide
                && let Some(&n_index) = amide_nitrogen
                && resid == previous_residue_id + 1
            {
                link_previous_peptide = false;
                bonds_to_add.push((previous_carboxylic_id, n_index));
            }

            if let Some(&ac_index) = amide_carbon {
                link_previous_peptide = true;
                previous_carboxylic_id = ac_index;
                previous_residue_id = resid;
            }

            let three_prime_oxygen = atom_name_to_index.get("O3'");
            let five_prime_phosphorus = atom_name_to_index.get("P");
            if link_previous_nucleic
                && let Some(&p_index) = five_prime_phosphorus
                && resid == previous_residue_id + 1
            {
                link_previous_nucleic = false;
                bonds_to_add.push((previous_carboxylic_id, p_index));
            }
            if let Some(&o_index) = three_prime_oxygen {
                link_previous_nucleic = true;
                previous_carboxylic_id = o_index;
                previous_residue_id = resid;
            }

            // A special case missed by the standards committee??
            if let (Some(&ho5), Some(&o5)) = (
                atom_name_to_index.get("HO5'"),
                atom_name_to_index.get("O5'"),
            ) {
                bonds_to_add.push((ho5, o5));
            }

            let find_atom = |interned: usize| {
                let name = pdb_connectivity::INTERNER[interned];
                let index = atom_name_to_index.get(name).copied();
                if index.is_none() {
                    let first_char = name.as_bytes()[0] as char;
                    let second_char = name.as_bytes().get(1);

                    if first_char != 'H'
                        && name != "OXT"
                        && first_char != 'P'
                        && first_char != 'O'
                        && second_char != Some(&b'P')
                    {
                        warn!(
                            "could not find standard atom '{name}' in residue '{}' (resid {resid})",
                            residue.name
                        );
                    }
                }
                index
            };
            for link in residue_table {
                let Some(first) = find_atom(link.0) else {
                    continue;
                };
                let Some(second) = find_atom(link.1) else {
                    continue;
                };
                bonds_to_add.push((first, second));
            }
        }
        // Now add all the bonds at once
        for (i, j) in bonds_to_add {
            frame
                .add_bond(i, j, BondOrder::Unknown)
                .expect("unable to add bond to frame");
        }
    }

    /// Checks that each of the `values` fits in `width` characters when it is
    /// written with `precision` decimals. `context` names the values in the
    /// error message.
    fn check_values_size(
        values: [f64; 3],
        width: usize,
        precision: usize,
        context: &str,
    ) -> FormatResult<()> {
        // The decimal point takes a column, and a minus sign can take another.
        let digits = width - precision - 2;
        // A value below this fits even after rounding: "-998.9996" is written
        // as "-999.000". Only the other values are formatted to check.
        let always_fits = 10.0_f64.powf(digits as f64) - 1.0;
        let fits =
            |value: f64| value.abs() < always_fits || format!("{value:.precision$}").len() <= width;

        if !values.into_iter().all(fits) {
            return Err(FormatError::Message(format!(
                "value in {context} is too big for representation in PDB format"
            )));
        }

        Ok(())
    }

    /// Checks that `value` is ASCII. The columns of a record are counted in
    /// bytes, so any other text would move the values after it. `context`
    /// names the value in the error message.
    fn check_ascii(value: &str, context: &str) -> FormatResult<()> {
        if value.is_ascii() {
            return Ok(());
        }

        Err(FormatError::Message(format!(
            "the {context} '{value}' is not ASCII, it can not be written in PDB format"
        )))
    }

    fn to_pdb_index(value: i64, width: usize) -> String {
        let encoded = encode_hybrid36(width, value + 1);
        if encoded.starts_with('*')
            && (value == MAX_HYBRID36_W4_NUMBER || value == MAX_HYBRID36_W5_NUMBER)
        {
            let t = if width == 5 { "atom" } else { "residue" };
            warn!("the value for a {t} serial/id is too large, using '{encoded}' instead");
        }

        encoded
    }

    fn get_residue_information(
        residue: Option<&Residue>,
        max_resid: &mut i64,
    ) -> ResidueInformation {
        let mut info = ResidueInformation::new();

        let Some(residue) = residue else {
            let val = *max_resid;
            *max_resid += 1;
            info.resid = PDBFormat::to_pdb_index(val, 4);
            return info;
        };

        if residue
            .properties
            .get("is_standard_pdb")
            .and_then(Property::as_bool)
            .unwrap_or(false)
        {
            info.atom_hetatm = "ATOM  ".to_string();
        }

        info.resname.clone_from(&residue.name);
        if info.resname.len() > 3 {
            warn!(
                "residue '{}' name is too long, it will be truncated",
                info.resname
            );
            info.resname = info.resname.chars().take(3).collect();
        }

        if let Some(residue_id) = residue.id {
            info.resid = PDBFormat::to_pdb_index(residue_id - 1, 4);
        }

        info.chainid = residue
            .properties
            .get("chainid")
            .and_then(Property::as_str)
            .unwrap_or(" ")
            .to_string();
        if info.chainid.len() > 1 {
            warn!(
                "residues's chain id '{}' is too long, it will be trunctated",
                info.chainid
            );
            info.chainid = info.chainid.chars().next().unwrap().to_string();
        }

        info.insertion_code = residue
            .properties
            .get("insertion_code")
            .and_then(Property::as_str)
            .unwrap_or("")
            .to_string();
        if info.insertion_code.len() > 1 {
            warn!(
                "residue's insertion code '{}' is too long, it will be truncated",
                info.insertion_code
            );
            info.insertion_code = info.insertion_code.chars().next().unwrap().to_string();
        }

        info.segment = residue
            .properties
            .get("segname")
            .and_then(Property::as_str)
            .unwrap_or("")
            .to_string();
        if info.segment.len() > 4 {
            warn!(
                "residue's segment name '{}' is too long, it will be truncated",
                info.segment
            );
            info.segment = info.segment.chars().take(4).collect();
        }

        info.composition_type = residue
            .properties
            .get("composition_type")
            .and_then(Property::as_str)
            .unwrap_or("")
            .to_string();

        info
    }

    // This function adjusts a given index to account for intervening TER records.
    // It does so by determining the position of the greatest TER record in `ters`
    // and uses iterator arithmetic to calculate the adjustment. Note that `ters`
    // is expected to be sorted
    fn adjust_for_ter_residues(v: usize, ters: &[usize]) -> i64 {
        (v + ters.partition_point(|&ter| ter < v + 1)) as i64
    }
}

impl Codec for PDBFormat {
    fn read_next(&mut self, reader: &mut TextFile) -> FormatResult<Frame> {
        self.residues.clear();
        self.atom_offsets.clear();
        self.current_secinfo = None;

        let mut frame = Frame::new();
        let mut buf = Vec::new();

        let mut got_end = false;
        // whether there is something that an ENDMDL can end
        let mut in_model = false;
        while !got_end && reader.read_until(b'\n', &mut buf)? > 0 {
            let line = buf.as_slice();
            let record = get_record(line);
            in_model |= matches!(record, Record::MODEL | Record::ATOM | Record::HETATM);

            match record {
                Record::HEADER => {
                    if line.len() >= 50 {
                        frame
                            .properties
                            .insert("classification", as_str(line[10..50].trim_ascii())?);
                    }
                    if line.len() >= 59 {
                        frame
                            .properties
                            .insert("deposition_date", as_str(line[50..59].trim_ascii())?);
                    }
                    if line.len() >= 66 {
                        frame
                            .properties
                            .insert("pdb_idcode", as_str(line[62..66].trim_ascii())?);
                    }
                }
                Record::TITLE => {
                    if line.len() < 11 {
                        buf.clear();
                        continue;
                    }
                    let end = line.len().min(80);
                    let title = as_str(line[10..end].trim_ascii())?;
                    let current = frame
                        .properties
                        .get("name")
                        .and_then(|p| p.as_str())
                        .unwrap_or_default();
                    let new_title = if current.is_empty() {
                        title.to_string()
                    } else {
                        format!("{current} {title}")
                    };
                    frame.properties.insert("name", new_title);
                }
                Record::CRYST1 => PDBFormat::parse_cryst1(&mut frame, line)?,
                Record::ATOM => {
                    self.parse_atom(&mut frame, line, reader.stream_position()?, false)?
                }
                Record::HETATM => {
                    self.parse_atom(&mut frame, line, reader.stream_position()?, true)?
                }
                Record::CONECT => self.parse_conect(&mut frame, line)?,
                Record::MODEL => self.models += 1,
                // `forward` already warned about the ones that are ignored
                Record::ENDMDL => {
                    got_end = in_model && Self::is_end_of_frame(reader)?;
                    in_model = false;
                }
                Record::HELIX | Record::SHEET | Record::TURN => {
                    // `forward` already stored it, this only reports errors
                    Self::parse_secinfo(&record, line)?;
                }
                Record::TER => {
                    if line.len() >= 12 {
                        let ter_serial = decode_hybrid36(5, &line[6..11])
                            .ok()
                            .and_then(|serial| usize::try_from(serial).ok());
                        match ter_serial {
                            // This happens if the TER serial number is blank
                            Some(0) => {}
                            Some(serial) => self.atom_offsets.push(serial),
                            None => warn!("TER record not numeric: {}", lossy(line)),
                        }
                    }
                    self.chain_ended(&mut frame);
                }
                Record::END => got_end = true,
                Record::IGNORED_ => {}
                Record::UNKNOWN_ => {
                    warn!("ignoring unknown record: {}", lossy(line));
                }
            }
            buf.clear();
        }

        if !got_end {
            warn!("missing END record in file");
        }

        self.chain_ended(&mut frame);
        PDBFormat::link_standard_residue_bonds(&mut frame);
        Ok(frame)
    }

    fn forward(&mut self, reader: &mut TextFile) -> FormatResult<Option<u64>> {
        let mut buf = Vec::new();
        let start = reader.stream_position()?;
        // the first frame does not need any atoms, but the records after the
        // last model (CONECT, MASTER, ...) are not a frame of their own
        let mut is_frame = start == 0;
        let mut empty_end = None;
        // the same as in `read_next`
        let mut in_model = false;

        while reader.read_until(b'\n', &mut buf)? > 0 {
            let record = get_record(&buf);
            // an invalid record is an error of the frame it is in, so leave
            // that to `read_next`
            if let Ok(Some((start, secondary))) = Self::parse_secinfo(&record, &buf) {
                let position = reader.stream_position()?;
                self.secinfo
                    .entry(start)
                    .or_default()
                    .insert(position, secondary);
            }

            if matches!(record, Record::MODEL | Record::ATOM | Record::HETATM) {
                if let Some(end) = empty_end {
                    // there are more frames, so keep the empty one before them
                    reader.seek(SeekFrom::Start(end))?;
                    return Ok(Some(end));
                }
                is_frame = true;
                in_model = true;
            }

            let is_end = match record {
                Record::ENDMDL if !in_model => {
                    warn!("ignoring an ENDMDL record without a model before it");
                    false
                }
                Record::ENDMDL => {
                    in_model = false;
                    Self::is_end_of_frame(reader)?
                }
                Record::END => true,
                _ => false,
            };
            if is_end {
                let end = reader.stream_position()?;
                if is_frame {
                    return Ok(Some(end));
                }
                empty_end.get_or_insert(end);
            }

            buf.clear();
        }

        // Handle a file without any END record, but not an empty one
        let end = reader.stream_position()?;
        if start == 0 && end > 0 {
            Ok(Some(end))
        } else {
            Ok(None)
        }
    }

    fn write_next(&mut self, writer: &mut BufWriter<File>, frame: &Frame) -> FormatResult<()> {
        writeln!(writer, "MODEL     {:>4}", self.models + 1)?;

        let lengths = frame.unit_cell().lengths();
        let angles = frame.unit_cell().angles();

        PDBFormat::check_values_size(lengths, 9, 3, "cell lengths")?;
        PDBFormat::check_values_size(angles, 7, 2, "cell angles")?;
        // Do not try to guess the space group and the z value, just use the
        // default one.
        writeln!(
            writer,
            "CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} P 1           1",
            lengths[0], lengths[1], lengths[2], angles[0], angles[1], angles[2]
        )?;

        // Only use numbers bigger than the biggest residue id as "resSeq" for
        // atoms without associated residue.
        let residues = frame.topology().residues();
        let mut max_resid = residues.iter().filter_map(|r| r.id).fold(0, i64::max);

        // Used to skip writing unnecessary connect record
        let mut is_atom_record = vec![false; frame.len()];

        // Used for writing TER records.
        let mut ter_count = 0;
        let mut last_residue: Option<ResidueInformation> = None;
        let mut ter_serial_numbers: Vec<usize> = vec![];

        for (idx, pos) in frame.positions().iter().enumerate() {
            let mut altloc = frame[idx]
                .properties
                .get("altloc")
                .and_then(|prop| prop.as_str())
                .unwrap_or(" ")
                .to_string();
            if altloc.len() > 1 {
                warn!("altloc '{altloc}' is too long, it will be truncated");
                altloc = altloc.chars().next().unwrap().to_string();
            }

            let residue = frame.topology().residue_for_atom(idx);
            let resinfo = PDBFormat::get_residue_information(residue, &mut max_resid);

            if resinfo.atom_hetatm == "ATOM  " {
                is_atom_record[idx] = true;
            }

            debug_assert!(resinfo.resname.len() <= 3);

            if let Some(last_residue) = last_residue
                && last_residue.chainid != resinfo.chainid
                && last_residue.needs_ter_record()
            {
                let pdb_index = PDBFormat::to_pdb_index(
                    i64::try_from(idx + ter_count).expect("idx + ter_count fits in i64"),
                    5,
                );
                writeln!(
                    writer,
                    "TER   {:>5}      {:3} {}{:>4}{}",
                    pdb_index,
                    last_residue.resname,
                    last_residue.chainid,
                    last_residue.resid,
                    last_residue.insertion_code
                )?;
                ter_serial_numbers.push(idx + ter_count);
                ter_count += 1;
            }

            PDBFormat::check_values_size(*pos, 8, 3, "atomic position")?;
            for (value, context) in [
                (&frame[idx].name, "atom name"),
                (&frame[idx].symbol, "atom symbol"),
                (&altloc, "altloc"),
                (&resinfo.resname, "residue name"),
                (&resinfo.chainid, "chain id"),
                (&resinfo.insertion_code, "insertion code"),
                (&resinfo.segment, "segment name"),
            ] {
                PDBFormat::check_ascii(value, context)?;
            }
            writeln!(
                writer,
                "{:<6}{:>5} {:<4}{:1}{:3} {:1}{:>4}{:1}   {:8.3}{:8.3}{:8.3}{:6.2}{:6.2}      {: <4}{: >2}",
                resinfo.atom_hetatm,
                PDBFormat::to_pdb_index(
                    i64::try_from(idx + ter_count).expect("convert idx + ter_count"),
                    5
                ),
                frame[idx].name,
                altloc,
                resinfo.resname,
                resinfo.chainid,
                resinfo.resid,
                resinfo.insertion_code,
                pos[0],
                pos[1],
                pos[2],
                1.0,
                0.0,
                resinfo.segment,
                frame[idx].symbol
            )?;
            last_residue = residue.map(|_| resinfo);
        }

        let mut connect = vec![Vec::new(); frame.len()];
        for (bond, _) in frame.topology().bonds() {
            if is_atom_record[bond[0]] && is_atom_record[bond[1]] {
                // both must be standard residue atoms
                continue;
            }
            if bond[0] > MAX_HYBRID36_W5_NUMBER as usize
                || bond[1] > MAX_HYBRID36_W5_NUMBER as usize
            {
                warn!(
                    "atomic index is too big for CONNECT, removing the bond between {} and {}",
                    bond[0], bond[1]
                );
            }

            connect[bond[0]].push(PDBFormat::adjust_for_ter_residues(
                bond[1],
                &ter_serial_numbers,
            ));
            connect[bond[1]].push(PDBFormat::adjust_for_ter_residues(
                bond[0],
                &ter_serial_numbers,
            ));
        }

        for (idx, c) in connect.iter().enumerate().take(frame.len()) {
            let connections = c.len();
            let lines = connections / 4 + 1;
            if connections == 0 {
                continue;
            }

            let correction = PDBFormat::adjust_for_ter_residues(idx, &ter_serial_numbers);

            for conect_line in 0..lines {
                write!(
                    writer,
                    "CONECT{:>5}",
                    PDBFormat::to_pdb_index(correction, 5)
                )?;

                let last = connections.min(4 * (conect_line + 1));
                for c_ij in c.iter().take(last).skip(4 * conect_line) {
                    write!(writer, "{:>5}", PDBFormat::to_pdb_index(*c_ij, 5))?;
                }
                writeln!(writer)?;
            }
        }

        writeln!(writer, "ENDMDL")?;
        self.models += 1;

        Ok(())
    }

    /// Finalize the PDB file by writing the END record if needed
    ///
    /// This should be called when done writing to a PDB file to ensure it's properly closed
    fn finalize(&self, writer: &mut BufWriter<File>) -> FormatResult<()> {
        if self.models > 0 {
            writeln!(writer, "END")?;
        }
        Ok(())
    }
}

#[derive(Default)]
struct ResidueInformation {
    atom_hetatm: String,
    resname: String,
    resid: String,
    chainid: String,
    insertion_code: String,
    composition_type: String,
    segment: String,
}

impl ResidueInformation {
    pub fn new() -> Self {
        Self {
            atom_hetatm: "HETATM".to_string(),
            ..Default::default()
        }
    }

    pub fn needs_ter_record(&self) -> bool {
        let ct = &self.composition_type;
        // If it's empty, or matches "other"/"non-polymer" (in any ASCII case), we skip.
        let skip = ["other", "non-polymer"];
        !(ct.is_empty() || skip.iter().any(|&s| ct.eq_ignore_ascii_case(s)))
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use assert_approx_eq::assert_approx_eq;
    use tempfile::Builder;

    use crate::{
        angle::Angle,
        atom::Atom,
        bond::{Bond, BondOrder},
        dihedral::Dihedral,
        error::Result,
        formats::pdb::{decode_hybrid36, encode_hybrid36},
        frame::Frame,
        property::Property,
        residue::Residue,
        trajectory::{TrajectoryReader, TrajectoryWriter},
        unit_cell::{CellShape, UnitCell},
    };

    #[test]
    fn check_nsteps() {
        let path = Path::new("./src/tests-data/pdb/water.pdb");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 100);

        let path = Path::new("./src/tests-data/pdb/2hkb.pdb");
        let trajectory = TrajectoryReader::open(path).unwrap();
        // chemfiles reports 11, as it counts the MASTER and END records after the
        // last model as a frame
        assert_eq!(trajectory.len(), 10);
    }

    #[test]
    fn sanity_check() {
        let path = Path::new("./src/tests-data/pdb/water.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 100);

        let mut frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 297);

        let mut positions = frame.positions();
        assert_approx_eq!(positions[0][0], 0.417, 1e-3);
        assert_approx_eq!(positions[0][1], 8.303, 1e-3);
        assert_approx_eq!(positions[0][2], 11.737, 1e-3);

        assert_approx_eq!(positions[296][0], 6.664, 1e-3);
        assert_approx_eq!(positions[296][1], 11.6148, 1e-3);
        assert_approx_eq!(positions[296][2], 12.961, 1e-3);

        let cell = frame.unit_cell();
        assert_eq!(cell.shape(), CellShape::Orthorhombic);
        assert_approx_eq!(cell.lengths()[0], 15.0);
        assert_approx_eq!(cell.lengths()[1], 15.0);
        assert_approx_eq!(cell.lengths()[2], 15.0);

        trajectory.read().unwrap().unwrap();
        frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.len(), 297);
        positions = frame.positions();

        assert_approx_eq!(positions[0][0], 0.299, 1e-4);
        assert_approx_eq!(positions[0][1], 8.310, 1e-4);
        assert_approx_eq!(positions[0][2], 11.721, 1e-4);

        assert_approx_eq!(positions[296][0], 6.798, 1e-4);
        assert_approx_eq!(positions[296][1], 11.509, 1e-4);
        assert_approx_eq!(positions[296][2], 12.704, 1e-4);
    }

    #[test]
    fn read_bonds() {
        let path = Path::new("./src/tests-data/pdb/MOF-5.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();
        assert_eq!(topology.len(), 65);

        assert_eq!(topology[0].symbol, "Zn");
        assert_eq!(topology[1].symbol, "O");

        assert_eq!(topology[0].name, "ZN");
        assert_eq!(topology[1].name, "O");

        assert_eq!(topology.bonds().len(), 68);

        assert!(topology.bonds().any(|(bond, _)| bond == Bond::new(9, 38)));
        assert!(topology.bonds().any(|(bond, _)| bond == Bond::new(58, 62)));
        assert!(topology.bonds().any(|(bond, _)| bond == Bond::new(37, 24)));
        assert!(topology.bonds().any(|(bond, _)| bond == Bond::new(27, 31)));

        assert!(topology.angles().contains(&Angle::new(20, 21, 23)));
        assert!(topology.angles().contains(&Angle::new(9, 38, 44)));

        assert!(
            topology
                .dihedrals()
                .contains(&Dihedral::new(64, 62, 58, 53))
        );
        assert!(
            topology
                .dihedrals()
                .contains(&Dihedral::new(22, 21, 23, 33))
        );
    }

    #[test]
    fn protein_angles_dihedrals_impropers() {
        let path = Path::new("./src/tests-data/pdb/4hhb.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();
        assert_eq!(topology.bonds().len(), 4704);
        assert_eq!(topology.angles().len(), 6474);
        assert_eq!(topology.dihedrals().len(), 7862);
        assert_eq!(topology.impropers().len(), 1638);
    }

    macro_rules! recycle_check {
        ($width:expr, $value:expr, $hybrid:expr) => {
            assert_eq!(encode_hybrid36($width, $value), $hybrid);
            assert_eq!(
                decode_hybrid36($width, $hybrid.as_bytes()).expect(
                    format!(
                        "decode failed with width '{0}' and hybrid '{1}'",
                        $width, $hybrid
                    )
                    .as_str()
                ),
                $value
            );
        };
    }

    #[test]
    fn hybrid_encode_decode() {
        assert_eq!(decode_hybrid36(4, b"    ").unwrap(), 0);
        assert_eq!(decode_hybrid36(4, b"  -0").unwrap(), 0);

        recycle_check!(4, -999, "-999");
        recycle_check!(4, -78, "-78");
        recycle_check!(4, -6, "-6");
        recycle_check!(4, 0, "0");
        recycle_check!(4, 9999, "9999");
        recycle_check!(4, 10_000, "A000");
        recycle_check!(4, 10_001, "A001");
        recycle_check!(4, 10_002, "A002");
        recycle_check!(4, 10_003, "A003");
        recycle_check!(4, 10_004, "A004");
        recycle_check!(4, 10_005, "A005");
        recycle_check!(4, 10_006, "A006");
        recycle_check!(4, 10_007, "A007");
        recycle_check!(4, 10_008, "A008");
        recycle_check!(4, 10_009, "A009");
        recycle_check!(4, 10_010, "A00A");
        recycle_check!(4, 10_011, "A00B");
        recycle_check!(4, 10_012, "A00C");
        recycle_check!(4, 10_013, "A00D");
        recycle_check!(4, 10_014, "A00E");
        recycle_check!(4, 10_015, "A00F");
        recycle_check!(4, 10_016, "A00G");
        recycle_check!(4, 10_017, "A00H");
        recycle_check!(4, 10_018, "A00I");
        recycle_check!(4, 10_019, "A00J");
        recycle_check!(4, 10_020, "A00K");
        recycle_check!(4, 10_021, "A00L");
        recycle_check!(4, 10_022, "A00M");
        recycle_check!(4, 10_023, "A00N");
        recycle_check!(4, 10_024, "A00O");
        recycle_check!(4, 10_025, "A00P");
        recycle_check!(4, 10_026, "A00Q");
        recycle_check!(4, 10_027, "A00R");
        recycle_check!(4, 10_028, "A00S");
        recycle_check!(4, 10_029, "A00T");
        recycle_check!(4, 10_030, "A00U");
        recycle_check!(4, 10_031, "A00V");
        recycle_check!(4, 10_032, "A00W");
        recycle_check!(4, 10_033, "A00X");
        recycle_check!(4, 10_034, "A00Y");
        recycle_check!(4, 10_035, "A00Z");
        recycle_check!(4, 10_036, "A010");
        recycle_check!(4, 10_046, "A01A");
        recycle_check!(4, 10_071, "A01Z");
        recycle_check!(4, 10_072, "A020");
        recycle_check!(4, 10_000 + 36 * 36 - 1, "A0ZZ");
        recycle_check!(4, 10_000 + 36 * 36, "A100");
        recycle_check!(4, 10_000 + 36 * 36 * 36 - 1, "AZZZ");
        recycle_check!(4, 10_000 + 36 * 36 * 36, "B000");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 - 1, "ZZZZ");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36, "a000");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 + 35, "a00z");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 + 36, "a010");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 + 36 * 36 - 1, "a0zz");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 + 36 * 36, "a100");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 + 36 * 36 * 36 - 1, "azzz");
        recycle_check!(4, 10_000 + 26 * 36 * 36 * 36 + 36 * 36 * 36, "b000");
        recycle_check!(4, 10_000 + 2 * 26 * 36 * 36 * 36 - 1, "zzzz");

        assert_eq!(decode_hybrid36(5, b"    ").unwrap(), 0);
        assert_eq!(decode_hybrid36(5, b"  -0").unwrap(), 0);
        recycle_check!(5, -9999, "-9999");
        recycle_check!(5, -123, "-123");
        recycle_check!(5, -45, "-45");
        recycle_check!(5, -6, "-6");
        recycle_check!(5, 0, "0");
        recycle_check!(5, 12, "12");
        recycle_check!(5, 345, "345");
        recycle_check!(5, 6789, "6789");
        recycle_check!(5, 99_999, "99999");
        recycle_check!(5, 100_000, "A0000");
        recycle_check!(5, 100_010, "A000A");
        recycle_check!(5, 100_035, "A000Z");
        recycle_check!(5, 100_036, "A0010");
        recycle_check!(5, 100_046, "A001A");
        recycle_check!(5, 100_071, "A001Z");
        recycle_check!(5, 100_072, "A0020");
        recycle_check!(5, 100_000 + 36 * 36 - 1, "A00ZZ");
        recycle_check!(5, 100_000 + 36 * 36, "A0100");
        recycle_check!(5, 100_000 + 36 * 36 * 36 - 1, "A0ZZZ");
        recycle_check!(5, 100_000 + 36 * 36 * 36, "A1000");
        recycle_check!(5, 100_000 + 36 * 36 * 36 * 36 - 1, "AZZZZ");
        recycle_check!(5, 100_000 + 36 * 36 * 36 * 36, "B0000");
        recycle_check!(5, 100_000 + 2 * 36 * 36 * 36 * 36, "C0000");
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36 - 1, "ZZZZZ");
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36, "a0000");
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36 + 36 - 1, "a000z");
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36 + 36, "a0010");
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36 + 36 * 36 - 1, "a00zz");
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36 + 36 * 36, "a0100");
        recycle_check!(
            5,
            100_000 + 26 * 36 * 36 * 36 * 36 + 36 * 36 * 36 - 1,
            "a0zzz"
        );
        recycle_check!(5, 100_000 + 26 * 36 * 36 * 36 * 36 + 36 * 36 * 36, "a1000");
        recycle_check!(
            5,
            100_000 + 26 * 36 * 36 * 36 * 36 + 36 * 36 * 36 * 36 - 1,
            "azzzz"
        );
        recycle_check!(
            5,
            100_000 + 26 * 36 * 36 * 36 * 36 + 36 * 36 * 36 * 36,
            "b0000"
        );
        recycle_check!(5, 100_000 + 2 * 26 * 36 * 36 * 36 * 36 - 1, "zzzzz");

        assert_eq!(encode_hybrid36(4, -99_999), "****");
        assert_eq!(encode_hybrid36(4, 9_999_999), "****");
    }

    #[test]
    fn read_residue_information() {
        let path = Path::new("./src/tests-data/pdb/water.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.topology().residues().len(), 99);
        let opt_residue = frame.topology().residue_for_atom(1);
        assert!(opt_residue.is_some());
        let residue = opt_residue.unwrap();

        assert_eq!(residue.len(), 3);
        assert!(residue.contains(0));
        assert!(residue.contains(1));
        assert!(residue.contains(2));
        assert!(residue.properties.get("chainid").is_some());
        assert_eq!(
            residue
                .properties
                .get("chainid")
                .map(ToOwned::to_owned)
                .unwrap()
                .expect_str(),
            "X"
        );

        let path = Path::new("./src/tests-data/pdb/MOF-5.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.topology().residues().len(), 1);
        let residue = &frame.topology().residues()[0];
        assert_eq!(residue.len(), frame.len());
        assert_eq!(residue.name, "LIG");
    }

    #[test]
    fn read_atom_hetatm_information() {
        let path = Path::new("./src/tests-data/pdb/hemo.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        let residues = frame.topology().residues();

        assert!(!residues[0].properties["is_standard_pdb"].expect_bool());

        for res in &residues[1..] {
            assert!(res.properties["is_standard_pdb"].expect_bool());
        }
        assert_eq!(frame[74].symbol, "C");
    }

    #[test]
    fn handle_multiple_ter_records() {
        let path = Path::new("./src/tests-data/pdb/4hhb.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame[4556].name, "ND");
        assert_eq!(frame[4557].name, "FE");
        assert_eq!(
            frame.topology().bond_order(4556, 4557).unwrap(),
            BondOrder::Unknown
        );

        let topology = frame.topology();
        assert_eq!(
            topology.residues()[5].properties["secondary_structure"].expect_str(),
            "right-handed alpha helix"
        );
    }

    #[test]
    fn secondary_structure_with_insertion_code_test() {
        let path = Path::new("./src/tests-data/pdb/1bcu.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        // check that residues have been inserted correctly
        let topology = frame.topology();
        assert_eq!(topology.residue_for_atom(0).unwrap().name, "ALA");
        assert_eq!(
            topology.residue_for_atom(0).unwrap().properties["insertion_code"].expect_str(),
            "B"
        );
        assert_eq!(
            topology.residue_for_atom(5).unwrap().properties["insertion_code"].expect_str(),
            "A"
        );
        assert!(
            topology
                .residue_for_atom(13)
                .unwrap()
                .properties
                .get("insertion_code")
                .is_none(),
        );

        // // Check secondary structure, no insertion code
        assert_eq!(
            topology.residues()[9].properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );
        assert_eq!(
            topology.residues()[10].properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );
        assert_eq!(
            topology.residues()[11].properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );
        assert!(
            topology.residues()[12]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            topology.residues()[13]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            topology.residues()[14]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            topology.residues()[15]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            topology.residues()[16]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            topology.residues()[17]
                .properties
                .get("secondary_structure")
                .is_none()
        );

        // First residue in a long list of residues with the same secondary structure
        let ins_check = &topology.residues()[18];
        assert_eq!(
            ins_check.properties["secondary_structure"].expect_str(),
            "right-handed alpha helix"
        );
        assert_eq!(ins_check.properties["insertion_code"].expect_str(), "C");
        assert_eq!(ins_check.id.unwrap(), 14);
        assert_eq!(ins_check.properties["chainid"].expect_str(), "L");

        assert_eq!(
            topology.residues()[19].properties["secondary_structure"].expect_str(),
            "right-handed alpha helix"
        );
        assert_eq!(
            topology.residues()[19].properties["insertion_code"].expect_str(),
            "D"
        );
        assert_eq!(
            topology.residues()[20].properties["secondary_structure"].expect_str(),
            "right-handed alpha helix"
        );
        assert_eq!(
            topology.residues()[20].properties["insertion_code"].expect_str(),
            "E"
        );
        assert_eq!(
            topology.residues()[21].properties["secondary_structure"].expect_str(),
            "right-handed alpha helix"
        );
        assert_eq!(
            topology.residues()[21].properties["insertion_code"].expect_str(),
            "F"
        );
        assert_eq!(
            topology.residues()[22].properties["secondary_structure"].expect_str(),
            "right-handed alpha helix"
        );
        assert_eq!(
            topology.residues()[22].properties["insertion_code"].expect_str(),
            "G"
        );

        assert!(
            topology.residues()[23]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert_eq!(
            topology.residues()[23].properties["insertion_code"].expect_str(),
            "H"
        );
        assert_eq!(topology.residues()[23].id.unwrap(), 14);
        assert_eq!(
            topology.residues()[23].properties["chainid"].expect_str(),
            "L"
        );
    }

    #[test]
    fn secondary_structure_from_sheet() {
        let path = Path::new("./src/tests-data/pdb/1bcu.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        let topology = frame.topology();

        let residue_in_chain_h = |resid: i64| {
            topology
                .residues()
                .iter()
                .find(|r| {
                    r.id == Some(resid)
                        && r.properties.get("chainid").map(Property::expect_str) == Some("H")
                })
                .unwrap()
        };

        // SHEET    1   A 4 LYS H  81  MET H  84  0
        // SHEET    3   B 3 LEU H  85  ILE H  90 -1  N  TYR H  89   O  LEU H 105
        for resid in 81..=90 {
            assert_eq!(
                residue_in_chain_h(resid).properties["secondary_structure"].expect_str(),
                "extended"
            );
        }
        assert!(
            residue_in_chain_h(80)
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            residue_in_chain_h(91)
                .properties
                .get("secondary_structure")
                .is_none()
        );
    }

    #[test]
    fn read_protein_residues() {
        let path = Path::new("./src/tests-data/pdb/hemo.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();

        assert!(!topology.are_linked(2, 3));
        assert!(topology.are_linked(3, 3));
        assert!(topology.are_linked(3, 4));
        assert!(!topology.are_linked(3, 5));
        assert_eq!(topology.bonds().len(), 482);
    }

    #[test]
    fn read_nucleic_residues() {
        let path = Path::new("./src/tests-data/pdb/2hkb.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();

        assert!(topology.are_linked(3, 4));
        assert!(!topology.are_linked(3, 5));
        assert_eq!(topology.bonds().len(), 815);
    }

    #[test]
    fn read_atomic_insertion_codes() {
        let path = Path::new("./src/tests-data/pdb/insertion-code.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();

        assert_eq!(
            topology.residue_for_atom(0).unwrap().properties["insertion_code"].expect_str(),
            "a"
        );
        assert_eq!(
            topology.residue_for_atom(1).unwrap().properties["insertion_code"].expect_str(),
            "c"
        );
        assert_eq!(
            topology.residue_for_atom(2).unwrap().properties["insertion_code"].expect_str(),
            "x"
        );
        assert!(frame[3].properties.get("insertion_code").is_none());
    }

    #[test]
    fn multiple_residues_with_the_same_id() {
        let path = Path::new("./src/tests-data/pdb/psfgen-output.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();

        assert_eq!(topology.residues().len(), 3);
        assert_eq!(topology.residues()[0].name, "ALA");
        assert_eq!(topology.residues()[0].id.unwrap(), 1);
        assert_eq!(
            topology.residues()[0].properties["segname"].expect_str(),
            "PROT"
        );

        assert_eq!(topology.residues()[1].name, "GLY");
        assert_eq!(topology.residues()[1].id.unwrap(), 1);
        assert_eq!(
            topology.residues()[1].properties["segname"].expect_str(),
            "PROT"
        );

        assert_eq!(topology.residues()[2].name, "GLY");
        assert_eq!(topology.residues()[2].id.unwrap(), 2);
        assert_eq!(
            topology.residues()[2].properties["segname"].expect_str(),
            "PROT"
        );
    }

    #[test]
    fn odd_pdb_numbering() {
        let path = Path::new("./src/tests-data/pdb/odd-start.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        assert_eq!(frame.len(), 20);
        assert_eq!(frame[0].name, "C1");
        assert_eq!(frame[19].name, "C18");
        assert_eq!(
            frame.topology().bond_order(0, 1).unwrap(),
            BondOrder::Unknown
        );
        assert_eq!(
            frame.topology().bond_order(19, 13).unwrap(),
            BondOrder::Unknown
        );
    }

    #[test]
    fn atom_id_starts_at_0() {
        let path = Path::new("./src/tests-data/pdb/atom-id-0.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 2);

        assert_eq!(frame[0].name, "C1");
        assert_eq!(frame[1].name, "C2");
        assert_eq!(frame[0].symbol, "C");
        assert_eq!(frame[0].symbol, "C");
    }

    #[test]
    fn multiple_end_records() {
        let path = Path::new("./src/tests-data/pdb/end-endmdl.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 2);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 4);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 7);
    }

    #[test]
    fn multiple_model_without_end() {
        let path = Path::new("./src/tests-data/pdb/model.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 2);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 2223);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 2223);
    }

    #[test]
    fn file_generated_by_crystal_maker() {
        let path = Path::new("./src/tests-data/pdb/crystal-maker.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);

        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 8);
    }

    #[test]
    fn short_cryst1_record() {
        let path = Path::new("./src/tests-data/pdb/short-cryst1.pdb");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 1);
    }

    #[test]
    fn short_secondary_structure_records() {
        let path = Path::new("./src/tests-data/pdb/short-secondary.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 4);

        let topology = frame.topology();
        assert_eq!(topology.residues().len(), 2);
        assert!(
            topology
                .residues()
                .iter()
                .all(|r| r.properties.get("secondary_structure").is_none())
        );
    }

    #[test]
    fn malformed_secondary_structure_records() {
        let path = Path::new("./src/tests-data/pdb/bad-secondary.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 4);

        // malformed records covering residues 1-2 are skipped
        let topology = frame.topology();
        assert!(
            topology.residues()[0]
                .properties
                .get("secondary_structure")
                .is_none()
        );
        assert!(
            topology.residues()[1]
                .properties
                .get("secondary_structure")
                .is_none()
        );

        // the valid record after them is still used
        for residue in &topology.residues()[2..4] {
            assert_eq!(
                residue.properties["secondary_structure"].expect_str(),
                "right-handed alpha helix"
            );
        }
    }

    #[test]
    fn conect_with_itself() {
        let path = Path::new("./src/tests-data/pdb/self-conect.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let error = trajectory.read().unwrap_err();
        assert_eq!(
            error.to_string(),
            "can not read frame 0 of `./src/tests-data/pdb/self-conect.pdb` as PDB: can not have a bond between atom 0 and itself"
        );
    }

    #[test]
    fn conect_with_bad_index() {
        let path = Path::new("./src/tests-data/pdb/bad-conect-index.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let error = trajectory.read().unwrap_err();
        assert_eq!(
            error.message(),
            "the value '*0000' is not a valid hybrid 36 number"
        );
    }

    const ATOMS: &str = "\
ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00  0.00           N
HETATM    2  O   HOH A   2       4.000   5.000   6.000  1.00  0.00           O
";

    fn read_content(content: impl AsRef<[u8]>) -> Result<Frame> {
        let file = Builder::new().suffix(".pdb").tempfile().unwrap();
        std::fs::write(file.path(), content).unwrap();
        TrajectoryReader::open(file.path())?.read_at(0)
    }

    #[test]
    fn malformed_records() {
        let cell = "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1\n";
        for (content, message) in [
            (
                ATOMS.replace("1.000 ", "x.000 "),
                "expected a number, got 'x.000'",
            ),
            (
                ATOMS.replace("6.000 ", "      "),
                "expected a number, got ''",
            ),
            ("ATOM      1  N   ALA\n".to_string(), "line too short"),
            ("CRYST1   10.000\n".to_string(), "line too short"),
            (cell.replace(" 90.00", "  0.00"), "zero angle found"),
            (
                cell.replacen("10.000", "10.0.0", 1),
                "expected a number, got '10.0.0'",
            ),
        ] {
            let error = read_content(&content).unwrap_err().to_string();
            assert!(error.contains(message), "{content}: {error}");
        }
    }

    #[test]
    fn invalid_utf8() {
        // in all the columns of these records
        let secondary = "\
HELIX    1  HA GLY A   86  GLY A   94  1                                   9
SHEET    1   A 5 THR A 107  ARG A 110  0
TURN     1 S1A GLY A  16  GLN A  18     SURFACE
";
        let other = "\
HEADER    EXTRACELLULAR MATRIX                    22-JAN-98   1A3I
TITLE     X-RAY CRYSTALLOGRAPHIC DETERMINATION OF A COLLAGEN-LIKE
CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1
FOO   an unknown record
";
        let content = format!("{other}{secondary}{ATOMS}TER       3\nCONECT    1    2\nEND\n");
        assert_eq!(read_content(&content).unwrap().len(), 2);
        for i in 0..content.len() {
            let mut bytes = content.clone().into_bytes();
            bytes[i] = 0xe9;
            // this only has to return
            let _ = read_content(&bytes);
        }

        let error = read_content(b"TITLE     caf\xe9\n")
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("'caf\u{fffd}' is not valid UTF-8"),
            "{error}"
        );
    }

    #[test]
    fn invalid_serial_numbers() {
        // like in chemfiles, the first atom is then number 1
        for serial in ["  1#1", "   -5", "    0", "     "] {
            let atoms = ATOMS.replacen("    1", serial, 1);
            let frame = read_content(format!("{atoms}CONECT    1    2\nEND\n")).unwrap();
            assert_eq!(frame.len(), 2, "{serial}");
            assert!(frame.topology().bond_order(0, 1).is_some(), "{serial}");
        }
        for serial in ["abc#5", "   -5", "     "] {
            let frame = read_content(format!("{ATOMS}TER   {serial}      HOH A   2\nEND\n"));
            assert_eq!(frame.unwrap().len(), 2, "{serial}");
        }
    }

    #[test]
    fn conect_with_missing_atoms() {
        for (before, after) in [
            ("CONECT    1    2\n", ""),
            ("", "CONECT\n"),
            ("", "CONECT 1\n"),
            ("", "CONECT    1\n"),
            ("", "CONECT    0    1\n"),
            ("", "CONECT    1   -1\n"),
            ("", "CONECT    1    3\n"),
        ] {
            let frame = read_content(format!("{before}{ATOMS}{after}END\n")).unwrap();
            assert_eq!(frame.topology().bonds().len(), 0, "{before}{after}");
        }

        // the file can end before the last column of a serial number
        let frame = read_content(format!("{ATOMS}CONECT    1   2")).unwrap();
        assert_eq!(frame.topology().bonds().len(), 1);
    }

    #[test]
    fn short_segment_name() {
        let line = "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00  0.00      ";
        for (segment, expected) in [("", None), ("AB", Some("AB")), ("ABCD", Some("ABCD"))] {
            let frame = read_content(format!("{line}{segment}\nEND\n")).unwrap();
            let residue = &frame.topology().residues()[0];
            let segname = residue.properties.get("segname").map(Property::expect_str);
            assert_eq!(segname, expected);
        }
    }

    #[test]
    fn short_atom_record() {
        let path = Path::new("./src/tests-data/pdb/short-atom.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 9);

        assert_eq!(frame[0].name, "O");
        assert_eq!(frame[5].name, "H");
        assert_eq!(frame[0].symbol, "O");
        assert_eq!(frame[5].symbol, "H");

        assert_approx_eq!(frame.positions()[0][0], 0.417);
        assert_approx_eq!(frame.positions()[0][1], 8.303);
        assert_approx_eq!(frame.positions()[0][2], 11.737);

        assert_approx_eq!(frame.positions()[5][0], 8.922);
        assert_approx_eq!(frame.positions()[5][1], 9.426);
        assert_approx_eq!(frame.positions()[5][2], 5.320);
    }

    #[test]
    fn bug_in_1htq() {
        // https://github.com/chemfiles/chemfiles/issues/328
        // some secondary structure residues are not in the expected order
        let path = Path::new("./src/tests-data/pdb/1htq.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        let topology = frame.topology();
        // The residue IDs are out of order, but still read correctly
        let first_residue = topology.residue_for_atom(2316).unwrap();
        assert_eq!(first_residue.id.unwrap(), 503);
        assert_eq!(
            first_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        // The 'second' residue
        let second_residue = topology.residue_for_atom(2320).unwrap();
        assert_eq!(second_residue.id.unwrap(), 287);
        assert_eq!(
            second_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        // The 'third' residue
        let third_residue = topology.residue_for_atom(2332).unwrap();
        assert_eq!(third_residue.id.unwrap(), 288);
        assert_eq!(
            third_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        // The 'last' residue
        let final_residue = topology.residue_for_atom(2337).unwrap();
        assert_eq!(final_residue.id.unwrap(), 289);
        assert_eq!(
            final_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        // No secondary structure after the chain
        let no_ss_residue = topology.residue_for_atom(2341).unwrap();
        assert_eq!(no_ss_residue.id.unwrap(), 290);
        assert!(
            no_ss_residue
                .properties
                .get("secondary_structure")
                .is_none()
        );
    }

    #[test]
    fn bug_in_1avg() {
        // https://github.com/chemfiles/chemfiles/issues/342
        // some secondary structure residues are not in the expected order
        let path = Path::new("./src/tests-data/pdb/1avg.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        let topology = frame.topology();

        let pre_residue = topology.residue_for_atom(75).unwrap();
        assert_eq!(pre_residue.id.unwrap(), 1);
        assert_eq!(pre_residue.properties["insertion_code"].expect_str(), "D");
        assert!(pre_residue.properties.get("secondary_structure").is_none());

        let first_residue = topology.residue_for_atom(79).unwrap();
        assert_eq!(first_residue.id.unwrap(), 1);
        assert_eq!(first_residue.properties["insertion_code"].expect_str(), "C");
        assert_eq!(
            first_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        let second_residue = topology.residue_for_atom(88).unwrap();
        assert_eq!(second_residue.id.unwrap(), 1);
        assert_eq!(
            second_residue.properties["insertion_code"].expect_str(),
            "B"
        );
        assert_eq!(
            second_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        let third_residue = topology.residue_for_atom(93).unwrap();
        assert_eq!(third_residue.id.unwrap(), 1);
        assert_eq!(third_residue.properties["insertion_code"].expect_str(), "A");
        assert_eq!(
            third_residue.properties["secondary_structure"].expect_str(),
            "right-handed 3-10 helix"
        );

        let fourth_residue = topology.residue_for_atom(101).unwrap();
        assert_eq!(fourth_residue.id.unwrap(), 1);
        assert!(fourth_residue.properties.get("insertion_code").is_none());
        assert!(
            fourth_residue
                .properties
                .get("secondary_structure")
                .is_none()
        );
    }

    #[test]
    fn file_by_ase() {
        let path = Path::new("./src/tests-data/pdb/ase.pdb");
        let trajectory = TrajectoryReader::open(path).unwrap();
        assert_eq!(trajectory.len(), 156);
    }

    // TODO: fix this test - requires implementing compressed reading
    // #[test]
    // fn test_left_handed_helix() {
    //     let path = Path::new("./src/tests-data/pdb/insertion-code.pdb");
    //     let mut trajectory = TrajectoryReader::open(&path).unwrap();
    //     let frame = trajectory.read().unwrap().unwrap();

    //     let topology = frame.topology();

    //     assert_eq!(
    //         topology
    //             .residues[226]
    //             .get("secondary_structure")
    //             .unwrap()
    //             .expect_str(),
    //         "left-handed alpha helix"
    //     );

    //     assert_eq!(
    //         topology
    //             .residues[138]
    //             .get("secondary_structure")
    //             .unwrap()
    //             .expect_str(),
    //         "right-handed alpha helix"
    //     );
    // }

    #[test]
    #[should_panic(expected = "the value '*0000' is not a valid hybrid 36 number")]
    fn decode_bad1() {
        decode_hybrid36(5, b"*0000").unwrap();
    }

    #[test]
    #[should_panic(expected = "the value 'A*000' is not a valid hybrid 36 number")]
    fn decode_bad2() {
        decode_hybrid36(5, b"A*000").unwrap();
    }

    #[test]
    #[should_panic(expected = "the value 'a*000' is not a valid hybrid 36 number")]
    fn decode_bad3() {
        decode_hybrid36(5, b"a*000").unwrap();
    }

    #[test]
    #[should_panic(expected = "length of '12345' is greater than the width '2'. this is a bug")]
    fn decode_bad4() {
        decode_hybrid36(2, b"12345").unwrap();
    }

    #[test]
    fn write_file() {
        const EXPECTED: &str = r"MODEL        1
CRYST1   22.000   22.000   22.000  90.00  90.00  90.00 P 1           1
HETATM    1 A   A        1       1.000   2.000   3.000  1.00  0.00           A
HETATM    2 B   B        2       1.000   2.000   3.000  1.00  0.00           B
HETATM    3 C            3       1.000   2.000   3.000  1.00  0.00           C
HETATM    4 D            4       1.000   2.000   3.000  1.00  0.00           D
CONECT    1    2
CONECT    2    1
ENDMDL
MODEL        2
CRYST1   22.000   22.000   22.000  90.00  90.00  90.00 P 1           1
HETATM    1 A   A        4       1.000   2.000   3.000  1.00  0.00           A
ATOM      2 B   Bfoo A   3       1.000   2.000   3.000  1.00  0.00           B
ATOM      3 C    foo A   3       1.000   2.000   3.000  1.00  0.00           C
TER       4      foo A   3
HETATM    5 D    bar C    B      1.000   2.000   3.000  1.00  0.00      SEGM D
HETATM    6 E            5       4.000   5.000   6.000  1.00  0.00           E
HETATM    7 F    baz    -2       4.000   5.000   6.000  1.00  0.00           F
HETATM    8 G            6       4.000   5.000   6.000  1.00  0.00           G
CONECT    1    2    8
CONECT    2    1    8
CONECT    3    8
CONECT    5    8
CONECT    6    7    8
CONECT    7    6    8
CONECT    8    1    2    3    5
CONECT    8    6    7
ENDMDL
END
";
        let named_tmpfile = Builder::new()
            .prefix("test-pdb")
            .suffix(".pdb")
            .tempfile()
            .unwrap();

        // Write the expected content into the temp file
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.set_unit_cell(UnitCell::from_lengths([22.0, 22.0, 22.0]).unwrap());
        let atom = Atom::new("A");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        let atom = Atom::new("B");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        let atom = Atom::new("C");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        let atom = Atom::new("D");
        frame.add_atom(atom, [1.0, 2.0, 3.0]);
        frame.add_bond(0, 1, BondOrder::Unknown).unwrap();
        frame[0].properties.insert("altloc", "A");
        frame[1].properties.insert("altloc", "BB");

        trajectory.write(&frame).unwrap();

        let atom = Atom::new("E");
        frame.add_atom(atom, [4.0, 5.0, 6.0]);
        let atom = Atom::new("F");
        frame.add_atom(atom, [4.0, 5.0, 6.0]);
        let atom = Atom::new("G");
        frame.add_atom(atom, [4.0, 5.0, 6.0]);

        frame.add_bond(4, 5, BondOrder::Unknown).unwrap();
        frame.add_bond(0, 6, BondOrder::Unknown).unwrap();
        frame.add_bond(1, 6, BondOrder::Unknown).unwrap();
        frame.add_bond(1, 2, BondOrder::Unknown).unwrap(); // This bond will not be printed
        frame.add_bond(2, 6, BondOrder::Unknown).unwrap();
        frame.add_bond(3, 6, BondOrder::Unknown).unwrap();
        frame.add_bond(4, 6, BondOrder::Unknown).unwrap();
        frame.add_bond(5, 6, BondOrder::Unknown).unwrap();

        let mut residue = Residue::with_id("foo", 3);
        residue.add_atom(1);
        residue.add_atom(2);
        residue.properties.insert("chainid", "A");
        residue.properties.insert("is_standard_pdb", true);
        residue
            .properties
            .insert("composition_type", "L-PEPTIDE LINKING");
        frame.add_residue(residue).unwrap();

        residue = Residue::new("barbar"); // Name will be truncated in output
        residue.add_atom(3);
        residue.properties.insert("chainid", "CB");
        residue.properties.insert("insertion_code", "BB");
        residue.properties.insert("segname", "SEGMENT");
        frame.add_residue(residue).unwrap();

        residue = Residue::with_id("baz", -2);
        residue.add_atom(5);
        frame.add_residue(residue).unwrap();

        trajectory.write(&frame).unwrap();
        trajectory.finish().unwrap();

        let mut read_trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        assert_eq!(read_trajectory.len(), 2);
        let frame1 = read_trajectory.read().unwrap().unwrap();
        assert_eq!(frame1.len(), 4);
        assert_eq!(
            frame1[0].properties.get("altloc").unwrap().expect_str(),
            "A"
        );
        assert_eq!(
            frame1[1].properties.get("altloc").unwrap().expect_str(),
            "B"
        );
        assert_eq!(read_trajectory.read().unwrap().unwrap().len(), 7);

        let contents = std::fs::read_to_string(named_tmpfile.path()).unwrap();
        assert_eq!(contents, EXPECTED);
    }

    #[test]
    fn write_values_too_big_for_pdb() {
        let named_tmpfile = Builder::new().suffix(".pdb").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.resize(1).unwrap();
        frame.set_unit_cell(UnitCell::from_lengths([1_234_567_890.0; 3]).unwrap());
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "value in cell lengths is too big for representation in PDB format"
        );

        frame.set_unit_cell(UnitCell::from_lengths([12.0; 3]).unwrap());
        frame.positions_mut()[0] = [123_456_789.0, 2.0, 3.0];
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "value in atomic position is too big for representation in PDB format"
        );

        // negative values need one character for the sign
        frame.positions_mut()[0] = [-12_345_678.0, 2.0, 3.0];
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "value in atomic position is too big for representation in PDB format"
        );
    }

    #[test]
    fn text_outside_of_ascii_is_rejected() {
        let named_tmpfile = Builder::new().suffix(".pdb").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.add_atom(Atom::new("C\u{3b1}"), [0.0; 3]);
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "the atom name 'C\u{3b1}' is not ASCII, it can not be written in PDB format"
        );

        // the reader takes the byte of a chain as one character
        let mut bytes = ATOMS.as_bytes().to_vec();
        bytes[21] = 0xe9;
        let frame = read_content(&bytes).unwrap();
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "the chain id '\u{e9}' is not ASCII, it can not be written in PDB format"
        );
    }

    #[test]
    fn values_fill_their_columns_or_are_rejected() {
        let named_tmpfile = Builder::new().suffix(".pdb").tempfile().unwrap();
        let mut trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();

        let mut frame = Frame::new();
        frame.resize(1).unwrap();
        frame.set_unit_cell(UnitCell::from_lengths([99_999.999, 12.0, 12.0]).unwrap());
        frame.positions_mut()[0] = [9999.999, -999.999, 0.0];
        trajectory.write(&frame).unwrap();

        // the decimals take four of the columns, and rounding can add a digit
        for position in [
            [10_000.0, 0.0, 0.0],
            [0.0, -1000.0, 0.0],
            [0.0, 0.0, 9999.9996],
        ] {
            frame.positions_mut()[0] = position;
            assert_eq!(
                trajectory.write(&frame).unwrap_err().message(),
                "value in atomic position is too big for representation in PDB format"
            );
        }

        frame.positions_mut()[0] = [0.0; 3];
        frame.set_unit_cell(UnitCell::from_lengths([100_000.0, 12.0, 12.0]).unwrap());
        assert_eq!(
            trajectory.write(&frame).unwrap_err().message(),
            "value in cell lengths is too big for representation in PDB format"
        );
        trajectory.finish().unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.positions()[0], [9999.999, -999.999, 0.0]);
        assert_eq!(frame.unit_cell().lengths()[0], 99_999.999);
    }

    #[test]
    fn nucleic_residues_are_linked_through_the_phosphorus() {
        let path = Path::new("./src/tests-data/pdb/2hkb.pdb");
        let mut trajectory = TrajectoryReader::open(path).unwrap();
        let frame = trajectory.read().unwrap().unwrap();

        let topology = frame.topology();
        let atom = |residue: usize, name: &str| {
            topology.residues()[residue]
                .iter()
                .find(|&index| frame[index].name == name)
                .unwrap()
        };

        assert!(topology.bond_order(atom(3, "O3'"), atom(4, "P")).is_some());
        assert!(
            topology
                .bond_order(atom(3, "O3'"), atom(4, "O3'"))
                .is_none()
        );
    }

    #[test]
    fn short_title_record() {
        const CONTENT: &str = "\
TITLE  X
ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       2.000   2.000   3.000  1.00  0.00           C
END
";
        let named_tmpfile = Builder::new().suffix(".pdb").tempfile().unwrap();
        std::fs::write(named_tmpfile.path(), CONTENT).unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let frame = trajectory.read().unwrap().unwrap();
        assert_eq!(frame.len(), 2);
        assert_eq!(frame[0].name, "N");
        assert_eq!(frame.properties.get("name"), None);
    }

    #[test]
    fn file_without_frames() {
        // opening an empty file used to loop forever
        let named_tmpfile = Builder::new().suffix(".pdb").tempfile().unwrap();
        assert_eq!(
            TrajectoryReader::open(named_tmpfile.path()).unwrap().len(),
            0
        );

        let trajectory = TrajectoryWriter::create(named_tmpfile.path()).unwrap();
        trajectory.finish().unwrap();
        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        assert_eq!(trajectory.len(), 0);
        assert!(trajectory.read().unwrap().is_none());
    }

    /// The number of atoms of all frames in `content`, which has to be the same
    /// for reading the frames in order and by index.
    fn frame_sizes(content: &str) -> Vec<usize> {
        let named_tmpfile = Builder::new().suffix(".pdb").tempfile().unwrap();
        std::fs::write(named_tmpfile.path(), content).unwrap();

        let mut trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let by_index: Vec<_> = (0..trajectory.len())
            .map(|index| trajectory.read_at(index).unwrap().len())
            .collect();

        let trajectory = TrajectoryReader::open(named_tmpfile.path()).unwrap();
        let in_order: Vec<_> = trajectory.map(|frame| frame.unwrap().len()).collect();
        assert_eq!(in_order, by_index, "{content}");
        in_order
    }

    #[test]
    fn records_after_the_last_frame_are_not_a_frame() {
        let model = format!("MODEL        1\n{ATOMS}ENDMDL\n");
        let atoms = frame_sizes(&format!("{ATOMS}END\n"))[0];

        for tail in [
            "",
            "\n",
            "END\n",
            "\nEND\n",
            "END\nEND\n",
            "MASTER        0\nEND\n",
            "CONECT    1    2\n",
            "CONECT    1    2\nMASTER        0\nEND\n",
        ] {
            assert_eq!(frame_sizes(&format!("{model}{tail}")), [atoms], "{tail:?}");
            assert_eq!(
                frame_sizes(&format!("{model}{model}{tail}")),
                [atoms, atoms],
                "{tail:?}"
            );
        }
        assert_eq!(frame_sizes(&format!("{ATOMS}END\nEND\n")), [atoms]);
    }

    #[test]
    fn empty_frames_are_kept() {
        let model = format!("MODEL        1\n{ATOMS}ENDMDL\n");
        let empty = "MODEL        2\nENDMDL\n";
        let atoms = frame_sizes(&model)[0];

        assert_eq!(frame_sizes("HEADER\nEND\n"), [0]);
        assert_eq!(frame_sizes(&format!("{model}{empty}END\n")), [atoms, 0]);
        assert_eq!(
            frame_sizes(&format!("{model}{empty}{model}END\n")),
            [atoms, 0, atoms]
        );
        // an END without a model only counts when there are more frames after it
        assert_eq!(
            frame_sizes(&format!("{model}END\nEND\n{model}END\n")),
            [atoms, 0, atoms]
        );
    }

    #[test]
    fn repeated_endmdl() {
        let model = format!("MODEL        1\n{ATOMS}ENDMDL\n");
        let atoms = frame_sizes(&model)[0];

        for repeated in [
            format!("{model}ENDMDL\n{model}END\n"),
            format!("{model}ENDMDL\nENDMDL\n{model}END\n"),
            format!("{model}ENDMDL\nEND\n{model}END\n"),
            format!("{model}\nENDMDL\n{model}END\n"),
            format!("{model}{model}ENDMDL\n"),
            format!("{model}{model}ENDMDL\nEND\n"),
            format!("ENDMDL\n{model}{model}END\n"),
            // without MODEL, an ENDMDL after atoms still ends a frame
            format!("{ATOMS}ENDMDL\nENDMDL\n{ATOMS}ENDMDL\n"),
        ] {
            assert_eq!(frame_sizes(&repeated), [atoms, atoms], "{repeated}");
        }

        // an empty model is a frame, but only once
        assert_eq!(
            frame_sizes(&format!(
                "{model}MODEL        2\nENDMDL\nENDMDL\n{model}END\n"
            )),
            [atoms, 0, atoms]
        );
        // this is not an END record
        assert_eq!(
            frame_sizes(&format!("{model} END\n{model}END\n")),
            [atoms, atoms]
        );
    }

    /// The secondary structure of the residues in each frame of `content`,
    /// which has to be the same for all the ways to read the frames.
    fn secondary_structures(content: &str) -> Vec<Vec<Option<String>>> {
        let file = Builder::new().suffix(".pdb").tempfile().unwrap();
        std::fs::write(file.path(), content).unwrap();
        let open = || TrajectoryReader::open(file.path()).unwrap();
        let get = |frame: Frame| -> Vec<_> {
            let residues = frame.topology().residues().iter();
            residues
                .map(|residue| {
                    let value = residue.properties.get("secondary_structure")?;
                    Some(value.expect_str().to_string())
                })
                .collect()
        };

        let in_order: Vec<_> = open().map(|frame| get(frame.unwrap())).collect();

        let mut reader = open();
        for index in (0..in_order.len()).rev() {
            // the first frame that a reader reads, and one after later frames
            assert_eq!(get(open().read_at(index).unwrap()), in_order[index]);
            assert_eq!(get(reader.read_at(index).unwrap()), in_order[index]);
        }
        in_order
    }

    #[test]
    fn secondary_structure_does_not_depend_on_the_order_of_reading() {
        const HELIX: &str =
            "HELIX    1   1 ALA A    1  ALA A    2  1                                   2\n";
        const SHEET: &str = "SHEET    1   A 2 ALA A   1  ALA A   2  0\n";
        const RESIDUES: &str = "\
ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C
ATOM      2  CA  ALA A   2       4.000   5.000   6.000  1.00  0.00           C
ATOM      3  CA  ALA A   3       7.000   8.000   9.000  1.00  0.00           C
";
        let helix = Some("right-handed alpha helix".to_string());
        let sheet = Some("extended".to_string());
        let in_helix = vec![helix.clone(), helix.clone(), None];
        let in_sheet = vec![sheet.clone(), sheet, None];
        let model = format!("MODEL        1\n{RESIDUES}ENDMDL\n");

        // the records before the first model are for all the models
        assert_eq!(
            secondary_structures(&format!("{HELIX}{model}{model}{model}END\n")),
            [in_helix.clone(), in_helix.clone(), in_helix.clone()]
        );
        // they only count from where they are in the file
        assert_eq!(
            secondary_structures(&format!(
                "{RESIDUES}END\n{HELIX}{RESIDUES}END\n{RESIDUES}END\n{SHEET}{RESIDUES}END\n"
            )),
            [vec![None; 3], in_helix.clone(), in_helix.clone(), in_sheet]
        );
        // and are only read once when the empty frame before them is kept
        assert_eq!(
            secondary_structures(&format!("{model}END\nEND\n{HELIX}{model}END\n")),
            [vec![None; 3], vec![], in_helix]
        );

        // a helix with an end that is not in the file stops with its frame
        let no_end = HELIX.replace("ALA A    2", "ALA A    9");
        let first = format!("{RESIDUES}END\n");
        let second = first.replace("ALA A   1", "ALA A   4");
        assert_eq!(
            secondary_structures(&format!("{no_end}{first}{second}")),
            [vec![helix.clone(), helix.clone(), helix], vec![None; 3]]
        );
    }
}
