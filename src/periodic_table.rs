// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

use mendeleev::{AtomicWeight, Element};

/// Number of slots for the symbols of one or two letters: each of the 26
/// first letters, alone or followed by one of the 26 letters.
const SLOTS: usize = 26 * 27;

/// Returns the slot of a symbol of one or two ASCII letters, whatever their
/// case, or `None` for any other symbol.
const fn slot(symbol: &[u8]) -> Option<usize> {
    let (first, second) = match *symbol {
        [first] if first.is_ascii_alphabetic() => (first, 0),
        [first, second] if first.is_ascii_alphabetic() && second.is_ascii_alphabetic() => {
            (first, second.to_ascii_lowercase() - b'a' + 1)
        }
        _ => return None,
    };
    Some((first.to_ascii_uppercase() - b'A') as usize * 27 + second as usize)
}

/// Standard atomic weights of the elements, by the [`slot`] of their symbol.
/// The slots without an element are NaN.
///
/// A frame gets the mass of all its atoms from here, which makes a search
/// through the elements for each of them too slow.
static MASSES: [f64; SLOTS] = {
    let elements = Element::list();
    let mut masses = [f64::NAN; SLOTS];
    let mut i = 0;
    while i < elements.len() {
        let Some(slot) = slot(elements[i].symbol().as_bytes()) else {
            panic!("the symbol of an element has more than two letters");
        };
        masses[slot] = match elements[i].atomic_weight() {
            AtomicWeight::Interval { conventional, .. } => conventional,
            AtomicWeight::Uncertainty { weight, .. } => weight,
            // the weight is not known: this is the most stable isotope
            AtomicWeight::MassNumber { number } => number as f64,
        };
        i += 1;
    }
    masses
};

/// Returns the standard atomic weight of the element with this `symbol`, if
/// there is one. The case of the symbol does not matter.
pub(crate) fn mass(symbol: &str) -> Option<f64> {
    let mass = MASSES[slot(symbol.as_bytes())?];
    (!mass.is_nan()).then_some(mass)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mass_of_elements() {
        assert_eq!(mass("H"), Some(1.008));
        assert_eq!(mass("Zn"), Some(65.38));
        assert_eq!(mass("Og"), Some(294.0));

        assert_eq!(mass(""), None);
        assert_eq!(mass("Zz"), None);
        assert_eq!(mass("C1"), None);
        assert_eq!(mass("CA1"), None);
        assert_eq!(mass("é"), None);
    }

    #[test]
    fn all_elements_have_their_mass() {
        for element in Element::iter() {
            let expected = f64::from(element.atomic_weight());
            assert_eq!(mass(element.symbol()), Some(expected), "{element:?}");
        }
    }

    #[test]
    fn case_of_symbols_does_not_matter() {
        assert_eq!(mass("h"), Some(1.008));
        assert_eq!(mass("ZN"), Some(65.38));
        assert_eq!(mass("zn"), Some(65.38));
        assert_eq!(mass("zN"), Some(65.38));
    }
}
