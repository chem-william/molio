// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use std::collections::{HashMap, hash_map};
use std::ops::Index;

use crate::error::{Error, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PropertyKind {
    Bool,
    Integer,
    Double,
    String,
    Vector3D,
    Matrix3x3,
    VectorXD,
}

/// A value stored in [`Properties`].
///
/// Each variant can be built from its inner value with [`From`]/[`Into`]:
///
/// ```
/// use molio::{Properties, Property};
///
/// assert_eq!(Property::from(1.5), Property::Double(1.5));
/// assert_eq!(Property::from("water"), Property::String("water".to_string()));
///
/// // `Properties::insert` does the conversion
/// let mut properties = Properties::new();
/// properties.insert("energy", 1.5);
/// assert_eq!(properties["energy"], Property::Double(1.5));
/// ```
#[derive(Debug, Clone, PartialEq)]
pub enum Property {
    Bool(bool),
    Integer(i64),
    Double(f64),
    String(String),
    Vector3D([f64; 3]),
    /// A 3×3 matrix, as an array of its rows.
    Matrix3x3([[f64; 3]; 3]),
    VectorXD(Vec<f64>),
}

impl Default for Property {
    fn default() -> Self {
        Property::Bool(false)
    }
}

impl From<bool> for Property {
    fn from(value: bool) -> Self {
        Property::Bool(value)
    }
}

impl From<i64> for Property {
    fn from(value: i64) -> Self {
        Property::Integer(value)
    }
}

impl From<f64> for Property {
    fn from(value: f64) -> Self {
        Property::Double(value)
    }
}

impl From<String> for Property {
    fn from(value: String) -> Self {
        Property::String(value)
    }
}

impl From<&str> for Property {
    fn from(value: &str) -> Self {
        Property::String(value.to_owned())
    }
}

impl From<[f64; 3]> for Property {
    fn from(value: [f64; 3]) -> Self {
        Property::Vector3D(value)
    }
}

impl From<[[f64; 3]; 3]> for Property {
    fn from(value: [[f64; 3]; 3]) -> Self {
        Property::Matrix3x3(value)
    }
}

impl From<Vec<f64>> for Property {
    fn from(value: Vec<f64>) -> Self {
        Property::VectorXD(value)
    }
}

/// The named [`Property`] values of a frame, an atom or a residue.
///
/// ```
/// use molio::{Properties, Property};
///
/// let mut properties = Properties::new();
/// properties.insert("energy", 1.5);
/// properties.insert("name", "water");
///
/// assert_eq!(properties["energy"], Property::Double(1.5));
/// assert_eq!(properties.get("name"), Some(&Property::from("water")));
/// assert_eq!(properties.get("missing"), None);
/// ```
#[derive(Clone, PartialEq, Debug, Default)]
pub struct Properties(HashMap<String, Property>);

impl Properties {
    #[must_use]
    pub fn new() -> Self {
        Properties(HashMap::new())
    }

    /// Returns the number of properties.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Returns `true` if there are no properties.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Returns the property called `name`, if any.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Property> {
        self.0.get(name)
    }

    /// Returns a mutable reference to the property called `name`, if any.
    pub fn get_mut(&mut self, name: &str) -> Option<&mut Property> {
        self.0.get_mut(name)
    }

    /// Returns `true` if there is a property called `name`.
    #[must_use]
    pub fn contains_key(&self, name: &str) -> bool {
        self.0.contains_key(name)
    }

    /// Sets the property called `name` to `value`, and returns the value it
    /// had before, if any.
    pub fn insert(
        &mut self,
        name: impl Into<String>,
        value: impl Into<Property>,
    ) -> Option<Property> {
        self.0.insert(name.into(), value.into())
    }

    /// Removes the property called `name` and returns it, if any.
    pub fn remove(&mut self, name: &str) -> Option<Property> {
        self.0.remove(name)
    }

    /// Removes all properties.
    pub fn clear(&mut self) {
        self.0.clear();
    }

    /// Returns an iterator over the names and values of the properties, in
    /// no particular order.
    pub fn iter(&self) -> PropertiesIter<'_> {
        PropertiesIter(self.0.iter())
    }

    /// Returns an iterator over the names of the properties and mutable
    /// references to their values, in no particular order.
    pub fn iter_mut(&mut self) -> PropertiesIterMut<'_> {
        PropertiesIterMut(self.0.iter_mut())
    }
}

impl Index<&str> for Properties {
    type Output = Property;

    /// Returns the property called `name`.
    ///
    /// # Panics
    ///
    /// Panics if there is no property called `name`.
    fn index(&self, name: &str) -> &Self::Output {
        self.get(name)
            .unwrap_or_else(|| panic!("there is no property called '{name}'"))
    }
}

impl<K: Into<String>, V: Into<Property>> Extend<(K, V)> for Properties {
    fn extend<I: IntoIterator<Item = (K, V)>>(&mut self, iter: I) {
        self.0.extend(
            iter.into_iter()
                .map(|(name, value)| (name.into(), value.into())),
        );
    }
}

impl<K: Into<String>, V: Into<Property>> FromIterator<(K, V)> for Properties {
    fn from_iter<I: IntoIterator<Item = (K, V)>>(iter: I) -> Self {
        let mut properties = Properties::new();
        properties.extend(iter);
        properties
    }
}

impl<'a> IntoIterator for &'a Properties {
    type Item = (&'a str, &'a Property);
    type IntoIter = PropertiesIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'a> IntoIterator for &'a mut Properties {
    type Item = (&'a str, &'a mut Property);
    type IntoIter = PropertiesIterMut<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

/// Iterator over the names and values of [`Properties`], returned by
/// [`Properties::iter`].
#[derive(Clone, Debug)]
pub struct PropertiesIter<'a>(hash_map::Iter<'a, String, Property>);

impl<'a> Iterator for PropertiesIter<'a> {
    type Item = (&'a str, &'a Property);

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next().map(|(name, value)| (name.as_str(), value))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.0.size_hint()
    }
}

impl ExactSizeIterator for PropertiesIter<'_> {}

/// Iterator over the names of [`Properties`] and mutable references to their
/// values, returned by [`Properties::iter_mut`].
#[derive(Debug)]
pub struct PropertiesIterMut<'a>(hash_map::IterMut<'a, String, Property>);

impl<'a> Iterator for PropertiesIterMut<'a> {
    type Item = (&'a str, &'a mut Property);

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next().map(|(name, value)| (name.as_str(), value))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.0.size_hint()
    }
}

impl ExactSizeIterator for PropertiesIterMut<'_> {}

impl Property {
    /// Returns the kind of this property.
    #[must_use]
    pub fn kind(&self) -> PropertyKind {
        match self {
            Property::Bool(_) => PropertyKind::Bool,
            Property::Integer(_) => PropertyKind::Integer,
            Property::Double(_) => PropertyKind::Double,
            Property::String(_) => PropertyKind::String,
            Property::Vector3D(_) => PropertyKind::Vector3D,
            Property::Matrix3x3(_) => PropertyKind::Matrix3x3,
            Property::VectorXD(_) => PropertyKind::VectorXD,
        }
    }

    /// Returns the boolean value if this is a [`Property::Bool`] property, or `None` otherwise.
    #[must_use]
    pub fn as_bool(&self) -> Option<bool> {
        if let Property::Bool(b) = *self {
            Some(b)
        } else {
            None
        }
    }

    /// Returns the boolean value.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::Bool`].
    #[must_use]
    pub fn expect_bool(&self) -> bool {
        match *self {
            Property::Bool(b) => b,
            ref other => panic!("expected Bool, found {other:?}"),
        }
    }

    /// Returns the integer value if this is a [`Property::Integer`] property, or `None` otherwise.
    #[must_use]
    pub fn as_integer(&self) -> Option<i64> {
        if let Property::Integer(i) = *self {
            Some(i)
        } else {
            None
        }
    }

    /// Returns the integer value.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::Integer`].
    #[must_use]
    pub fn expect_integer(&self) -> i64 {
        match *self {
            Property::Integer(i) => i,
            ref other => panic!("expected Integer, found {other:?}"),
        }
    }

    /// Returns the double value if this is a [`Property::Double`] property, or `None` otherwise.
    #[must_use]
    pub fn as_double(&self) -> Option<f64> {
        if let Property::Double(x) = *self {
            Some(x)
        } else {
            None
        }
    }

    /// Returns the double value.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::Double`].
    #[must_use]
    pub fn expect_double(&self) -> f64 {
        match *self {
            Property::Double(d) => d,
            ref other => panic!("expected Double, found {other:?}"),
        }
    }

    /// Returns the string slice if this is a [`Property::String`] property, or `None` otherwise.
    #[must_use]
    pub fn as_string(&self) -> Option<&str> {
        if let Property::String(ref s) = *self {
            Some(s)
        } else {
            None
        }
    }

    /// Returns the string slice.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::String`].
    #[must_use]
    pub fn expect_string(&self) -> &str {
        match *self {
            Property::String(ref s) => s,
            ref other => panic!("expected String, found {other:?}"),
        }
    }

    /// Returns the 3D vector if this is a [`Property::Vector3D`] property, or `None` otherwise.
    #[must_use]
    pub fn as_vector3d(&self) -> Option<[f64; 3]> {
        if let Property::Vector3D(v) = *self {
            Some(v)
        } else {
            None
        }
    }

    /// Returns the 3D vector.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::Vector3D`].
    #[must_use]
    pub fn expect_vector3d(&self) -> [f64; 3] {
        match *self {
            Property::Vector3D(v) => v,
            ref other => panic!("expected Vector3D, found {other:?}"),
        }
    }

    /// Returns the rows of the 3×3 matrix if this is a [`Property::Matrix3x3`] property, or `None` otherwise.
    #[must_use]
    pub fn as_matrix3x3(&self) -> Option<[[f64; 3]; 3]> {
        if let Property::Matrix3x3(m) = *self {
            Some(m)
        } else {
            None
        }
    }

    /// Returns the rows of the 3×3 matrix.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::Matrix3x3`].
    #[must_use]
    pub fn expect_matrix3x3(&self) -> [[f64; 3]; 3] {
        match *self {
            Property::Matrix3x3(m) => m,
            ref other => panic!("expected Matrix3x3, found {other:?}"),
        }
    }

    /// Returns the vector if this is a [`Property::VectorXD`] property, or `None` otherwise.
    #[must_use]
    pub fn as_vectorxd(&self) -> Option<&[f64]> {
        if let Property::VectorXD(ref v) = *self {
            Some(v)
        } else {
            None
        }
    }

    /// Returns the vector.
    ///
    /// # Panics
    ///
    /// Panics if the property is not [`Property::VectorXD`].
    #[must_use]
    pub fn expect_vectorxd(&self) -> &[f64] {
        match *self {
            Property::VectorXD(ref v) => v,
            ref other => panic!("expected VectorXD, found {other:?}"),
        }
    }

    /// Parses the given string `value` into a [`Property`] of the specified [`PropertyKind`].
    ///
    /// # Errors
    ///
    /// Returns an error if `value` cannot be parsed into the requested kind.
    // Only the XYZ format parses properties.
    #[cfg_attr(not(feature = "xyz"), allow(dead_code))]
    pub(crate) fn parse_value(value: &str, kind: PropertyKind) -> Result<Property> {
        match kind {
            PropertyKind::String => StringParser::parse(value),
            PropertyKind::Bool => BoolParser::parse(value),
            PropertyKind::Integer => IntegerParser::parse(value),
            PropertyKind::Double => DoubleParser::parse(value),
            PropertyKind::Vector3D => Vector3DParser::parse(value),
            PropertyKind::Matrix3x3 => Matrix3x3Parser::parse(value),
            PropertyKind::VectorXD => VectorXDParser::parse(value),
        }
    }
}
/// Builds a matrix from its nine values in column-major order, which is how
/// the text formats store a matrix.
fn matrix_from_columns(values: &[f64]) -> [[f64; 3]; 3] {
    std::array::from_fn(|row| std::array::from_fn(|column| values[3 * column + row]))
}

/// Returns the nine values of `matrix` in column-major order, which is how the
/// text formats store a matrix.
#[cfg(any(test, feature = "xyz", feature = "sdf"))]
pub(crate) fn matrix_to_columns(matrix: &[[f64; 3]; 3]) -> [f64; 9] {
    std::array::from_fn(|i| matrix[i % 3][i / 3])
}

/// Helper trait for parsing values into Property
trait ValueParser {
    fn parse(value: &str) -> Result<Property>;
}

struct StringParser;
struct BoolParser;
struct IntegerParser;
struct DoubleParser;
struct Vector3DParser;
struct Matrix3x3Parser;
struct VectorXDParser;

impl ValueParser for StringParser {
    fn parse(value: &str) -> Result<Property> {
        Ok(Property::String(value.to_string()))
    }
}

impl ValueParser for BoolParser {
    fn parse(value: &str) -> Result<Property> {
        match value.to_lowercase().as_str() {
            "t" | "true" => Ok(Property::Bool(true)),
            "f" | "false" => Ok(Property::Bool(false)),
            _ => Err(Error::Generic(format!("invalid boolean value: {value}"))),
        }
    }
}

impl ValueParser for IntegerParser {
    fn parse(value: &str) -> Result<Property> {
        value
            .parse::<i64>()
            .map(Property::Integer)
            .map_err(|e| Error::Generic(format!("failed to parse integer '{value}': {e}")))
    }
}

impl ValueParser for DoubleParser {
    fn parse(value: &str) -> Result<Property> {
        value
            .parse::<f64>()
            .map(Property::Double)
            .map_err(|e| Error::Generic(format!("failed to parse number: {e}")))
    }
}

impl ValueParser for Vector3DParser {
    fn parse(value: &str) -> Result<Property> {
        let parts: Vec<&str> = value.split_whitespace().collect();
        if parts.len() != 3 {
            return Err(Error::Generic(format!(
                "Vector3D requires exactly 3 components, got {}: {parts:?}",
                parts.len()
            )));
        }
        let x = parts[0]
            .parse::<f64>()
            .map_err(|e| Error::Generic(format!("failed to parse x component: {e}")))?;
        let y = parts[1]
            .parse::<f64>()
            .map_err(|e| Error::Generic(format!("failed to parse y component: {e}")))?;
        let z = parts[2]
            .parse::<f64>()
            .map_err(|e| Error::Generic(format!("failed to parse z component: {e}")))?;
        Ok(Property::Vector3D([x, y, z]))
    }
}

impl ValueParser for Matrix3x3Parser {
    fn parse(value: &str) -> Result<Property> {
        let parts: Vec<&str> = value.split_whitespace().collect();
        if parts.len() != 9 {
            return Err(Error::Generic(format!(
                "Matrix3x3 requires exactly 9 components, got {}: {parts:?}",
                parts.len()
            )));
        }
        let nums: Result<Vec<f64>, _> = parts.iter().map(|s| s.parse::<f64>()).collect();
        nums.map(|n| Property::Matrix3x3(matrix_from_columns(&n)))
            .map_err(|e| Error::Generic(format!("failed to parse matrix components: {e}")))
    }
}

impl ValueParser for VectorXDParser {
    fn parse(value: &str) -> Result<Property> {
        let parts: Vec<&str> = value.split_whitespace().collect();
        let nums: Result<Vec<f64>, _> = parts.iter().map(|s| s.parse::<f64>()).collect();
        nums.map(Property::VectorXD)
            .map_err(|e| Error::Generic(format!("failed to parse vector components: {e}")))
    }
}

#[cfg(test)]
mod tests {
    use assert_approx_eq::assert_approx_eq;

    use super::*;

    #[test]
    fn test_bool_property() {
        let prop = Property::Bool(true);
        assert_eq!(prop.as_bool(), Some(true));
        assert!(prop.expect_bool());
        assert_eq!(prop.as_double(), None);
    }

    #[test]
    fn test_integer_property() {
        let prop = Property::from(-7);
        assert_eq!(prop.kind(), PropertyKind::Integer);
        assert_eq!(prop.as_integer(), Some(-7));
        assert_eq!(prop.expect_integer(), -7);
        // no conversion between integers and doubles
        assert_eq!(prop.as_double(), None);
        assert_eq!(Property::Double(-7.0).as_integer(), None);

        let parse = |value| Property::parse_value(value, PropertyKind::Integer);
        assert_eq!(parse("-7").unwrap(), prop);
        assert!(parse("7.0").is_err());
        assert!(parse("9223372036854775808").is_err());
    }

    #[test]
    fn test_double_property() {
        let prop = Property::Double(std::f64::consts::PI);
        assert_eq!(prop.as_double(), Some(std::f64::consts::PI));
        assert_approx_eq!(prop.expect_double(), std::f64::consts::PI);
        assert_eq!(prop.as_bool(), None);
    }

    #[test]
    fn test_string_property() {
        let prop = Property::String("test".to_string());
        assert_eq!(prop.as_string(), Some("test"));
        assert_eq!(prop.expect_string(), "test");
        assert_eq!(prop.as_double(), None);
    }

    #[test]
    fn test_vector3d_property() {
        let vec = [1.0, 2.0, 3.0];
        let prop = Property::Vector3D(vec);
        assert_eq!(prop.as_vector3d(), Some(vec));
        assert_eq!(prop.expect_vector3d(), vec);
        assert_eq!(prop.as_double(), None);
    }

    #[test]
    fn test_matrix3x3_property() {
        let matrix = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
        let prop = Property::Matrix3x3(matrix);

        assert_eq!(prop.as_matrix3x3(), Some(matrix));
        assert_eq!(prop.expect_matrix3x3(), matrix);
        assert_eq!(prop.as_double(), None);
    }

    #[test]
    #[should_panic(expected = "expected Bool")]
    fn test_expect_bool_panic() {
        let prop = Property::Double(1.0);
        let _ = prop.expect_bool();
    }

    #[test]
    #[should_panic(expected = "expected Double")]
    fn test_expect_double_panic() {
        let prop = Property::String("test".to_string());
        let _ = prop.expect_double();
    }

    #[test]
    #[should_panic(expected = "expected String")]
    fn test_expect_string_panic() {
        let prop = Property::Double(1.0);
        let _ = prop.expect_string();
    }

    #[test]
    #[should_panic(expected = "expected Vector3D")]
    fn test_expect_vector3d_panic() {
        let prop = Property::Double(1.0);
        let _ = prop.expect_vector3d();
    }

    #[test]
    #[should_panic(expected = "expected Matrix3x3")]
    fn test_expect_matrix3x3_panic() {
        let prop = Property::Double(1.0);
        let _ = prop.expect_matrix3x3();
    }

    #[test]
    #[should_panic(expected = "expected VectorXD")]
    fn test_expect_vectorxd_panic() {
        let prop = Property::Double(1.0);
        let _ = prop.expect_vectorxd();
    }

    #[test]
    fn test_property_equality() {
        // Test basic equality
        assert_eq!(Property::Bool(true), Property::Bool(true));
        assert_eq!(
            Property::String("test".to_string()),
            Property::String("test".to_string())
        );
        assert_eq!(Property::Double(1.0), Property::Double(1.0));
        assert_eq!(
            Property::Vector3D([1.0, 2.0, 3.0]),
            Property::Vector3D([1.0, 2.0, 3.0])
        );

        // Floats compare exactly
        assert_ne!(Property::Double(1.0), Property::Double(1.0 + f64::EPSILON));

        // Test different types are not equal
        assert_ne!(Property::Bool(true), Property::String("true".to_string()));
        assert_ne!(Property::Double(1.0), Property::Bool(true));

        // Test NaN and infinity handling
        assert_ne!(Property::Double(f64::NAN), Property::Double(f64::NAN));
        assert_eq!(
            Property::Double(f64::INFINITY),
            Property::Double(f64::INFINITY)
        );
        assert_eq!(
            Property::Double(f64::NEG_INFINITY),
            Property::Double(f64::NEG_INFINITY)
        );
    }

    #[test]
    fn test_vector_xd_property() {
        let vec = vec![1.0, 2.0, 3.0, 4.0, 5.0];
        let prop = Property::VectorXD(vec.clone());

        assert_eq!(prop.as_vectorxd(), Some(vec.as_slice()));
        assert_eq!(prop.expect_vectorxd(), vec);
        assert_eq!(prop.as_double(), None);
        assert_eq!(Property::Double(1.0).as_vectorxd(), None);

        assert_eq!(
            Property::VectorXD(vec.clone()),
            Property::VectorXD(vec.clone())
        );
        assert_ne!(
            Property::VectorXD(vec.clone()),
            Property::VectorXD(vec![1.0, 2.0, 3.0, 4.0, 6.0])
        );
        assert_ne!(
            Property::VectorXD(vec.clone()),
            Property::VectorXD(vec![1.0, 2.0, 3.0])
        );
    }

    #[test]
    fn test_properties_container() {
        let mut properties = Properties::new();

        // Test insertion
        properties.insert("bool_prop".to_string(), Property::Bool(true));
        properties.insert(
            "double_prop".to_string(),
            Property::Double(std::f64::consts::PI),
        );
        properties.insert(
            "string_prop".to_string(),
            Property::String("hello".to_string()),
        );

        // Test retrieval
        assert_eq!(properties.get("bool_prop").unwrap().as_bool(), Some(true));
        assert_approx_eq!(
            properties.get("double_prop").unwrap().expect_double(),
            std::f64::consts::PI
        );
        assert_eq!(
            properties.get("string_prop").unwrap().expect_string(),
            "hello"
        );

        // Test non-existent key
        assert!(properties.get("nonexistent").is_none());

        // Test update
        properties.insert("bool_prop".to_string(), Property::Bool(false));
        assert_eq!(properties.get("bool_prop").unwrap().as_bool(), Some(false));

        // Test removal
        properties.remove("string_prop");
        assert!(properties.get("string_prop").is_none());

        // Test iteration
        let keys: Vec<_> = properties.iter().map(|(name, _)| name).collect();
        assert_eq!(keys.len(), 2);
        assert!(keys.contains(&"bool_prop"));
        assert!(keys.contains(&"double_prop"));
    }

    #[test]
    fn test_property_from() {
        assert_eq!(Property::from(true), Property::Bool(true));
        assert_eq!(Property::from(1.5), Property::Double(1.5));
        assert_eq!(
            Property::from("hello"),
            Property::String("hello".to_string())
        );
        assert_eq!(
            Property::from("hello".to_string()),
            Property::String("hello".to_string())
        );
        assert_eq!(
            Property::from([1.0, 2.0, 3.0]),
            Property::Vector3D([1.0, 2.0, 3.0])
        );
        assert_eq!(
            Property::from([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
            Property::Matrix3x3([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        );
        assert_eq!(
            Property::from(vec![1.0, 2.0]),
            Property::VectorXD(vec![1.0, 2.0])
        );
    }

    #[test]
    fn test_parse_bool() {
        assert_eq!(BoolParser::parse("true").unwrap(), Property::Bool(true));
        assert_eq!(BoolParser::parse("True").unwrap(), Property::Bool(true));
        assert_eq!(BoolParser::parse("t").unwrap(), Property::Bool(true));
        assert_eq!(BoolParser::parse("T").unwrap(), Property::Bool(true));

        assert_eq!(BoolParser::parse("false").unwrap(), Property::Bool(false));
        assert_eq!(BoolParser::parse("False").unwrap(), Property::Bool(false));
        assert_eq!(BoolParser::parse("f").unwrap(), Property::Bool(false));
        assert_eq!(BoolParser::parse("F").unwrap(), Property::Bool(false));

        assert!(BoolParser::parse("invalid").is_err());
    }

    #[test]
    fn test_parse_double() {
        assert_approx_eq!(
            DoubleParser::parse(&std::f64::consts::PI.to_string())
                .unwrap()
                .expect_double(),
            std::f64::consts::PI
        );
        assert_approx_eq!(DoubleParser::parse("-1.5").unwrap().expect_double(), -1.5);
        assert_approx_eq!(DoubleParser::parse("0").unwrap().expect_double(), 0.0);
        assert_approx_eq!(
            DoubleParser::parse("1e6").unwrap().expect_double(),
            1_000_000.0
        );

        assert!(DoubleParser::parse("not_a_number").is_err());
    }

    #[test]
    fn test_parse_vector3d() {
        let result = Vector3DParser::parse("1.0 2.0 3.0").unwrap();
        assert_eq!(result.as_vector3d().unwrap(), [1.0, 2.0, 3.0]);

        // Not enough components
        assert!(Vector3DParser::parse("1.0 2.0").is_err());

        // Too many components
        assert!(Vector3DParser::parse("1.0 2.0 3.0 4.0").is_err());

        // Invalid components
        assert!(Vector3DParser::parse("1.0 invalid 3.0").is_err());
    }

    #[test]
    fn test_parse_matrix3x3() {
        let result = Matrix3x3Parser::parse("1.0 2.0 3.0 4.0 5.0 6.0 7.0 8.0 9.0").unwrap();
        let matrix = result.as_matrix3x3().unwrap();

        // the values are the columns of the matrix, one after the other
        assert_eq!(matrix, [[1.0, 4.0, 7.0], [2.0, 5.0, 8.0], [3.0, 6.0, 9.0]]);
        assert_eq!(
            matrix_to_columns(&matrix),
            [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]
        );

        // Not enough components
        assert!(Matrix3x3Parser::parse("1.0 2.0 3.0 4.0").is_err());

        // Too many components
        assert!(Matrix3x3Parser::parse("1.0 2.0 3.0 4.0 5.0 6.0 7.0 8.0 9.0 10.0").is_err());

        // Invalid components
        assert!(Matrix3x3Parser::parse("1.0 2.0 3.0 4.0 invalid 6.0 7.0 8.0 9.0").is_err());
    }

    #[test]
    fn test_parse_vectorxd() {
        let result = VectorXDParser::parse("1.0 2.0 3.0 4.0 5.0").unwrap();

        match result {
            Property::VectorXD(vec) => {
                assert_eq!(vec.len(), 5);
                assert_approx_eq!(vec[0], 1.0);
                assert_approx_eq!(vec[1], 2.0);
                assert_approx_eq!(vec[2], 3.0);
                assert_approx_eq!(vec[3], 4.0);
                assert_approx_eq!(vec[4], 5.0);
            }
            _ => panic!("Expected VectorXD property"),
        }

        // Empty input should give empty vector
        let empty_result = VectorXDParser::parse("").unwrap();
        match empty_result {
            Property::VectorXD(vec) => assert_eq!(vec.len(), 0),
            _ => panic!("Expected VectorXD property"),
        }

        // Invalid components
        assert!(VectorXDParser::parse("1.0 2.0 invalid 4.0").is_err());
    }

    #[test]
    fn test_parse_value() {
        // Test general parse_value method
        assert_eq!(
            Property::parse_value("true", PropertyKind::Bool).unwrap(),
            Property::Bool(true)
        );

        assert_approx_eq!(
            Property::parse_value(&std::f64::consts::PI.to_string(), PropertyKind::Double)
                .unwrap()
                .expect_double(),
            std::f64::consts::PI
        );

        assert_eq!(
            Property::parse_value("hello", PropertyKind::String)
                .unwrap()
                .expect_string(),
            "hello"
        );

        let vector = Property::parse_value("1.0 2.0 3.0", PropertyKind::Vector3D).unwrap();
        assert_eq!(vector.as_vector3d().unwrap(), [1.0, 2.0, 3.0]);
    }

    #[test]
    fn test_matrix_direct_comparison() {
        let matrix1 = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
        let matrix2 = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];

        let prop1 = Property::Matrix3x3(matrix1);
        let prop2 = Property::Matrix3x3(matrix2);

        // Test that the properties are equal
        assert_eq!(prop1, prop2);

        // Create a slightly different matrix
        let matrix3 = [[1.0, 2.0, 3.0], [4.0, 5.1, 6.0], [7.0, 8.0, 9.0]];
        let prop3 = Property::Matrix3x3(matrix3);

        // Should not be equal
        assert_ne!(prop1, prop3);
    }

    #[test]
    fn test_properties_insert_converts() {
        let mut properties = Properties::new();
        assert_eq!(properties.insert("energy", 1.5), None);
        assert_eq!(
            properties.insert(String::from("energy"), 2),
            Some(Property::Double(1.5))
        );
        assert_eq!(properties["energy"], Property::Integer(2));
        assert!(properties.contains_key("energy"));
        assert_eq!(properties.len(), 1);

        properties.clear();
        assert!(properties.is_empty());
    }

    #[test]
    #[should_panic(expected = "there is no property called 'missing'")]
    fn test_properties_index_panic() {
        let _ = &Properties::new()["missing"];
    }

    #[test]
    fn test_properties_mutation() {
        let mut properties: Properties = [("a", 1), ("b", 2)].into_iter().collect();
        properties.extend([("c", 3.0)]);
        assert_eq!(properties.len(), 3);

        *properties.get_mut("a").unwrap() = true.into();
        assert_eq!(properties["a"], Property::Bool(true));
        assert!(properties.get_mut("missing").is_none());

        assert_eq!(properties.iter_mut().len(), 3);
        for (name, value) in &mut properties {
            *value = name.into();
        }
        for (name, value) in properties.iter() {
            assert_eq!(value.expect_string(), name);
        }
    }

    #[test]
    fn test_properties_iter() {
        let mut properties = Properties::new();
        properties.insert("bool_prop".to_string(), Property::Bool(true));
        properties.insert(
            "double_prop".to_string(),
            Property::Double(std::f64::consts::PI),
        );

        // Test direct iteration over properties
        let mut prop_count = 0;
        for (key, prop) in &properties {
            prop_count += 1;
            match key {
                "bool_prop" => assert_eq!(prop.as_bool(), Some(true)),
                "double_prop" => assert_approx_eq!(prop.expect_double(), std::f64::consts::PI),
                _ => panic!("Unexpected property key: {key}"),
            }
        }
        assert_eq!(prop_count, 2);

        // Test iteration through IntoIterator implementation
        let mut prop_count = 0;
        for (key, _) in &properties {
            prop_count += 1;
            assert!(key == "bool_prop" || key == "double_prop");
        }
        assert_eq!(prop_count, 2);
    }
}
