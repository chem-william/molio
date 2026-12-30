// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
//
// See LICENSE at the project root for full text.

//! Reader for ULM files, the container format of ASE and GPAW.
//!
//! A file starts with a 48 bytes header, where all integers are little endian `i64`:
//!
//! | offset | content                                       |
//! | ------ | --------------------------------------------- |
//! | 0      | magic, `- of Ulm` (`AFFormat` in old files)   |
//! | 8      | tag, 16 bytes of ASCII padded with spaces     |
//! | 24     | version of the format                         |
//! | 32     | number of items                               |
//! | 40     | position of the table with the items' offsets |
//!
//! Every item is the length of a JSON object followed by the object. A key ending in a dot is
//! either a nested object, or refers to binary data elsewhere in the file with
//! `{"ndarray": [shape, dtype, offset]}`.

use std::borrow::Cow;
use std::fs::File;
use std::io::{BufReader, Read, Seek};
use std::path::Path;

use serde_json::{Map, Value};

use crate::error::{FormatError, FormatResult};

const MAGIC: [&[u8; 8]; 2] = [b"- of Ulm", b"AFFormat"];

/// Key of the objects that replace `NaN` and the infinities, which are not valid JSON.
const NON_FINITE_KEY: &str = "__molio_float__";

fn error(reason: impl AsRef<str>) -> FormatError {
    FormatError::Message(format!("ULM file: {}", reason.as_ref()))
}

/// An n-dimensional array in row-major order. Scalars have an empty shape.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Array {
    pub(crate) shape: Vec<usize>,
    pub(crate) values: Vec<f64>,
}

impl Array {
    /// Convert a number, a boolean, a (nested) list or an array encoded by ASE.
    ///
    /// Returns `None` for anything else, including lists that are not rectangular.
    pub(crate) fn from_json(value: &Value) -> Option<Self> {
        let scalar = |value| Self {
            shape: Vec::new(),
            values: vec![value],
        };
        match value {
            Value::Bool(value) => Some(scalar(f64::from(u8::from(*value)))),
            Value::Number(value) => value.as_f64().map(scalar),
            Value::Object(object) => {
                if let Some(value) = object.get(NON_FINITE_KEY) {
                    return value.as_str()?.parse().ok().map(scalar);
                }
                let [shape, _dtype, values] = object.get("__ndarray__")?.as_array()?.as_slice()
                else {
                    return None;
                };
                let shape = parse_shape(shape)?;
                let Self { values, .. } = Self::from_json(values)?;
                (element_count(&shape)? == values.len()).then_some(Self { shape, values })
            }
            Value::Array(items) => {
                let mut shape = vec![items.len()];
                let mut values = Vec::with_capacity(items.len());
                for (i, item) in items.iter().enumerate() {
                    let item = Self::from_json(item)?;
                    if i == 0 {
                        shape.extend(&item.shape);
                    } else if shape[1..] != item.shape {
                        return None;
                    }
                    values.extend(item.values);
                }
                Some(Self { shape, values })
            }
            Value::Null | Value::String(_) => None,
        }
    }
}

fn parse_shape(shape: &Value) -> Option<Vec<usize>> {
    shape
        .as_array()?
        .iter()
        .map(|n| usize::try_from(n.as_u64()?).ok())
        .collect()
}

fn element_count(shape: &[usize]) -> Option<usize> {
    shape
        .iter()
        .try_fold(1_usize, |n, &size| n.checked_mul(size))
}

/// The size in bytes of an element, and a function to convert the elements from the given endianness.
type Decoder = (usize, fn(&[u8], bool) -> Vec<f64>);

fn decoder(dtype: &str) -> Option<Decoder> {
    macro_rules! decoder {
        ($type:ty) => {
            (size_of::<$type>(), |bytes, little_endian| {
                let from_bytes = if little_endian {
                    <$type>::from_le_bytes
                } else {
                    <$type>::from_be_bytes
                };
                let (elements, _) = bytes.as_chunks();
                elements.iter().map(|x| from_bytes(*x) as f64).collect()
            })
        };
    }

    Some(match dtype {
        "float64" => decoder!(f64),
        "float32" => decoder!(f32),
        "int64" => decoder!(i64),
        "int32" => decoder!(i32),
        "int16" => decoder!(i16),
        "int8" => decoder!(i8),
        "uint64" => decoder!(u64),
        "uint32" => decoder!(u32),
        "uint16" => decoder!(u16),
        "uint8" | "bool" => decoder!(u8),
        _ => return None,
    })
}

/// A JSON object in the file: an item, or an object nested in it.
#[derive(Debug, Clone)]
pub(crate) struct Item {
    data: Map<String, Value>,
    little_endian: bool,
}

impl Item {
    /// Whether there is a value or an array with this name.
    pub(crate) fn contains(&self, name: &str) -> bool {
        self.data.contains_key(name) || self.data.contains_key(&format!("{name}."))
    }

    /// The JSON value with this name, if any. This does not find arrays stored as binary data.
    pub(crate) fn get(&self, name: &str) -> Option<&Value> {
        self.data.get(name)
    }

    /// The nested object with this name, if any.
    pub(crate) fn child(&self, name: &str) -> Option<Self> {
        let data = self.data.get(&format!("{name}."))?.as_object()?.clone();
        Some(Self {
            data,
            little_endian: self.little_endian,
        })
    }
}

/// A ULM file opened for reading.
#[derive(Debug)]
pub(crate) struct UlmReader {
    reader: BufReader<File>,
    file_size: u64,
    tag: String,
    /// Position of every item in the file.
    offsets: Vec<u64>,
}

impl UlmReader {
    pub(crate) fn open(path: &Path) -> FormatResult<Self> {
        let file = File::open(path)?;
        let file_size = file.metadata()?.len();
        let mut ulm = Self {
            reader: BufReader::new(file),
            file_size,
            tag: String::new(),
            offsets: Vec::new(),
        };

        let magic = ulm.read_bytes(0, 8)?;
        if !MAGIC.iter().any(|expected| magic == *expected) {
            return Err(error(
                "the file does not start with '- of Ulm' or 'AFFormat'",
            ));
        }
        ulm.tag = String::from_utf8_lossy(&ulm.read_bytes(8, 16)?)
            .trim_end()
            .to_string();

        // The version is not needed, as all of them are read in the same way.
        let n_items = ulm.read_int(32)?;
        let table = ulm.read_int(40)?;
        let table_size = n_items
            .checked_mul(8)
            .ok_or_else(|| error(format!("invalid number of items ({n_items})")))?;
        ulm.offsets = ulm
            .read_bytes(table, table_size)?
            .as_chunks()
            .0
            .iter()
            .map(|offset| u64::from_le_bytes(*offset))
            .collect();

        Ok(ulm)
    }

    /// The kind of data in this file, for example `ASE-Trajectory`.
    pub(crate) fn tag(&self) -> &str {
        &self.tag
    }

    /// Number of items in the file.
    pub(crate) fn len(&self) -> usize {
        self.offsets.len()
    }

    pub(crate) fn item(&mut self, index: usize) -> FormatResult<Item> {
        let offset = *self
            .offsets
            .get(index)
            .ok_or_else(|| error(format!("there is no item {index}")))?;
        let size = self.read_int(offset)?;
        // `read_int` checked that these 8 bytes are in the file, so this does not overflow.
        let json = String::from_utf8(self.read_bytes(offset + 8, size)?)
            .map_err(|e| error(format!("item {index} is not valid UTF-8: {e}")))?;
        let data: Map<String, Value> = serde_json::from_str(&escape_non_finite(&json))
            .map_err(|e| error(format!("item {index} is not a valid JSON object: {e}")))?;

        let little_endian = data
            .get("_little_endian")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        Ok(Item {
            data,
            little_endian,
        })
    }

    /// Read the numbers called `name` in `item`, stored as either binary data or JSON.
    ///
    /// Returns `None` if there is no such value, or if it is null.
    pub(crate) fn array(&mut self, item: &Item, name: &str) -> FormatResult<Option<Array>> {
        let Some(array) = item.data.get(&format!("{name}.")) else {
            return match item.get(name) {
                None | Some(Value::Null) => Ok(None),
                Some(value) => Array::from_json(value)
                    .map(Some)
                    .ok_or_else(|| error(format!("'{name}' is not a number or an array"))),
            };
        };

        let invalid = || error(format!("invalid array '{name}': {array}"));
        let [shape, dtype, offset] = array
            .get("ndarray")
            .and_then(Value::as_array)
            .ok_or_else(invalid)?
            .as_slice()
        else {
            return Err(invalid());
        };
        let shape = parse_shape(shape).ok_or_else(invalid)?;
        let offset = offset.as_u64().ok_or_else(invalid)?;
        let (element_size, decode) = dtype
            .as_str()
            .and_then(decoder)
            .ok_or_else(|| error(format!("unsupported data type {dtype} for '{name}'")))?;
        let size = element_count(&shape)
            .and_then(|count| count.checked_mul(element_size))
            .ok_or_else(invalid)?;

        let bytes = self.read_bytes(offset, size as u64)?;
        Ok(Some(Array {
            shape,
            values: decode(&bytes, item.little_endian),
        }))
    }

    fn read_int(&mut self, offset: u64) -> FormatResult<u64> {
        let bytes = self.read_bytes(offset, 8)?;
        let mut int = [0; 8];
        int.copy_from_slice(&bytes);
        // A negative number becomes too large to be a valid size or position.
        Ok(u64::from_le_bytes(int))
    }

    /// Read `size` bytes starting from `offset`.
    fn read_bytes(&mut self, offset: u64, size: u64) -> FormatResult<Vec<u8>> {
        // Check before allocating, since a corrupted size can be huge.
        if offset
            .checked_add(size)
            .is_none_or(|end| end > self.file_size)
        {
            return Err(error(format!(
                "expected {size} bytes at position {offset}, but the file has {} bytes",
                self.file_size
            )));
        }
        let size = usize::try_from(size).map_err(|e| error(e.to_string()))?;
        let mut bytes = vec![0; size];
        // A relative seek keeps the buffer when `offset` is inside of it.
        let current = self.reader.stream_position()?;
        self.reader
            .seek_relative(offset.cast_signed() - current.cast_signed())?;
        self.reader.read_exact(&mut bytes)?;
        Ok(bytes)
    }
}

/// Python writes non-finite floats as `NaN`, `Infinity` and `-Infinity`. Replace them with objects
/// that [`Array::from_json`] understands.
fn escape_non_finite(json: &str) -> Cow<'_, str> {
    const TOKENS: [&str; 3] = ["NaN", "Infinity", "-Infinity"];

    if !TOKENS.iter().any(|token| json.contains(token)) {
        return Cow::Borrowed(json);
    }

    let mut escaped = String::with_capacity(json.len());
    // Outside of strings there are no escaped quotes, so every quote starts or ends a string.
    let mut in_string = false;
    let mut rest = json;
    while let Some(c) = rest.chars().next() {
        let token = TOKENS.iter().find(|token| rest.starts_with(**token));
        let length = match token {
            Some(token) if !in_string => {
                escaped.push_str(&format!(r#"{{"{NON_FINITE_KEY}":"{token}"}}"#));
                rest = &rest[token.len()..];
                continue;
            }
            // keep the escaped character, which can be a quote
            _ if c == '\\' => 1 + rest[1..].chars().next().map_or(0, char::len_utf8),
            _ => c.len_utf8(),
        };
        if c == '"' {
            in_string = !in_string;
        }
        escaped.push_str(&rest[..length]);
        rest = &rest[length..];
    }
    Cow::Owned(escaped)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// Write a file with a single item.
    fn write_ulm(json: &str, binary: &[u8]) -> tempfile::NamedTempFile {
        let mut content = b"- of UlmTest            ".to_vec();
        let item = 56 + binary.len() as i64;
        for int in [3, 1, 48, item] {
            content.extend(i64::to_le_bytes(int));
        }
        content.extend(binary);
        content.extend(i64::to_le_bytes(json.len() as i64));
        content.extend(json.as_bytes());

        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(file.path(), content).unwrap();
        file
    }

    fn read_array(json: &str, binary: &[u8]) -> FormatResult<Option<Array>> {
        let file = write_ulm(json, binary);
        let mut ulm = UlmReader::open(file.path())?;
        assert_eq!(ulm.tag(), "Test");
        assert_eq!(ulm.len(), 1);
        let item = ulm.item(0)?;
        ulm.array(&item, "a")
    }

    #[test]
    fn data_types() {
        macro_rules! check {
            ($type:ident, $name:literal) => {
                for little_endian in [true, false] {
                    let values = [1 as $type, 100 as $type];
                    let binary = values.map(|x| {
                        if little_endian {
                            x.to_le_bytes()
                        } else {
                            x.to_be_bytes()
                        }
                    });
                    let json = json!({
                        "_little_endian": little_endian,
                        "a.": {"ndarray": [[2, 1], $name, 56]},
                    });
                    let array = read_array(&json.to_string(), &binary.concat());
                    assert_eq!(
                        array.unwrap().unwrap(),
                        Array {
                            shape: vec![2, 1],
                            values: vec![1.0, 100.0]
                        },
                        "{} with little_endian={little_endian}",
                        $name
                    );
                }
            };
        }
        check!(f64, "float64");
        check!(f32, "float32");
        check!(i64, "int64");
        check!(i32, "int32");
        check!(i16, "int16");
        check!(i8, "int8");
        check!(u64, "uint64");
        check!(u32, "uint32");
        check!(u16, "uint16");
        check!(u8, "uint8");
        check!(u8, "bool");
    }

    #[test]
    fn json_arrays() {
        let shape_and_values =
            |value: &Value| Array::from_json(value).map(|array| (array.shape, array.values));

        assert_eq!(shape_and_values(&json!(2)), Some((vec![], vec![2.0])));
        assert_eq!(shape_and_values(&json!([])), Some((vec![0], vec![])));
        assert_eq!(
            shape_and_values(&json!([[1, 2.5, true]])),
            Some((vec![1, 3], vec![1.0, 2.5, 1.0]))
        );
        assert_eq!(
            shape_and_values(&json!({"__ndarray__": [[2, 1], "int64", [1, 2]]})),
            Some((vec![2, 1], vec![1.0, 2.0]))
        );

        for invalid in [
            json!(null),
            json!("1"),
            json!([1, "2"]),
            json!([1, [2]]),
            json!([[1, 2], [3]]),
            json!({"b": 1}),
            json!({"__ndarray__": [[3], "int64", [1, 2]]}),
            json!({"__ndarray__": [[1], "complex128", [1, 2]]}),
        ] {
            assert_eq!(Array::from_json(&invalid), None, "{invalid}");
        }
    }

    #[test]
    fn non_finite_numbers() {
        let array = read_array(r#"{"a": [NaN, Infinity, -Infinity, -1.0]}"#, &[]);
        let values = array.unwrap().unwrap().values;
        assert!(values[0].is_nan());
        assert_eq!(values[1..], [f64::INFINITY, f64::NEG_INFINITY, -1.0]);

        let strings = r#"{"NaN": "\"NaN\\", "æ": "-Infinity \\\"NaN"}"#;
        assert_eq!(escape_non_finite(strings), strings);
        // not JSON, but it should not panic
        assert_eq!(escape_non_finite("\"NaN\\"), "\"NaN\\");
    }

    #[test]
    fn missing_arrays() {
        assert_eq!(read_array("{}", &[]).unwrap(), None);
        assert_eq!(read_array(r#"{"a": null}"#, &[]).unwrap(), None);
    }

    #[test]
    fn malformed_items() {
        for json in [
            "",
            "[]",
            r#"{"a": "#,
            r#"{"a": "text"}"#,
            r#"{"a.": 1}"#,
            r#"{"a.": {"b": 1}}"#,
            r#"{"a.": {"ndarray": [[1], "float64"]}}"#,
            r#"{"a.": {"ndarray": [[-1], "float64", 56]}}"#,
            r#"{"a.": {"ndarray": [[1], "float64", -56]}}"#,
            r#"{"a.": {"ndarray": [[1], "complex128", 56]}}"#,
            // larger than the file
            r#"{"a.": {"ndarray": [[1000], "float64", 56]}}"#,
            r#"{"a.": {"ndarray": [[1], "float64", 100000]}}"#,
            r#"{"a.": {"ndarray": [[1], "float64", 18446744073709551615]}}"#,
            r#"{"a.": {"ndarray": [[1152921504606846976], "float64", 56]}}"#,
            r#"{"a.": {"ndarray": [[4294967296, 4294967296], "float64", 56]}}"#,
        ] {
            assert!(read_array(json, &[]).is_err(), "{json}");
        }
    }

    #[test]
    fn malformed_header() {
        let file = write_ulm("{}", &[]);
        let content = std::fs::read(file.path()).unwrap();
        let open = |content: &[u8]| {
            std::fs::write(file.path(), content).unwrap();
            UlmReader::open(file.path()).and_then(|mut ulm| ulm.item(0))
        };
        assert!(open(&content).is_ok());

        // every truncated file
        for size in 0..content.len() {
            assert!(open(&content[..size]).is_err(), "{size} bytes");
        }

        // the magic, the number of items, and the positions of the table and of the item
        for position in [0, 32, 40, 48] {
            for value in [-1, i64::MAX, 1 << 40] {
                let mut content = content.clone();
                content[position..position + 8].copy_from_slice(&value.to_le_bytes());
                assert!(open(&content).is_err(), "{value} at {position}");
            }
        }
    }
}
