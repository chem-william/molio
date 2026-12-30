// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::error::{Error, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Hash)]
pub enum CellShape {
    #[default]
    Orthorhombic,
    Triclinic,
    Infinite,
}

/// The error for lengths, angles or a matrix that do not describe a unit cell.
fn invalid(message: impl Into<String>) -> Error {
    Error::InvalidUnitCell {
        message: message.into(),
    }
}

mod utils {
    /// Check if a value is approximately zero (within 1e-5)
    pub fn is_roughly_zero(x: f64) -> bool {
        x.abs() < 1e-5
    }

    /// Check if an angle is approximately 90 degrees (within 1e-3)
    pub fn is_roughly_90(value: f64) -> bool {
        (value - 90.0).abs() < 1e-3
    }

    fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    fn norm(vector: [f64; 3]) -> f64 {
        dot(vector, vector).sqrt()
    }

    /// Calculate the determinant of the matrix
    pub fn determinant(m: [[f64; 3]; 3]) -> f64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }

    /// Calculate the lengths of the cell vectors from the matrix
    pub fn calc_lengths_from_matrix(matrix: [[f64; 3]; 3]) -> [f64; 3] {
        matrix.map(norm)
    }

    /// Calculate the angles between cell vectors from the matrix
    pub fn calc_angles_from_matrix(matrix: [[f64; 3]; 3]) -> [f64; 3] {
        let [v1, v2, v3] = matrix;
        let angle = |a, b| {
            let norms = norm(a) * norm(b);
            if norms == 0.0 {
                // There is no angle with a vector of length zero. With 90
                // degrees, the lengths and angles give the same matrix again.
                return 90.0;
            }
            (dot(a, b) / norms).acos().to_degrees()
        };

        [angle(v2, v3), angle(v1, v3), angle(v1, v2)]
    }

    /// Calculate cosine of an angle in degrees
    pub fn cos_degree(theta: f64) -> f64 {
        theta.to_radians().cos()
    }

    /// Calculate sine of an angle in degrees
    pub fn sin_degree(theta: f64) -> f64 {
        theta.to_radians().sin()
    }

    /// Check if a cell is orthorhombic based on its lengths and angles
    pub fn is_orthorhombic(lengths: [f64; 3], angles: [f64; 3]) -> bool {
        if is_infinite(lengths) {
            return false;
        }

        // we support cells with one or two lengths of 0 which results in NaN angles
        angles
            .iter()
            .all(|&angle| is_roughly_90(angle) || angle.is_nan())
    }

    /// Check if a cell is infinite (all lengths are zero)
    pub fn is_infinite(lengths: [f64; 3]) -> bool {
        lengths.iter().all(|&x| is_roughly_zero(x))
    }

    /// Check if a matrix is diagonal (all off-diagonal elements are zero)
    pub fn is_diagonal(matrix: [[f64; 3]; 3]) -> bool {
        (0..3).all(|i| (0..3).all(|j| i == j || is_roughly_zero(matrix[i][j])))
    }
}

mod validation {
    use super::{Result, invalid, utils};

    /// Validate cell lengths
    ///
    /// # Errors
    ///
    /// Returns an error if:
    /// - Any length is NaN or infinite
    /// - Any length is negative
    pub fn check_lengths(lengths: [f64; 3]) -> Result<()> {
        if let Some(&length) = lengths.iter().find(|x| !x.is_finite()) {
            return Err(invalid(format!("non-finite length found: {length}")));
        }

        if let Some(&length) = lengths.iter().find(|&&x| x < 0.0) {
            return Err(invalid(format!("negative length found: {length}")));
        }

        Ok(())
    }

    /// Validate cell angles
    ///
    /// # Errors
    ///
    /// Returns an error if:
    /// - Any angle is negative
    /// - Any angle is zero
    /// - Any angle is 180 degrees or greater
    pub fn check_angles(angles: [f64; 3]) -> Result<()> {
        if let Some(&angle) = angles.iter().find(|&&x| x < 0.0) {
            return Err(invalid(format!("negative angle found: {angle}")));
        }

        if let Some(&angle) = angles.iter().find(|&&x| utils::is_roughly_zero(x)) {
            return Err(invalid(format!("zero angle found: {angle}")));
        }

        if let Some(&angle) = angles.iter().find(|&&x| x >= 180.0) {
            return Err(invalid(format!("angle too large: {angle}")));
        }

        Ok(())
    }
}

mod matrix {
    use super::{Result, invalid, utils, validation};

    /// Create a cell matrix from lengths and angles
    ///
    /// # Errors
    ///
    /// Returns an error if the lengths or angles are invalid
    pub fn cell_matrix_from_lengths_angles(
        lengths: [f64; 3],
        angles: [f64; 3],
    ) -> Result<[[f64; 3]; 3]> {
        validation::check_lengths(lengths)?;
        validation::check_angles(angles)?;
        let mut angles = angles;

        // Normalize angles to 90 degrees if they're close enough
        if angles.iter().all(|&x| utils::is_roughly_90(x)) {
            for x in angles.iter_mut() {
                *x = 90.0;
            }
        }

        let mut cell_matrix = [[0.0; 3]; 3];
        cell_matrix[0][0] = lengths[0];

        let cos_gamma = utils::cos_degree(angles[2]);
        let sin_gamma = utils::sin_degree(angles[2]);
        cell_matrix[1][0] = cos_gamma * lengths[1];
        cell_matrix[1][1] = sin_gamma * lengths[1];

        let cos_beta = utils::cos_degree(angles[1]);
        let cos_alpha = utils::cos_degree(angles[0]);

        cell_matrix[2][0] = cos_beta;
        cell_matrix[2][1] = (cos_alpha - cos_beta * cos_gamma) / sin_gamma;
        let cz_squared = 1.0 - cell_matrix[2][0].powi(2) - cell_matrix[2][1].powi(2);
        if cz_squared <= 0.0 || !cz_squared.is_finite() {
            return Err(invalid("the angles do not define a valid triclinic cell"));
        }
        cell_matrix[2][2] = cz_squared.sqrt();
        cell_matrix[2][0] *= lengths[2];
        cell_matrix[2][1] *= lengths[2];
        cell_matrix[2][2] *= lengths[2];

        Ok(cell_matrix)
    }
}

/// The unit cell of a system.
///
/// [`shape`](Self::shape) is computed from [`matrix`](Self::matrix) when
/// `UnitCell` is created, so the cell is immutable.
#[derive(Clone, Debug, PartialEq)]
pub struct UnitCell {
    matrix: [[f64; 3]; 3],
    shape: CellShape,
}

/// The default unit cell is the infinite cell from [`UnitCell::new`].
impl Default for UnitCell {
    fn default() -> Self {
        Self::new()
    }
}

// The constructors reject NaN, so every matrix is equal to itself.
impl Eq for UnitCell {}

impl UnitCell {
    /// Create an infinite unit cell.
    #[must_use]
    pub fn new() -> Self {
        UnitCell {
            matrix: [[0.0; 3]; 3],
            shape: CellShape::Infinite,
        }
    }

    /// Create a unit cell with the given lengths and 90° angles.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidUnitCell`] if any length is negative, NaN or
    /// infinite.
    pub fn from_lengths(lengths: [f64; 3]) -> Result<Self> {
        UnitCell::from_lengths_angles(lengths, [90.0, 90.0, 90.0])
    }

    /// # Errors
    ///
    /// Returns [`Error::InvalidUnitCell`] if:
    /// - Any length is NaN or infinite
    /// - Any length is negative
    /// - Any angle is negative
    /// - Any angle is zero
    /// - Any angle is 180 degrees or greater
    /// - The angles do not define a valid triclinic cell
    pub fn from_lengths_angles(lengths: [f64; 3], angles: [f64; 3]) -> Result<Self> {
        let matrix = matrix::cell_matrix_from_lengths_angles(lengths, angles)?;
        Self::from_matrix(matrix)
    }

    /// # Errors
    ///
    /// Returns [`Error::InvalidUnitCell`] if:
    /// - The matrix contains NaN or infinite values
    /// - The determinant of the matrix is negative
    /// - The matrix is [`CellShape::Orthorhombic`], but not diagonal
    pub fn from_matrix(matrix: [[f64; 3]; 3]) -> Result<Self> {
        if matrix.as_flattened().iter().any(|x| !x.is_finite()) {
            return Err(invalid("the matrix can not contain non-finite values"));
        }

        let mut matrix = matrix;
        if utils::determinant(matrix) < 0.0 {
            return Err(invalid("the matrix has a negative determinant"));
        }

        let lengths = utils::calc_lengths_from_matrix(matrix);
        let angles = utils::calc_angles_from_matrix(matrix);

        let is_diagonal_matrix = utils::is_diagonal(matrix);
        if !is_diagonal_matrix && utils::is_orthorhombic(lengths, angles) {
            return Err(invalid(
                "orthorhombic cell must have their a vector along x axis, b vector along y axis and c vector along z axis",
            ));
        }

        let shape = if is_diagonal_matrix {
            if (0..3).all(|i| utils::is_roughly_zero(matrix[i][i])) {
                matrix = [[0.0; 3]; 3];
                CellShape::Infinite
            } else {
                CellShape::Orthorhombic
            }
        } else {
            CellShape::Triclinic
        };

        Ok(UnitCell { matrix, shape })
    }

    /// The cell matrix. Its rows are the cell vectors a, b and c.
    ///
    /// The matrix of an infinite cell is all zeros.
    #[must_use]
    pub fn matrix(&self) -> [[f64; 3]; 3] {
        self.matrix
    }

    /// The shape of the cell, computed from its [matrix](Self::matrix) on
    /// construction.
    #[must_use]
    pub fn shape(&self) -> CellShape {
        self.shape
    }

    #[must_use]
    pub fn lengths(&self) -> [f64; 3] {
        match self.shape {
            CellShape::Infinite => [0.0, 0.0, 0.0],
            CellShape::Orthorhombic => [self.matrix[0][0], self.matrix[1][1], self.matrix[2][2]],
            CellShape::Triclinic => utils::calc_lengths_from_matrix(self.matrix),
        }
    }

    #[must_use]
    pub fn angles(&self) -> [f64; 3] {
        match self.shape {
            CellShape::Infinite | CellShape::Orthorhombic => [90.0, 90.0, 90.0],
            CellShape::Triclinic => utils::calc_angles_from_matrix(self.matrix),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use assert_approx_eq::assert_approx_eq;

    #[test]
    fn test_unit_cell_new() {
        let cell = UnitCell::new();
        assert_eq!(cell.matrix(), [[0.0; 3]; 3]);
        assert_eq!(cell.shape(), CellShape::Infinite);
    }

    #[test]
    fn test_unit_cell_default_is_new() {
        assert_eq!(UnitCell::default().shape(), CellShape::Infinite);
    }

    #[test]
    fn test_unit_cell_from_lengths() {
        let lengths = [10.0, 20.0, 30.0];
        let cell = UnitCell::from_lengths(lengths).unwrap();
        assert_approx_eq!(cell.matrix()[0][0], 10.0);
        assert_approx_eq!(cell.matrix()[1][1], 20.0);
        assert_approx_eq!(cell.matrix()[2][2], 30.0);
        assert_eq!(cell.shape(), CellShape::Orthorhombic);
    }

    #[test]
    fn test_unit_cell_from_lengths_angles() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [90.0, 90.0, 90.0];
        let cell = UnitCell::from_lengths_angles(lengths, angles).unwrap();
        assert_approx_eq!(cell.matrix()[0][0], 10.0);
        assert_approx_eq!(cell.matrix()[1][1], 20.0);
        assert_approx_eq!(cell.matrix()[2][2], 30.0);
        assert_eq!(cell.shape(), CellShape::Orthorhombic);
    }

    #[test]
    fn test_unit_cell_from_matrix() {
        let mut matrix = [[0.0; 3]; 3];
        matrix[0][0] = 10.0;
        matrix[1][1] = 20.0;
        matrix[2][2] = 30.0;
        let cell = UnitCell::from_matrix(matrix).unwrap();
        assert_eq!(cell.matrix(), matrix);
        assert_eq!(cell.shape(), CellShape::Orthorhombic);
    }

    #[test]
    fn test_unit_cell_lengths() {
        let cell = UnitCell::from_lengths([10.0, 20.0, 30.0]).unwrap();
        let expected = [10.0, 20.0, 30.0];
        for (t, e) in expected.iter().zip(cell.lengths().iter()) {
            assert_approx_eq!(t, e);
        }
    }

    #[test]
    fn test_unit_cell_angles() {
        let cell = UnitCell::from_lengths([10.0, 20.0, 30.0]).unwrap();
        for i in 0..3 {
            assert_approx_eq!(cell.angles()[i], 90.0);
        }
    }

    #[test]
    fn test_unit_cell_equality() {
        let cell = UnitCell::from_lengths([10.0, 10.0, 10.0]).unwrap();
        assert_eq!(cell, UnitCell::from_lengths([10.0, 10.0, 10.0]).unwrap());
        assert_ne!(cell, UnitCell::from_lengths([11.0, 10.0, 10.0]).unwrap());

        assert_ne!(cell, UnitCell::new());
        assert_ne!(
            cell,
            UnitCell::from_lengths_angles([10.0, 10.0, 10.0], [120.0, 90.0, 90.0]).unwrap()
        );
    }

    #[test]
    fn angles_with_a_vector_of_length_zero() {
        // periodic in two dimensions only
        let cell = UnitCell::from_lengths_angles([2.5, 2.5, 0.0], [70.0, 80.0, 120.0]).unwrap();
        assert_eq!(cell.shape(), CellShape::Triclinic);
        assert_eq!(cell.lengths()[2], 0.0);
        let angles = cell.angles();
        assert_eq!(angles[..2], [90.0, 90.0]);
        assert_approx_eq!(angles[2], 120.0);

        let same = UnitCell::from_lengths_angles(cell.lengths(), angles).unwrap();
        for (same, value) in same
            .matrix()
            .iter()
            .flatten()
            .zip(cell.matrix().as_flattened())
        {
            assert_approx_eq!(same, value);
        }
    }

    #[test]
    fn test_unit_cell_non_finite_lengths() {
        for (lengths, value) in [
            ([f64::NAN, 1.0, 1.0], "NaN"),
            ([1.0, f64::INFINITY, 1.0], "inf"),
            ([1.0, 1.0, f64::NEG_INFINITY], "-inf"),
        ] {
            let error = UnitCell::from_lengths(lengths).unwrap_err();
            assert_eq!(
                error.to_string(),
                format!("invalid unit cell: non-finite length found: {value}")
            );
        }
    }

    #[test]
    fn test_unit_cell_invalid_angles() {
        let error =
            UnitCell::from_lengths_angles([10.0, 10.0, 10.0], [10.0, 10.0, 170.0]).unwrap_err();
        assert_eq!(
            error.to_string(),
            "invalid unit cell: the angles do not define a valid triclinic cell"
        );
    }

    #[test]
    fn test_unit_cell_non_finite_matrix() {
        for value in [f64::NAN, f64::INFINITY] {
            let matrix = [[value, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]];
            let error = UnitCell::from_matrix(matrix).unwrap_err();
            assert_eq!(
                error.to_string(),
                "invalid unit cell: the matrix can not contain non-finite values"
            );
        }
    }

    #[test]
    fn test_check_lengths_valid() {
        let lengths = [1.0, 2.0, 3.0];
        assert!(validation::check_lengths(lengths).is_ok());
    }

    #[test]
    #[should_panic(expected = "negative length found: -1")]
    fn test_check_lengths_invalid_first_negative() {
        let lengths = [-1.0, 2.0, 3.0];
        validation::check_lengths(lengths).unwrap();
    }

    #[test]
    fn test_check_angles_valid() {
        let angles = [90.0, 90.0, 90.0];
        assert!(validation::check_angles(angles).is_ok());
    }

    #[test]
    fn test_check_angles_valid_non_orthogonal() {
        let angles = [60.0, 60.0, 60.0];
        assert!(validation::check_angles(angles).is_ok());
    }

    #[test]
    #[should_panic(expected = "negative angle found: -90")]
    fn test_check_angles_invalid_negative() {
        let angles = [-90.0, 90.0, 90.0];
        validation::check_angles(angles).unwrap();
    }

    #[test]
    #[should_panic(expected = "zero angle found: 0")]
    fn test_check_angles_invalid_zero() {
        let angles = [0.0, 90.0, 90.0];
        validation::check_angles(angles).unwrap();
    }

    #[test]
    #[should_panic(expected = "angle too large: 180")]
    fn test_check_angles_invalid_180_and_greater() {
        let angles = [180.0, 90.0, 90.0];
        validation::check_angles(angles).unwrap();
        let angles = [200.0, 90.0, 90.0];
        validation::check_angles(angles).unwrap();
    }

    #[test]
    fn test_cell_matrix_from_lengths_angles_valid() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [90.0, 90.0, 90.0];
        let matrix = matrix::cell_matrix_from_lengths_angles(lengths, angles).unwrap();
        assert_approx_eq!(matrix[0][0], 10.0);
        assert_approx_eq!(matrix[1][1], 20.0);
        assert_approx_eq!(matrix[2][2], 30.0);
    }

    #[test]
    fn test_cell_matrix_from_lengths_angles_triclinic() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [60.0, 60.0, 60.0];
        let matrix = matrix::cell_matrix_from_lengths_angles(lengths, angles).unwrap();
        assert!(!utils::is_diagonal(matrix));
    }

    #[test]
    fn test_is_orthorhombic() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [90.0, 90.0, 90.0];
        assert!(utils::is_orthorhombic(lengths, angles));
    }

    #[test]
    fn test_is_orthorhombic_with_nan() {
        let lengths = [10.0, 20.0, 0.0];
        let angles = [90.0, 90.0, f64::NAN];
        assert!(utils::is_orthorhombic(lengths, angles));
    }

    #[test]
    fn test_is_infinite() {
        let lengths = [0.0, 0.0, 0.0];
        assert!(utils::is_infinite(lengths));
    }

    #[test]
    fn test_is_diagonal() {
        let mut matrix = [[0.0; 3]; 3];
        matrix[0][0] = 1.0;
        matrix[1][1] = 2.0;
        matrix[2][2] = 3.0;
        assert!(utils::is_diagonal(matrix));
    }

    #[test]
    fn test_is_not_diagonal() {
        let mut matrix = [[0.0; 3]; 3];
        matrix[0][0] = 1.0;
        matrix[1][1] = 2.0;
        matrix[2][2] = 3.0;
        matrix[0][1] = 0.1;
        assert!(!utils::is_diagonal(matrix));
    }

    #[test]
    fn from_lengths_angles() {
        let expected = UnitCell::from_lengths_angles(
            [8.431_160_35, 14.505_106_13, 15.609_114_68],
            [73.316_992_12, 85.702_005_82, 89.375_015_29],
        )
        .unwrap();
        let true_matrix = [
            [8.431_160_35, 0.0, 0.0],
            [0.158_219_155_128, 14.504_243_186_3, 0.0],
            [1.169_806_636_24, 4.468_514_985_5, 14.910_009_640_5],
        ];
        let matrix = expected.matrix();
        for (value, true_value) in matrix.as_flattened().iter().zip(true_matrix.as_flattened()) {
            assert_approx_eq!(value, true_value, 1e-6);
        }
    }
}
