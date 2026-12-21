// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use crate::error::CError;
use nalgebra::Matrix3;
use std::ops::Index;

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Vec3D([f64; 3]);

impl From<[f64; 3]> for Vec3D {
    fn from(value: [f64; 3]) -> Self {
        Vec3D(value)
    }
}

impl AsRef<[f64; 3]> for Vec3D {
    fn as_ref(&self) -> &[f64; 3] {
        &self.0
    }
}

impl AsMut<[f64; 3]> for Vec3D {
    fn as_mut(&mut self) -> &mut [f64; 3] {
        &mut self.0
    }
}

impl Index<usize> for Vec3D {
    type Output = f64;
    fn index(&self, i: usize) -> &f64 {
        &self.0[i]
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Hash)]
pub enum CellShape {
    #[default]
    Orthorhombic,
    Triclinic,
    Infinite,
}

mod utils {
    use super::Vec3D;
    use nalgebra::Matrix3;

    /// Check if a value is approximately zero (within 1e-5)
    pub fn is_roughly_zero(x: f64) -> bool {
        x.abs() < 1e-5
    }

    /// Check if an angle is approximately 90 degrees (within 1e-3)
    pub fn is_roughly_90(value: f64) -> bool {
        (value - 90.0).abs() < 1e-3
    }

    /// Calculate the lengths of the cell vectors from the matrix
    pub fn calc_lengths_from_matrix(matrix: Matrix3<f64>) -> Vec3D {
        let v1 = matrix.row(0);
        let v2 = matrix.row(1);
        let v3 = matrix.row(2);

        Vec3D([v1.norm(), v2.norm(), v3.norm()])
    }

    /// Calculate the angles between cell vectors from the matrix
    pub fn calc_angles_from_matrix(matrix: Matrix3<f64>) -> Vec3D {
        let v1 = matrix.row(0);
        let v2 = matrix.row(1);
        let v3 = matrix.row(2);

        Vec3D([
            (v2.dot(&v3) / (v2.norm() * v3.norm())).acos().to_degrees(),
            (v1.dot(&v3) / (v1.norm() * v3.norm())).acos().to_degrees(),
            (v1.dot(&v2) / (v1.norm() * v2.norm())).acos().to_degrees(),
        ])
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
    pub fn is_orthorhombic(lengths: Vec3D, angles: Vec3D) -> bool {
        if is_infinite(lengths) {
            return false;
        }

        // we support cells with one or two lengths of 0 which results in NaN angles
        angles
            .as_ref()
            .iter()
            .all(|&angle| is_roughly_90(angle) || angle.is_nan())
    }

    /// Check if a cell is infinite (all lengths are zero)
    pub fn is_infinite(lengths: Vec3D) -> bool {
        lengths.as_ref().iter().all(|&x| is_roughly_zero(x))
    }

    /// Check if a matrix is diagonal (all off-diagonal elements are zero)
    pub fn is_diagonal(matrix: Matrix3<f64>) -> bool {
        matrix
            .iter()
            .enumerate()
            .filter(|(i, _)| i % 4 != 0) // Skip diagonal elements
            .all(|(_, &x)| is_roughly_zero(x))
    }
}

mod validation {
    use super::{CError, Vec3D, utils};

    /// Validate cell lengths
    ///
    /// # Errors
    ///
    /// Returns an error if:
    /// - Any length is NaN or infinite
    /// - Any length is negative
    pub fn check_lengths(lengths: Vec3D) -> Result<(), CError> {
        if let Some(&length) = lengths.as_ref().iter().find(|x| !x.is_finite()) {
            return Err(CError::GenericError(format!(
                "non-finite length found: {length}"
            )));
        }

        if let Some(&length) = lengths.as_ref().iter().find(|&&x| x < 0.0) {
            return Err(CError::GenericError(format!(
                "negative length found: {length}"
            )));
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
    pub fn check_angles(angles: Vec3D) -> Result<(), CError> {
        if let Some(&angle) = angles.as_ref().iter().find(|&&x| x < 0.0) {
            return Err(CError::GenericError(format!(
                "negative angle found: {angle}"
            )));
        }

        if let Some(&angle) = angles.as_ref().iter().find(|&&x| utils::is_roughly_zero(x)) {
            return Err(CError::GenericError(format!("zero angle found: {angle}")));
        }

        if let Some(&angle) = angles.as_ref().iter().find(|&&x| x >= 180.0) {
            return Err(CError::GenericError(format!("angle too large: {angle}")));
        }

        Ok(())
    }
}

mod matrix {
    use super::{CError, Matrix3, Vec3D, utils, validation};

    /// Create a cell matrix from lengths and angles
    ///
    /// # Errors
    ///
    /// Returns an error if the lengths or angles are invalid
    pub fn cell_matrix_from_lengths_angles(
        lengths: Vec3D,
        // TODO: probably this shouldn't be mut
        angles: Vec3D,
    ) -> Result<Matrix3<f64>, CError> {
        validation::check_lengths(lengths)?;
        validation::check_angles(angles)?;
        let mut angles = angles;

        // Normalize angles to 90 degrees if they're close enough
        if angles.as_ref().iter().all(|&x| utils::is_roughly_90(x)) {
            for x in angles.as_mut().iter_mut() {
                *x = 90.0;
            }
        }

        let mut cell_matrix = Matrix3::zeros();
        cell_matrix[(0, 0)] = lengths[0];

        let cos_gamma = utils::cos_degree(angles[2]);
        let sin_gamma = utils::sin_degree(angles[2]);
        cell_matrix[(1, 0)] = cos_gamma * lengths[1];
        cell_matrix[(1, 1)] = sin_gamma * lengths[1];

        let cos_beta = utils::cos_degree(angles[1]);
        let cos_alpha = utils::cos_degree(angles[0]);

        cell_matrix[(2, 0)] = cos_beta;
        cell_matrix[(2, 1)] = (cos_alpha - cos_beta * cos_gamma) / sin_gamma;
        let cz_squared = 1.0 - cell_matrix[(2, 0)].powi(2) - cell_matrix[(2, 1)].powi(2);
        if cz_squared <= 0.0 || !cz_squared.is_finite() {
            return Err(CError::GenericError(
                "unit cell angles do not define a valid triclinic cell".to_string(),
            ));
        }
        cell_matrix[(2, 2)] = cz_squared.sqrt();
        cell_matrix[(2, 0)] *= lengths[2];
        cell_matrix[(2, 1)] *= lengths[2];
        cell_matrix[(2, 2)] *= lengths[2];

        Ok(cell_matrix)
    }
}

#[derive(Clone, Debug)]
pub struct UnitCell {
    pub matrix: Matrix3<f64>,
    pub shape: CellShape,
    pub matrix_inv_transposed: Option<Matrix3<f64>>,
}

/// The default unit cell is the infinite cell from [`UnitCell::new`].
impl Default for UnitCell {
    fn default() -> Self {
        Self::new()
    }
}

impl PartialEq for UnitCell {
    fn eq(&self, other: &Self) -> bool {
        self.shape == other.shape && self.matrix == other.matrix
    }
}

impl Eq for UnitCell {}

impl UnitCell {
    #[must_use]
    pub fn new() -> Self {
        UnitCell::new_from_lengths(Vec3D([0.0, 0.0, 0.0]))
    }

    /// Create a unit cell with the given lengths and 90° angles.
    ///
    /// # Panics
    ///
    /// Panics if any length is negative, NaN or infinite.
    #[must_use]
    pub fn new_from_lengths(lengths: Vec3D) -> Self {
        UnitCell::new_from_lengths_angles(lengths, Vec3D([90.0, 90.0, 90.0])).unwrap()
    }

    /// # Errors
    ///
    /// Returns an error if:
    /// - Any length is NaN or infinite
    /// - Any length is negative
    /// - Any angle is negative
    /// - Any angle is zero
    /// - Any angle is 180 degrees or greater
    /// - The angles do not define a valid triclinic cell
    pub fn new_from_lengths_angles(lengths: Vec3D, angles: Vec3D) -> Result<Self, CError> {
        let matrix = matrix::cell_matrix_from_lengths_angles(lengths, angles)?;
        Self::new_from_matrix(matrix)
    }

    /// # Errors
    ///
    /// Will return `Err` if the input matrix contains NaN or infinite values
    ///
    /// Will return `Err` if the determinant of the input matrix < 0.0
    ///
    /// Will return `Err` if the input matrix [`CellShape::Orthorhombic`], but
    /// not diagonal
    pub fn new_from_matrix(matrix: Matrix3<f64>) -> Result<Self, CError> {
        if matrix.iter().any(|x| !x.is_finite()) {
            return Err(CError::GenericError(
                "a unit cell matrix can not contain non-finite values".to_string(),
            ));
        }

        let mut matrix = matrix;
        if matrix.determinant() < 0.0 {
            return Err(CError::GenericError(
                "invalid unit cell matrix with negative determinant".to_string(),
            ));
        }

        let lengths = utils::calc_lengths_from_matrix(matrix);
        let angles = utils::calc_angles_from_matrix(matrix);

        let is_diagonal_matrix = utils::is_diagonal(matrix);
        if !is_diagonal_matrix && utils::is_orthorhombic(lengths, angles) {
            return Err(CError::GenericError("orthorhombic cell must have their a vector along x axis, b vector along y axis and c vector along z axis".to_string()));
        }

        let shape = if is_diagonal_matrix {
            if matrix.diagonal().iter().all(|&x| utils::is_roughly_zero(x)) {
                matrix = Matrix3::zeros();
                CellShape::Infinite
            } else {
                CellShape::Orthorhombic
            }
        } else {
            CellShape::Triclinic
        };

        let matrix_inv_transposed = matrix.try_inverse().map(|m| m.transpose());

        Ok(UnitCell {
            matrix,
            shape,
            matrix_inv_transposed,
        })
    }

    #[must_use]
    pub fn lengths(&self) -> Vec3D {
        match self.shape {
            CellShape::Infinite => Vec3D([0.0, 0.0, 0.0]),
            CellShape::Orthorhombic => Vec3D([
                self.matrix[(0, 0)],
                self.matrix[(1, 1)],
                self.matrix[(2, 2)],
            ]),
            CellShape::Triclinic => utils::calc_lengths_from_matrix(self.matrix),
        }
    }

    #[must_use]
    pub fn angles(&self) -> Vec3D {
        match self.shape {
            CellShape::Infinite | CellShape::Orthorhombic => Vec3D([90.0, 90.0, 90.0]),
            CellShape::Triclinic => utils::calc_angles_from_matrix(self.matrix),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use assert_approx_eq::assert_approx_eq;
    use nalgebra::Matrix3;

    #[test]
    fn test_unit_cell_new() {
        let cell = UnitCell::new();
        assert_eq!(cell.matrix, Matrix3::zeros());
        assert_eq!(cell.shape, CellShape::Infinite);
        assert!(cell.matrix_inv_transposed.is_none());
    }

    #[test]
    fn test_unit_cell_default_is_new() {
        assert_eq!(UnitCell::default().shape, CellShape::Infinite);
    }

    #[test]
    fn test_unit_cell_from_lengths() {
        let lengths = [10.0, 20.0, 30.0];
        let cell = UnitCell::new_from_lengths(lengths.into());
        assert_approx_eq!(cell.matrix[(0, 0)], 10.0);
        assert_approx_eq!(cell.matrix[(1, 1)], 20.0);
        assert_approx_eq!(cell.matrix[(2, 2)], 30.0);
        assert_eq!(cell.shape, CellShape::Orthorhombic);
    }

    #[test]
    fn test_unit_cell_from_lengths_angles() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [90.0, 90.0, 90.0];
        let cell = UnitCell::new_from_lengths_angles(lengths.into(), angles.into()).unwrap();
        assert_approx_eq!(cell.matrix[(0, 0)], 10.0);
        assert_approx_eq!(cell.matrix[(1, 1)], 20.0);
        assert_approx_eq!(cell.matrix[(2, 2)], 30.0);
        assert_eq!(cell.shape, CellShape::Orthorhombic);
    }

    #[test]
    fn test_unit_cell_from_matrix() {
        let mut matrix = Matrix3::zeros();
        matrix[(0, 0)] = 10.0;
        matrix[(1, 1)] = 20.0;
        matrix[(2, 2)] = 30.0;
        let cell = UnitCell::new_from_matrix(matrix).unwrap();
        assert_eq!(cell.matrix, matrix);
        assert_eq!(cell.shape, CellShape::Orthorhombic);
    }

    #[test]
    fn test_unit_cell_lengths() {
        let cell = UnitCell::new_from_lengths([10.0, 20.0, 30.0].into());
        let expected = [10.0, 20.0, 30.0];
        for (t, e) in expected.iter().zip(cell.lengths().as_ref().iter()) {
            assert_approx_eq!(t, e);
        }
    }

    #[test]
    fn test_unit_cell_angles() {
        let cell = UnitCell::new_from_lengths([10.0, 20.0, 30.0].into());
        for i in 0..3 {
            assert_approx_eq!(cell.angles()[i], 90.0);
        }
    }

    #[test]
    fn test_unit_cell_equality() {
        let cell = UnitCell::new_from_lengths([10.0, 10.0, 10.0].into());
        assert_eq!(cell, UnitCell::new_from_lengths([10.0, 10.0, 10.0].into()));
        assert_ne!(cell, UnitCell::new_from_lengths([11.0, 10.0, 10.0].into()));

        assert_ne!(cell, UnitCell::new());
        assert_ne!(
            cell,
            UnitCell::new_from_lengths_angles(
                [10.0, 10.0, 10.0].into(),
                [120.0, 90.0, 90.0].into()
            )
            .unwrap()
        );

        let mut triclinic = UnitCell::new_from_lengths([10.0, 10.0, 10.0].into());
        triclinic.shape = CellShape::Triclinic;
        assert_ne!(cell, triclinic);
    }

    #[test]
    fn test_unit_cell_non_finite_lengths() {
        for (lengths, value) in [
            ([f64::NAN, 1.0, 1.0], "NaN"),
            ([1.0, f64::INFINITY, 1.0], "inf"),
            ([1.0, 1.0, f64::NEG_INFINITY], "-inf"),
        ] {
            let error =
                UnitCell::new_from_lengths_angles(lengths.into(), [90.0, 90.0, 90.0].into())
                    .unwrap_err();
            assert_eq!(
                error.to_string(),
                format!("generic error: non-finite length found: {value}")
            );
        }
    }

    #[test]
    fn test_unit_cell_invalid_angles() {
        let error = UnitCell::new_from_lengths_angles(
            [10.0, 10.0, 10.0].into(),
            [10.0, 10.0, 170.0].into(),
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "generic error: unit cell angles do not define a valid triclinic cell"
        );
    }

    #[test]
    fn test_unit_cell_non_finite_matrix() {
        for value in [f64::NAN, f64::INFINITY] {
            let matrix = Matrix3::new(value, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0);
            let error = UnitCell::new_from_matrix(matrix).unwrap_err();
            assert_eq!(
                error.to_string(),
                "generic error: a unit cell matrix can not contain non-finite values"
            );
        }
    }

    #[test]
    fn test_check_lengths_valid() {
        let lengths = [1.0, 2.0, 3.0];
        assert!(validation::check_lengths(lengths.into()).is_ok());
    }

    #[test]
    #[should_panic(expected = "negative length found: -1")]
    fn test_check_lengths_invalid_first_negative() {
        let lengths = [-1.0, 2.0, 3.0];
        validation::check_lengths(lengths.into()).unwrap();
    }

    #[test]
    fn test_check_angles_valid() {
        let angles = [90.0, 90.0, 90.0];
        assert!(validation::check_angles(angles.into()).is_ok());
    }

    #[test]
    fn test_check_angles_valid_non_orthogonal() {
        let angles = [60.0, 60.0, 60.0];
        assert!(validation::check_angles(angles.into()).is_ok());
    }

    #[test]
    #[should_panic(expected = "negative angle found: -90")]
    fn test_check_angles_invalid_negative() {
        let angles = [-90.0, 90.0, 90.0];
        validation::check_angles(angles.into()).unwrap();
    }

    #[test]
    #[should_panic(expected = "zero angle found: 0")]
    fn test_check_angles_invalid_zero() {
        let angles = [0.0, 90.0, 90.0];
        validation::check_angles(angles.into()).unwrap();
    }

    #[test]
    #[should_panic(expected = "angle too large: 180")]
    fn test_check_angles_invalid_180_and_greater() {
        let angles = [180.0, 90.0, 90.0];
        validation::check_angles(angles.into()).unwrap();
        let angles = [200.0, 90.0, 90.0];
        validation::check_angles(angles.into()).unwrap();
    }

    #[test]
    fn test_cell_matrix_from_lengths_angles_valid() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [90.0, 90.0, 90.0];
        let matrix =
            matrix::cell_matrix_from_lengths_angles(lengths.into(), angles.into()).unwrap();
        assert_approx_eq!(matrix[(0, 0)], 10.0);
        assert_approx_eq!(matrix[(1, 1)], 20.0);
        assert_approx_eq!(matrix[(2, 2)], 30.0);
    }

    #[test]
    fn test_cell_matrix_from_lengths_angles_triclinic() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [60.0, 60.0, 60.0];
        let matrix =
            matrix::cell_matrix_from_lengths_angles(lengths.into(), angles.into()).unwrap();
        assert!(!utils::is_diagonal(matrix));
    }

    #[test]
    fn test_is_orthorhombic() {
        let lengths = [10.0, 20.0, 30.0];
        let angles = [90.0, 90.0, 90.0];
        assert!(utils::is_orthorhombic(lengths.into(), angles.into()));
    }

    #[test]
    fn test_is_orthorhombic_with_nan() {
        let lengths = [10.0, 20.0, 0.0];
        let angles = [90.0, 90.0, f64::NAN];
        assert!(utils::is_orthorhombic(lengths.into(), angles.into()));
    }

    #[test]
    fn test_is_infinite() {
        let lengths = [0.0, 0.0, 0.0];
        assert!(utils::is_infinite(lengths.into()));
    }

    #[test]
    fn test_is_diagonal() {
        let mut matrix = Matrix3::zeros();
        matrix[(0, 0)] = 1.0;
        matrix[(1, 1)] = 2.0;
        matrix[(2, 2)] = 3.0;
        assert!(utils::is_diagonal(matrix));
    }

    #[test]
    fn test_is_not_diagonal() {
        let mut matrix = Matrix3::zeros();
        matrix[(0, 0)] = 1.0;
        matrix[(1, 1)] = 2.0;
        matrix[(2, 2)] = 3.0;
        matrix[(0, 1)] = 0.1;
        assert!(!utils::is_diagonal(matrix));
    }

    #[test]
    fn from_lengths_angles() {
        let expected = UnitCell::new_from_lengths_angles(
            [8.431_160_35, 14.505_106_13, 15.609_114_68].into(),
            [73.316_992_12, 85.702_005_82, 89.375_015_29].into(),
        )
        .unwrap();
        let mut true_cell = UnitCell::new();
        true_cell.matrix[(0, 0)] = 8.431_160_35;
        true_cell.matrix[(1, 0)] = 0.158_219_155_128;
        true_cell.matrix[(1, 1)] = 14.504_243_186_3;
        true_cell.matrix[(2, 0)] = 1.169_806_636_24;
        true_cell.matrix[(2, 1)] = 4.468_514_985_5;
        true_cell.matrix[(2, 2)] = 14.910_009_640_5;
        let diff = expected.matrix - true_cell.matrix;
        assert!((diff).iter().all(|&x| x.abs() < 1e-6), "diff: {diff}");
    }
}
