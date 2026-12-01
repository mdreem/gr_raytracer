//! The cubic Hermite curve through two points with given derivatives: how intersections
//! follow the ray between two integrator steps, and the tests' dense output.

use std::ops::{Add, Mul, Sub};

/// Coefficients c0..c3 of the cubic q(s) = c0 + c1 s + c2 s² + c3 s³ with q(0) = `q0`,
/// q(1) = `q1`, q'(0) = `m0` and q'(1) = `m1`, derivatives by s in [0, 1].
pub fn hermite_coefficients<T>(q0: T, q1: T, m0: T, m1: T) -> [T; 4]
where
    T: Clone + Add<Output = T> + Sub<Output = T> + Mul<f64, Output = T>,
{
    let c2 = (q1.clone() - q0.clone()) * 3.0 - m0.clone() * 2.0 - m1.clone();
    let c3 = (q0.clone() - q1) * 2.0 + m0.clone() + m1;
    [q0, m0, c2, c3]
}

#[cfg(test)]
mod tests {
    use super::hermite_coefficients;

    #[test]
    fn the_cubic_meets_its_ends_and_their_derivatives() {
        let (q0, q1, m0, m1) = (1.5, -0.25, 2.0, -3.0);
        let [c0, c1, c2, c3] = hermite_coefficients(q0, q1, m0, m1);
        assert_eq!(c0, q0);
        assert_eq!(c1, m0);
        assert!((c0 + c1 + c2 + c3 - q1).abs() < 1e-15);
        assert!((c1 + 2.0 * c2 + 3.0 * c3 - m1).abs() < 1e-15);
    }
}
