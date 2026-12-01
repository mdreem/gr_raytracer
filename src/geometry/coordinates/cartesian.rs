//! Cartesian coordinate chart.

use super::chart::{Chart, box_radius_bounds};
use nalgebra::Vector3;

#[derive(Copy, Clone, PartialEq, Debug)]
pub enum CartesianChart {
    Cartesian,
}

impl Chart for CartesianChart {
    fn tetrad_handedness_fallback(&self) -> f64 {
        -1.0
    }

    fn view_radius_bounds(&self, min: &Vector3<f64>, max: &Vector3<f64>) -> (f64, f64) {
        box_radius_bounds(min, max)
    }
}
