//! The Poincare ball, the single chart of hyperbolic space.

use super::Atlas;
use crate::geometry::coordinates::chart::Chart;
use crate::geometry::four_vector::FourVector;
use crate::geometry::point::Point;

/// Coordinates u in the open unit ball, in which hyperbolic space of curvature radius R has the
/// conformally flat metric R^2 Omega^2 |du|^2 with Omega = 2 / (1 - |u|^2). It covers all of
/// space, so the atlas has no other chart.
#[derive(Copy, Clone, PartialEq, Debug)]
pub enum PoincareBallChart {
    Ball,
}

impl Chart for PoincareBallChart {
    /// The tetrad is the normalised coordinate frame, like that of the north stereographic chart.
    fn tetrad_handedness_fallback(&self) -> f64 {
        1.0
    }
}

impl Atlas for PoincareBallChart {
    fn best_chart(&self, position: &Point<Self>) -> Self {
        position.chart
    }

    fn transition_point(&self, position: &Point<Self>, _to: Self) -> Point<Self> {
        *position
    }

    fn transition_four_vector(&self, vector: &FourVector<Self>, _to: Self) -> FourVector<Self> {
        *vector
    }
}
