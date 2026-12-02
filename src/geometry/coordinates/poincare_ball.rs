//! The Cartesian view of the Poincare ball: the ball coordinates themselves.

use crate::geometry::atlases::poincare_ball::PoincareBallChart;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::conversion::{CartesianConvertible, SphericalConvertible};
use crate::geometry::four_vector::FourVector;
use crate::geometry::point::Point;
use crate::geometry::spherical_coordinates_helper::cartesian_to_spherical;
use nalgebra::Vector3;

/// The Cartesian view is the ball, in units in which its boundary, the sphere at infinity, is the
/// unit sphere: the point at distance d from the origin in direction n is at tanh(d / 2R) n.
impl CartesianConvertible for PoincareBallChart {
    fn point_to_cartesian(point: &Point<Self>) -> Point<CartesianChart> {
        Point::new_cartesian(point[0], point[1], point[2], point[3])
    }

    fn point_from_cartesian(chart: Self, point: &Point<CartesianChart>) -> Point<Self> {
        Point::new(point[0], point[1], point[2], point[3], chart)
    }

    fn vector_to_cartesian(vector: &FourVector<Self>) -> FourVector<CartesianChart> {
        FourVector::new(
            vector[0],
            vector[1],
            vector[2],
            vector[3],
            Self::point_to_cartesian(&vector.at),
        )
    }
}

impl SphericalConvertible for PoincareBallChart {
    fn point_as_spherical(point: &Point<Self>) -> Vector3<f64> {
        let v = cartesian_to_spherical(&point.to_cartesian());
        Vector3::new(v[1], v[2], v[3])
    }

    /// The square of the distance from the origin, in units of the curvature radius,
    /// 2 artanh |u|: rays escape towards the sphere at infinity once it exceeds the integrator's
    /// maximal radius.
    fn radial_distance_spatial_part_squared(point: &Point<Self>) -> f64 {
        let u = Vector3::new(point[1], point[2], point[3]).norm();
        (2.0 * u.min(1.0).atanh()).powi(2)
    }
}
