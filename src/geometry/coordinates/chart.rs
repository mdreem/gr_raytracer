//! Chart identity and the capabilities required by a renderable geometry.

use super::conversion::{CartesianConvertible, SphericalConvertible};
use crate::geometry::atlases::Atlas;
use nalgebra::Vector3;
use std::fmt::Debug;

pub trait Chart: Copy + PartialEq + Debug + Send + Sync + 'static {
    // TODO: Align all tetrads on one handedness convention (the (phi, theta, r) tetrads are
    // left-handed, the Kerr-Schild Gram-Schmidt one right-handed), then delete this and
    // `spatial_handedness` in camera.rs.
    /// Handedness of the spatial tetrad that geometries build in this chart; the camera
    /// falls back to it where the Cartesian triple product degenerates.
    fn tetrad_handedness_fallback(&self) -> f64;
    /// Index of the coordinate that is an azimuth, periodic with period 2 pi, if the chart has
    /// one. Coordinates of the same event may then differ by multiples of 2 pi.
    fn azimuth_index(&self) -> Option<usize> {
        None
    }
    /// Index of the polar angle theta, measured from the axis the azimuth turns about, if the
    /// chart has one. Near theta = 0 or pi the chart degenerates.
    fn polar_angle_index(&self) -> Option<usize> {
        None
    }
    /// Bounds on the distance from the origin of the Cartesian view of every point whose
    /// spatial coordinates in this chart lie in the box [`min`, `max`]: a cheap test of whether
    /// a curve inside the box can come near an object, without leaving the chart. The default
    /// knows nothing.
    fn view_radius_bounds(&self, _min: &Vector3<f64>, _max: &Vector3<f64>) -> RadiusRange {
        RadiusRange::UNKNOWN
    }
}

/// A range [`near`, `far`] of distances from the origin of the Cartesian view.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RadiusRange {
    pub near: f64,
    pub far: f64,
}

impl RadiusRange {
    /// Every distance, [0, inf).
    pub const UNKNOWN: RadiusRange = RadiusRange {
        near: 0.0,
        far: f64::INFINITY,
    };

    pub fn new(near: f64, far: f64) -> RadiusRange {
        debug_assert!(
            0.0 <= near && near <= far,
            "radius range [{near}, {far}] must have 0 <= near <= far"
        );
        RadiusRange { near, far }
    }

    /// Smallest and largest distance from the origin of the points of the box [`min`, `max`].
    pub fn of_box(min: &Vector3<f64>, max: &Vector3<f64>) -> RadiusRange {
        let near = Vector3::from_fn(|i, _| min[i].max(-max[i]).max(0.0));
        let far = Vector3::from_fn(|i, _| min[i].abs().max(max[i].abs()));
        RadiusRange::new(near.norm(), far.norm())
    }

    /// The range of 1 / d for the distances d in this range, as under the inversion
    /// u -> u / |u|².
    pub fn inverted(self) -> RadiusRange {
        RadiusRange::new(1.0 / self.far, 1.0 / self.near)
    }

    /// The range widened by the fraction `slack` of each end, so that rounding cannot make
    /// overlapping ranges look disjoint.
    pub fn widened(self, slack: f64) -> RadiusRange {
        RadiusRange::new(
            (self.near * (1.0 - slack)).max(0.0),
            self.far * (1.0 + slack),
        )
    }

    /// Whether no distance lies in both ranges.
    pub fn is_disjoint_from(&self, other: &RadiusRange) -> bool {
        self.far < other.near || other.far < self.near
    }
}

/// Everything the renderer requires of a geometry's chart. Implemented automatically for every
/// chart that meets the bounds; generic code going through `dyn Geometry<Chart = C>` needs
/// `C: GeometryChart`, since the compiler does not infer the bounds of `HasChart::Chart` there.
pub trait GeometryChart: Chart + Atlas + CartesianConvertible + SphericalConvertible {}

impl<T: Chart + Atlas + CartesianConvertible + SphericalConvertible> GeometryChart for T {}

#[cfg(test)]
mod tests {
    use super::{Chart, RadiusRange};
    use crate::geometry::atlases::kerr::KerrChart;
    use crate::geometry::atlases::spherical::SphericalChart;
    use crate::geometry::atlases::stereographic::StereographicChart;
    use crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData;
    use crate::geometry::coordinates::cartesian::CartesianChart;
    use crate::geometry::coordinates::conversion::CartesianConvertible;
    use crate::geometry::coordinates::kerr_schild::KerrSchildData;
    use crate::geometry::coordinates::spherical::RotatedSpherical;
    use crate::geometry::point::Point;
    use nalgebra::Vector3;

    /// Every point of random boxes maps into the view within the chart's radius bounds.
    fn check<C: Chart + CartesianConvertible>(chart: C, centre: Vector3<f64>, size: Vector3<f64>) {
        let mut seed = 0x9e3779b97f4a7c15_u64;
        let mut uniform = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..200 {
            let a = centre + Vector3::from_fn(|i, _| (uniform() - 0.5) * size[i]);
            let b = centre + Vector3::from_fn(|i, _| (uniform() - 0.5) * size[i]);
            let (min, max) = (a.inf(&b), a.sup(&b));
            let RadiusRange { near, far } = chart.view_radius_bounds(&min, &max);
            for _ in 0..20 {
                let p = Vector3::from_fn(|i, _| min[i] + uniform() * (max[i] - min[i]));
                let v = C::point_to_cartesian(&Point::new(0.0, p[0], p[1], p[2], chart)).vector;
                let r = Vector3::new(v[1], v[2], v[3]).norm();
                assert!(
                    near * (1.0 - 1e-12) <= r && r <= far * (1.0 + 1e-12),
                    "{chart:?} {p}: {near} <= {r} <= {far}"
                );
            }
        }
    }

    #[test]
    fn radius_ranges_are_disjoint_only_with_a_gap_between_them() {
        let mesh = RadiusRange::new(5.0, 7.0);
        assert!(RadiusRange::new(1.0, 4.9).is_disjoint_from(&mesh));
        assert!(RadiusRange::new(7.1, 9.0).is_disjoint_from(&mesh));
        assert!(mesh.is_disjoint_from(&RadiusRange::new(7.1, 9.0)));
        for overlapping in [(1.0, 5.0), (6.0, 6.5), (4.0, 8.0), (7.0, 9.0)] {
            let range = RadiusRange::new(overlapping.0, overlapping.1);
            assert!(!range.is_disjoint_from(&mesh) && !mesh.is_disjoint_from(&range));
        }
        assert!(!RadiusRange::UNKNOWN.is_disjoint_from(&mesh));
        // Slack closes a gap smaller than it.
        assert!(
            !RadiusRange::new(7.05, 9.0)
                .widened(1e-2)
                .is_disjoint_from(&mesh)
        );
        assert_eq!(
            RadiusRange::new(0.0, 2.0).widened(0.5),
            RadiusRange::new(0.0, 3.0)
        );
        assert_eq!(
            RadiusRange::new(0.5, 4.0).inverted(),
            RadiusRange::new(0.25, 2.0)
        );
        assert_eq!(
            RadiusRange::new(0.0, 4.0).inverted(),
            RadiusRange::new(0.25, f64::INFINITY)
        );
    }

    #[test]
    fn view_radius_bounds_contain_the_view_radius_of_the_box() {
        check(
            CartesianChart::Cartesian,
            Vector3::zeros(),
            Vector3::repeat(8.0),
        );
        check(
            CartesianChart::Cartesian,
            Vector3::new(5.0, -3.0, 1.0),
            Vector3::repeat(2.0),
        );
        for rotation in [0.0, 90.0] {
            let chart = SphericalChart::Rotated(RotatedSpherical { rotation });
            check(
                chart,
                Vector3::new(8.0, 1.5, 0.5),
                Vector3::new(10.0, 3.0, 12.0),
            );
        }
        let (a, r_s) = (0.45, 1.0);
        check(
            KerrChart::BoyerLindquist(BoyerLindquistData { a, r_s }),
            Vector3::new(5.0, 1.5, 0.0),
            Vector3::new(8.0, 3.0, 12.0),
        );
        check(
            KerrChart::KerrSchild(KerrSchildData { a, r_s }),
            Vector3::new(1.0, 2.0, -1.0),
            Vector3::repeat(6.0),
        );
        check(
            StereographicChart::WithNorthPole,
            Vector3::new(0.3, 0.0, -0.2),
            Vector3::repeat(1.5),
        );
        check(
            StereographicChart::WithSouthPole,
            Vector3::new(0.3, 0.2, 0.4),
            Vector3::repeat(1.0),
        );
    }
}
