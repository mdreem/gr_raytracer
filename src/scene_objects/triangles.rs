// Not yet configurable from a scene file.
#![allow(dead_code)]

use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::texture::UVCoordinates;
use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection};
use nalgebra::Vector3;

/// Slack on the barycentric bounds, so that a ray through an edge shared by two triangles hits at
/// least one of them despite rounding.
const BARYCENTRIC_TOLERANCE: f64 = 1e-12;

/// A triangle defined as the coordinate-flat simplex spanned by its vertices in its home chart.
/// Rays are transitioned into the home chart before intersecting, so every ray sees the same
/// surface, whatever chart it is integrated in.
pub struct Triangle<C: GeometryChart> {
    vertices: [Vector3<f64>; 3],
    home_chart: C,
}

impl<C: GeometryChart> Triangle<C> {
    /// All vertices must be given in the same chart, which becomes the triangle's home chart.
    /// Their time coordinates are ignored: the triangle is static in its home chart.
    pub fn new(v1: Point<C>, v2: Point<C>, v3: Point<C>) -> Triangle<C> {
        assert!(
            v1.chart == v2.chart && v1.chart == v3.chart,
            "triangle vertices must share one chart"
        );
        let spatial = |p: Point<C>| Vector3::new(p[1], p[2], p[3]);
        Self {
            vertices: [spatial(v1), spatial(v2), spatial(v3)],
            home_chart: v1.chart,
        }
    }
}

/// Barycentric hit of a line with a triangle: the point is
/// `origin + t * direction = (1 - u - v) a + u b + v c`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LineHit {
    pub t: f64,
    pub u: f64,
    pub v: f64,
}

/// Möller-Trumbore intersection of the line `origin + t * direction` (any t) with the triangle
/// (a, b, c). Two-sided: both orientations of the triangle are hit. Returns `None` if the line
/// misses the triangle or runs parallel to its plane.
/// https://en.wikipedia.org/wiki/M%C3%B6ller%E2%80%93Trumbore_intersection_algorithm
pub(crate) fn moller_trumbore(
    origin: &Vector3<f64>,
    direction: &Vector3<f64>,
    [a, b, c]: &[Vector3<f64>; 3],
) -> Option<LineHit> {
    let edge1 = b - a;
    let edge2 = c - a;

    let ray_cross_e2 = direction.cross(&edge2);
    let det = edge1.dot(&ray_cross_e2);
    // det is the triple product of direction, edge1 and edge2; compare it relative to their
    // lengths, so the parallel test does not depend on the scale of the scene.
    if det.abs() <= 1e-12 * direction.norm() * edge1.norm() * edge2.norm() {
        return None;
    }

    let inv_det = 1.0 / det;
    let s = origin - a;
    let u = inv_det * s.dot(&ray_cross_e2);
    if !(-BARYCENTRIC_TOLERANCE..=1.0 + BARYCENTRIC_TOLERANCE).contains(&u) {
        return None;
    }

    let s_cross_e1 = s.cross(&edge1);
    let v = inv_det * direction.dot(&s_cross_e1);
    if v < -BARYCENTRIC_TOLERANCE || u + v > 1.0 + BARYCENTRIC_TOLERANCE {
        return None;
    }

    let t = inv_det * edge2.dot(&s_cross_e1);
    Some(LineHit { t, u, v })
}

/// Hits at the start of a segment count, hits at its end are left to the next segment, so that a
/// crossing exactly at a step is not counted twice.
fn within_segment(t: f64) -> bool {
    (0.0..1.0).contains(&t)
}

impl<C: GeometryChart> Hittable<C> for Triangle<C> {
    fn intersects(
        &self,
        y_start: &Step<C>,
        y_end: &Step<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<CartesianChart>> {
        let start = y_start
            .x
            .chart
            .transition_point(&y_start.x, self.home_chart);
        let end = y_end.x.chart.transition_point(&y_end.x, self.home_chart);
        let origin = Vector3::new(start[1], start[2], start[3]);
        let direction = Vector3::new(end[1], end[2], end[3]) - origin;

        let hit = moller_trumbore(&origin, &direction, &self.vertices)?;
        if !within_segment(hit.t) {
            return None;
        }

        let [a, b, c] = &self.vertices;
        let point = (1.0 - hit.u - hit.v) * a + hit.u * b + hit.v * c;
        let time = start[0] + hit.t * (end[0] - start[0]);
        let point = Point::new(time, point[0], point[1], point[2], self.home_chart);
        Some(Intersection {
            uv: UVCoordinates { u: hit.u, v: hit.v },
            intersection_point: point.to_cartesian(),
            t: hit.t,
        })
    }

    fn color_at_uv(
        &self,
        _color_computation_data: &ColorComputationData<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Result<Radiance, RaytracerError> {
        todo!()
    }

    fn energy_of_emitter(
        &self,
        _geometry: &dyn Geometry<Chart = C>,
        _step: &Step<C>,
    ) -> Result<f64, RaytracerError> {
        todo!()
    }

    fn temperature_of_emitter(
        &self,
        _point: &Point<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Result<f64, RaytracerError> {
        todo!()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use approx::assert_abs_diff_eq;

    /// Right triangle in the plane z = 5 with legs of length 2 along x and y.
    fn triangle() -> Triangle<CartesianChart> {
        Triangle::new(
            Point::new_cartesian(0.0, 0.0, 0.0, 5.0),
            Point::new_cartesian(0.0, 2.0, 0.0, 5.0),
            Point::new_cartesian(0.0, 0.0, 2.0, 5.0),
        )
    }

    /// Straight flat-space step from `from` to `to`, with the matching momentum.
    fn segment(
        from: (f64, f64, f64),
        to: (f64, f64, f64),
    ) -> (Step<CartesianChart>, Step<CartesianChart>) {
        let start = Point::new_cartesian(0.0, from.0, from.1, from.2);
        let end = Point::new_cartesian(1.0, to.0, to.1, to.2);
        let d = end.vector - start.vector;
        (
            Step {
                x: start,
                p: FourVector::new(d[0], d[1], d[2], d[3], start),
                t: 0.0,
                step: 0,
            },
            Step {
                x: end,
                p: FourVector::new(d[0], d[1], d[2], d[3], end),
                t: 1.0,
                step: 1,
            },
        )
    }

    fn hit(from: (f64, f64, f64), to: (f64, f64, f64)) -> Option<Intersection<CartesianChart>> {
        let (start, end) = segment(from, to);
        triangle().intersects(&start, &end, &EuclideanSpace::new())
    }

    #[test]
    fn front_hit_is_exact() {
        let hit = hit((0.5, 0.5, 0.0), (0.5, 0.5, 10.0)).expect("must hit the front face");
        assert_abs_diff_eq!(hit.t, 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.u, 0.25, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.v, 0.25, epsilon = 1e-15);
        let point = hit.intersection_point;
        assert_abs_diff_eq!(point.vector[1], 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(point.vector[2], 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(point.vector[3], 5.0, epsilon = 1e-15);
        // The time coordinate is interpolated along the step like the position.
        assert_abs_diff_eq!(point.vector[0], 0.5, epsilon = 1e-15);
    }

    #[test]
    fn back_face_is_hit_too() {
        let hit = hit((1.0, 0.5, 9.0), (1.0, 0.5, 1.0)).expect("triangles are two-sided");
        assert_abs_diff_eq!(hit.t, 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.u, 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.v, 0.25, epsilon = 1e-15);
    }

    #[test]
    fn oblique_hit_is_exact() {
        // From (0, 0, 2) towards (1.2, 0.6, 8): z = 5 at t = 1/2, (x, y) = (0.6, 0.3).
        let hit = hit((0.0, 0.0, 2.0), (1.2, 0.6, 8.0)).expect("must hit");
        assert_abs_diff_eq!(hit.t, 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.u, 0.3, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.v, 0.15, epsilon = 1e-15);
    }

    #[test]
    fn edges_and_vertices_are_hit() {
        // On edge a-b (v = 0), on edge a-c (u = 0), on the hypotenuse (u + v = 1), at a vertex.
        for (x, y, u, v) in [
            (1.0, 0.0, 0.5, 0.0),
            (0.0, 1.5, 0.0, 0.75),
            (1.0, 1.0, 0.5, 0.5),
            (2.0, 0.0, 1.0, 0.0),
        ] {
            let hit = hit((x, y, 0.0), (x, y, 10.0)).expect("edges belong to the triangle");
            assert_abs_diff_eq!(hit.uv.u, u, epsilon = 1e-15);
            assert_abs_diff_eq!(hit.uv.v, v, epsilon = 1e-15);
        }
    }

    #[test]
    fn misses_outside_the_edges() {
        for (x, y) in [(1.01, 1.0), (-0.01, 1.0), (1.0, -0.01), (3.0, 3.0)] {
            assert!(hit((x, y, 0.0), (x, y, 10.0)).is_none(), "({x}, {y})");
        }
    }

    #[test]
    fn misses_when_the_plane_is_outside_the_segment() {
        // The line crosses the triangle, the step does not reach it (or has already passed it).
        assert!(hit((0.5, 0.5, 0.0), (0.5, 0.5, 4.9)).is_none());
        assert!(hit((0.5, 0.5, 5.1), (0.5, 0.5, 10.0)).is_none());
        // Half-open: a crossing exactly at the end of a step belongs to the next one.
        assert!(hit((0.5, 0.5, 0.0), (0.5, 0.5, 5.0)).is_none());
        assert!(hit((0.5, 0.5, 5.0), (0.5, 0.5, 10.0)).is_some());
    }

    #[test]
    fn parallel_segments_miss() {
        // Parallel above the plane, and inside the plane itself.
        assert!(hit((-1.0, 0.5, 6.0), (3.0, 0.5, 6.0)).is_none());
        assert!(hit((-1.0, 0.5, 5.0), (3.0, 0.5, 5.0)).is_none());
    }

    #[test]
    fn moller_trumbore_does_not_depend_on_the_vertex_order() {
        let vertices = triangle().vertices;
        let origin = Vector3::new(0.3, 0.7, -1.0);
        let direction = Vector3::new(0.1, -0.2, 3.0);
        let reference = moller_trumbore(&origin, &direction, &vertices).unwrap();
        let [a, b, c] = vertices;
        let reversed = moller_trumbore(&origin, &direction, &[a, c, b]).unwrap();
        assert_abs_diff_eq!(reference.t, reversed.t, epsilon = 1e-15);
        assert_abs_diff_eq!(reference.u, reversed.v, epsilon = 1e-15);
        assert_abs_diff_eq!(reference.v, reversed.u, epsilon = 1e-15);
    }
}
