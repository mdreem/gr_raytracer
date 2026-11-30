use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::geometry::spherical_coordinates_helper::azimuth_near;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::texture::{TextureMapHandle, UVCoordinates};
use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};
use nalgebra::{Vector3, Vector4};

/// Slack on the barycentric bounds, so that a ray through an edge shared by two triangles hits at
/// least one of them despite rounding.
const BARYCENTRIC_TOLERANCE: f64 = 1e-12;

/// A triangle defined as the coordinate-flat simplex spanned by its vertices in its home chart.
/// Rays are transitioned into the home chart before intersecting, so every ray sees the same
/// surface, whatever chart it is integrated in.
///
/// Between two steps the ray follows the cubic Hermite curve through both ends (see `Segment`),
/// not the straight chord, so the hit is fourth order in the step size in any chart. Inserting the
/// curve into the triangle's plane n . (q(s) - a) = 0 gives a cubic in s; its smallest root in
/// [0, 1) within the triangle is the hit.
///
/// In charts with an azimuth, keep triangles away from the chart's poles: the atlas' best chart at
/// the triangle has them near its equator. Coordinate-flat triangles in polar charts are patches
/// of curved surfaces, so keep them small compared with r there.
pub struct Triangle<C: GeometryChart> {
    /// Spatial coordinates in the home chart, the azimuth (if any) within pi of the first vertex.
    vertices: [Vector3<f64>; 3],
    home_chart: C,
    /// edge1 x edge2: normal of the triangle's plane in coordinate space.
    normal: Vector3<f64>,
    /// Azimuth of the centroid, for charts with an azimuth.
    centroid_azimuth: Option<f64>,
    /// Texture coordinates of the vertices, interpolated barycentrically.
    uvs: [[f64; 2]; 3],
    texture_mapper: TextureMapHandle,
    /// The triangle is a static emitter of constant temperature, like `Sphere`.
    temperature: f64,
}

impl<C: GeometryChart> Triangle<C> {
    /// All vertices must be given in the same chart, which becomes the triangle's home chart.
    /// Their time coordinates are ignored: the triangle is static in its home chart. The texture
    /// coordinates default to (0, 0), (1, 0) and (0, 1), so uv are the barycentric coordinates.
    pub fn new(
        [v1, v2, v3]: [Point<C>; 3],
        texture_mapper: TextureMapHandle,
        temperature: f64,
    ) -> Result<Triangle<C>, String> {
        if v1.chart != v2.chart || v1.chart != v3.chart {
            return Err("triangle vertices must share one chart".to_string());
        }
        let home_chart = v1.chart;
        let mut vertices = [v1, v2, v3].map(|p| Vector3::new(p[1], p[2], p[3]));
        // Vertices straddling the azimuth's branch cut would span the whole circle in
        // coordinates; take the short way round instead.
        let centroid_azimuth = home_chart.azimuth_index().map(|index| {
            let i = index - 1;
            let reference = vertices[0][i];
            for vertex in &mut vertices[1..] {
                vertex[i] = azimuth_near(vertex[i], reference);
            }
            vertices.iter().map(|v| v[i]).sum::<f64>() / 3.0
        });
        let [a, b, c] = &vertices;
        let normal = (b - a).cross(&(c - a));
        if !(normal.norm() > 0.0 && normal.iter().all(|n| n.is_finite())) {
            return Err(format!(
                "triangle vertices {vertices:?} in {home_chart:?} must span a triangle"
            ));
        }
        Ok(Self {
            vertices,
            home_chart,
            normal,
            centroid_azimuth,
            uvs: [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
            texture_mapper,
            temperature,
        })
    }

    /// Texture coordinates of the three vertices.
    pub fn with_uvs(mut self, uvs: [[f64; 2]; 3]) -> Self {
        self.uvs = uvs;
        self
    }

    pub fn home_chart(&self) -> C {
        self.home_chart
    }

    /// Texture coordinates at barycentric coordinates (u, v).
    fn uv_at(&self, u: f64, v: f64) -> UVCoordinates {
        let [a, b, c] = &self.uvs;
        let w = 1.0 - u - v;
        UVCoordinates {
            u: w * a[0] + u * b[0] + v * c[0],
            v: w * a[1] + u * b[1] + v * c[1],
        }
    }

    /// Barycentric coordinates (u, v) of `p`, projected onto the triangle's plane: the point is
    /// (1 - u - v) a + u b + v c.
    fn barycentric(&self, p: &Vector3<f64>) -> (f64, f64) {
        let [a, b, c] = &self.vertices;
        let (edge1, edge2, w) = (b - a, c - a, p - a);
        let (d11, d12, d22) = (edge1.dot(&edge1), edge1.dot(&edge2), edge2.dot(&edge2));
        let (dw1, dw2) = (w.dot(&edge1), w.dot(&edge2));
        let denominator = d11 * d22 - d12 * d12;
        (
            (d22 * dw1 - d12 * dw2) / denominator,
            (d11 * dw2 - d12 * dw1) / denominator,
        )
    }
}

fn inside(u: f64, v: f64) -> bool {
    u >= -BARYCENTRIC_TOLERANCE
        && v >= -BARYCENTRIC_TOLERANCE
        && u + v <= 1.0 + BARYCENTRIC_TOLERANCE
}

/// Real roots of c0 + c1 s + c2 s^2 + c3 s^3 in [0, 1), ascending. Splits [0, 1] at the turning
/// points, so every piece is monotone and holds at most one root, then refines each bracketed
/// root to machine precision. A root of even multiplicity (the curve touching the plane without
/// crossing it) is found only if it is hit exactly.
pub(crate) fn cubic_roots_in_unit_interval([c0, c1, c2, c3]: [f64; 4]) -> Vec<f64> {
    let f = |s: f64| c0 + s * (c1 + s * (c2 + s * c3));
    let df = |s: f64| c1 + s * (2.0 * c2 + s * 3.0 * c3);

    let mut breaks = vec![0.0, 1.0];
    // Turning points: roots of 3 c3 s^2 + 2 c2 s + c1, solved without cancellation
    // (https://people.csail.mit.edu/bkph/articles/Quadratics.pdf). The quadratic may degenerate;
    // the non-finite roots that produces are skipped.
    let (a, b, c) = (3.0 * c3, 2.0 * c2, c1);
    let discriminant = b * b - 4.0 * a * c;
    if discriminant >= 0.0 {
        let q = -0.5 * (b + discriminant.sqrt().copysign(b));
        for turning_point in [q / a, c / q] {
            if turning_point.is_finite() && turning_point > 0.0 && turning_point < 1.0 {
                breaks.push(turning_point);
            }
        }
    }
    breaks.sort_by(f64::total_cmp);

    let mut roots = Vec::new();
    for window in breaks.windows(2) {
        let (lo, hi) = (window[0], window[1]);
        let (f_lo, f_hi) = (f(lo), f(hi));
        if f_lo == 0.0 {
            if roots.last() != Some(&lo) {
                roots.push(lo);
            }
        } else if f_hi != 0.0 && (f_lo < 0.0) != (f_hi < 0.0) {
            roots.push(bracketed_root(&f, &df, lo, hi, f_lo));
        }
    }
    roots
}

/// The root of `f` in (lo, hi), where f changes sign: Newton steps, falling back to bisection
/// whenever Newton would leave the bracket.
fn bracketed_root(
    f: &dyn Fn(f64) -> f64,
    df: &dyn Fn(f64) -> f64,
    mut lo: f64,
    mut hi: f64,
    f_lo: f64,
) -> f64 {
    let lo_negative = f_lo < 0.0;
    let mut s = 0.5 * (lo + hi);
    for _ in 0..100 {
        let value = f(s);
        if value == 0.0 {
            return s;
        }
        if (value < 0.0) == lo_negative {
            lo = s;
        } else {
            hi = s;
        }
        let newton = s - value / df(s);
        let next = if newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
        if next == s || hi - lo <= f64::EPSILON * hi {
            return next;
        }
        s = next;
    }
    s
}

/// Barycentric hit of a line with a triangle: the point is
/// `origin + t * direction = (1 - u - v) a + u b + v c`.
#[cfg(test)]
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
///
/// This intersects the straight chord between two steps. Triangles intersect the Hermite curve
/// instead, which reduces to the chord for straight segments; the chord remains as the reference
/// for tests.
#[cfg(test)]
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

impl<C: GeometryChart> Hittable<C> for Triangle<C> {
    fn intersects(
        &self,
        segment: &Segment<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>> {
        let mut segment = segment.in_chart(self.home_chart);
        if let Some(phi) = self.centroid_azimuth {
            segment = segment.with_azimuth_near(phi);
        }

        let spatial = |v: &Vector4<f64>| Vector3::new(v[1], v[2], v[3]);
        let [c0, c1, c2, c3] = segment.hermite_coefficients();
        let (c1, c2, c3) = (spatial(&c1), spatial(&c2), spatial(&c3));
        let n = &self.normal;
        let plane = [
            n.dot(&(spatial(&c0) - self.vertices[0])),
            n.dot(&c1),
            n.dot(&c2),
            n.dot(&c3),
        ];
        // A segment running within a plane parallel to the triangle never crosses it.
        let along = c1.norm() + c2.norm() + c3.norm();
        if plane[1].abs() + plane[2].abs() + plane[3].abs() <= 1e-12 * n.norm() * along {
            return None;
        }

        for s in cubic_roots_in_unit_interval(plane) {
            let q = segment.position(s);
            let (u, v) = self.barycentric(&spatial(&q.vector));
            if inside(u, v) {
                let [a, b, c] = &self.vertices;
                let point = (1.0 - u - v) * a + u * b + v * c;
                return Some(Intersection {
                    uv: self.uv_at(u, v),
                    intersection_point: Point::new(
                        q[0],
                        point[0],
                        point[1],
                        point[2],
                        self.home_chart,
                    ),
                    s,
                });
            }
        }
        None
    }

    fn color_at_uv(
        &self,
        color_computation_data: &ColorComputationData<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Result<Radiance, RaytracerError> {
        self.texture_mapper
            .color_at_uv(
                &color_computation_data.uv,
                &color_computation_data.temperature_data,
            )
            .map(Radiance::from_straight)
    }

    /// Energy of the photon as seen by a static observer at the hit, as for `Sphere`.
    fn energy_of_emitter(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        step: &Step<C>,
    ) -> Result<f64, RaytracerError> {
        let position = step.x;
        let velocity = geometry.get_stationary_velocity_at(&position);
        Ok(geometry.inner_product(&position, &velocity, &step.p))
    }

    fn temperature_of_emitter(
        &self,
        _point: &Point<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Result<f64, RaytracerError> {
        Ok(self.temperature)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::coordinates::cartesian::CartesianChart;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::rendering::light::color::Color;
    use crate::rendering::texture::CheckerMapper;
    use approx::assert_abs_diff_eq;
    use std::f64::consts::PI;
    use std::sync::Arc;

    /// Right triangle in the plane z = 5 with legs of length 2 along x and y.
    fn checker() -> TextureMapHandle {
        Arc::new(CheckerMapper::new(
            0.0,
            4.0,
            4.0,
            Color::new(200, 50, 50, 255),
            Color::new(50, 50, 200, 255),
        ))
    }

    fn triangle_with_vertices<C: GeometryChart>(vertices: [Point<C>; 3]) -> Triangle<C> {
        Triangle::new(vertices, checker(), 3000.0).unwrap()
    }

    fn triangle() -> Triangle<CartesianChart> {
        triangle_with_vertices([
            Point::new_cartesian(0.0, 0.0, 0.0, 5.0),
            Point::new_cartesian(0.0, 2.0, 0.0, 5.0),
            Point::new_cartesian(0.0, 0.0, 2.0, 5.0),
        ])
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
        let geometry = EuclideanSpace::new();
        triangle().intersects(&Segment::new(&start, &end, &geometry), &geometry)
    }

    #[test]
    fn front_hit_is_exact() {
        let hit = hit((0.5, 0.5, 0.0), (0.5, 0.5, 10.0)).expect("must hit the front face");
        assert_abs_diff_eq!(hit.s, 0.5, epsilon = 1e-15);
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
        assert_abs_diff_eq!(hit.s, 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.u, 0.5, epsilon = 1e-15);
        assert_abs_diff_eq!(hit.uv.v, 0.25, epsilon = 1e-15);
    }

    #[test]
    fn oblique_hit_is_exact() {
        // From (0, 0, 2) towards (1.2, 0.6, 8): z = 5 at t = 1/2, (x, y) = (0.6, 0.3).
        let hit = hit((0.0, 0.0, 2.0), (1.2, 0.6, 8.0)).expect("must hit");
        assert_abs_diff_eq!(hit.s, 0.5, epsilon = 1e-15);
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

    #[test]
    fn hermite_cubic_and_chord_agree_in_flat_space() {
        let geometry = EuclideanSpace::new();
        let triangle = triangle();
        for (from, to) in [
            ((0.1, 0.2, -1.0), (0.9, 1.1, 7.0)),
            ((1.9, 0.05, 9.0), (-0.3, 0.1, 2.0)),
            ((0.4, 0.4, 4.0), (0.6, 0.3, 5.5)),
        ] {
            let (start, end) = segment(from, to);
            let cubic = triangle
                .intersects(&Segment::new(&start, &end, &geometry), &geometry)
                .expect("must hit");
            let origin = start.x.vector.fixed_rows::<3>(1).into_owned();
            let direction = end.x.vector.fixed_rows::<3>(1) - origin;
            let chord = moller_trumbore(&origin, &direction, &triangle.vertices).unwrap();
            assert_abs_diff_eq!(cubic.s, chord.t, epsilon = 1e-14);
            assert_abs_diff_eq!(cubic.uv.u, chord.u, epsilon = 1e-14);
            assert_abs_diff_eq!(cubic.uv.v, chord.v, epsilon = 1e-14);
            assert_abs_diff_eq!(cubic.intersection_point.vector[3], 5.0, epsilon = 1e-14);
        }
    }

    #[test]
    fn cubic_roots_are_found_in_order_and_to_machine_precision() {
        // (s - 0.2)(s - 0.5)(s - 0.9) = s^3 - 1.6 s^2 + 0.73 s - 0.09
        let roots = cubic_roots_in_unit_interval([-0.09, 0.73, -1.6, 1.0]);
        assert_eq!(roots.len(), 3);
        for (root, expected) in roots.iter().zip([0.2, 0.5, 0.9]) {
            assert_abs_diff_eq!(*root, expected, epsilon = 1e-15);
        }
        // A nearly straight segment: tiny curvature terms must not cost accuracy.
        // The root is 0.3 - 0.09e-13 + 0.027e-14 to first order.
        let roots = cubic_roots_in_unit_interval([-0.3, 1.0, 1e-13, -1e-14]);
        assert_eq!(roots.len(), 1);
        assert_abs_diff_eq!(roots[0], 0.3 - 8.73e-15, epsilon = 1e-16);
        // Roots outside [0, 1), and none at all.
        assert!(cubic_roots_in_unit_interval([-2.0, 2.0, 0.0, 0.0]).is_empty());
        assert!(cubic_roots_in_unit_interval([1.0, 0.0, 1.0, 0.0]).is_empty());
        assert_eq!(
            cubic_roots_in_unit_interval([0.0, 1.0, 0.0, 0.0]),
            vec![0.0]
        );
    }

    #[test]
    fn texture_coordinates_are_interpolated_from_the_vertices() {
        let geometry = EuclideanSpace::new();
        let triangle = triangle().with_uvs([[0.2, 0.4], [1.0, 0.4], [0.2, 0.9]]);
        let (start, end) = segment((0.5, 0.5, 0.0), (0.5, 0.5, 10.0));
        let hit = triangle
            .intersects(&Segment::new(&start, &end, &geometry), &geometry)
            .unwrap();
        // Barycentric (u, v) = (1/4, 1/4).
        assert_abs_diff_eq!(
            hit.uv.u,
            0.5 * 0.2 + 0.25 * 1.0 + 0.25 * 0.2,
            epsilon = 1e-15
        );
        assert_abs_diff_eq!(
            hit.uv.v,
            0.5 * 0.4 + 0.25 * 0.4 + 0.25 * 0.9,
            epsilon = 1e-15
        );
    }

    #[test]
    fn degenerate_triangles_are_rejected() {
        let p = |x: f64| Point::new_cartesian(0.0, x, 2.0 * x, 1.0);
        assert!(Triangle::new([p(0.0), p(1.0), p(3.0)], checker(), 0.0).is_err());
    }

    /// A triangle is a static emitter of constant temperature, exactly like a sphere.
    #[test]
    fn triangles_emit_like_spheres() {
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::scene_objects::sphere::Sphere;
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let x = Point::new_spherical(0.0, 7.0, 1.2, 0.4);
        let step = Step {
            x,
            p: FourVector::new(1.3, -0.4, 0.02, 0.05, x),
            t: 0.0,
            step: 0,
        };
        let vertices = [(7.0, 1.1, 0.3), (7.5, 1.3, 0.4), (6.5, 1.2, 0.5)]
            .map(|(r, theta, phi)| Point::new_spherical(0.0, r, theta, phi));
        let triangle = Triangle::new(vertices, checker(), 4200.0).unwrap();
        let sphere = Sphere::new(
            1.0,
            checker(),
            Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
            4200.0,
        );
        assert_eq!(
            triangle.energy_of_emitter(&geometry, &step).unwrap(),
            Hittable::energy_of_emitter(&sphere, &geometry, &step).unwrap()
        );
        assert_eq!(
            triangle.temperature_of_emitter(&x, &geometry).unwrap(),
            4200.0
        );
    }

    /// `Objects` takes the hit nearest along the segment, here a triangle in front of a sphere,
    /// and colours it from the triangle's texture.
    #[test]
    fn objects_colour_the_nearest_hit_from_the_triangle_texture() {
        use crate::rendering::light::redshift::RayFrequencyData;
        use crate::rendering::texture::TemperatureData;
        use crate::scene_objects::objects::Objects;
        use crate::scene_objects::sphere::Sphere;
        let geometry = EuclideanSpace::new();
        let (start, end) = segment((0.6, 0.3, 0.0), (0.6, 0.3, 10.0));
        let frequency = RayFrequencyData {
            observer_energy: 1.0,
            p_t: 1.0,
            p_phi: 0.0,
        };
        let sphere = || {
            Box::new(Sphere::new(
                1.0,
                Arc::new(CheckerMapper::new(
                    0.0,
                    1.0,
                    1.0,
                    Color::new(0, 255, 0, 255),
                    Color::new(0, 255, 0, 255),
                )),
                Point::new_cartesian(0.0, 0.5, 0.5, 7.0),
                0.0,
            ))
        };
        // Barycentric (0.3, 0.15): checker cell (1, 0) of 4 x 4, the second colour.
        let texture = checker();
        let expected = Radiance::from_straight(
            texture
                .color_at_uv(
                    &UVCoordinates { u: 0.3, v: 0.15 },
                    &TemperatureData {
                        temperature: 3000.0,
                        redshift: 1.0,
                    },
                )
                .unwrap(),
        );
        for triangle_first in [true, false] {
            let mut objects = Objects::new(&geometry);
            if triangle_first {
                objects.add_object(Box::new(triangle()));
                objects.add_object(sphere());
            } else {
                objects.add_object(sphere());
                objects.add_object(Box::new(triangle()));
            }
            let radiance = objects
                .intersects(&start, &end, &frequency, &[])
                .unwrap()
                .expect("must hit");
            assert_eq!(radiance.as_vector(), expected.as_vector());
        }
    }

    mod curved {
        use super::*;
        use crate::geometry::atlases::Atlas;
        use crate::geometry::atlases::kerr::KerrChart;
        use crate::geometry::atlases::spherical::SphericalChart;
        use crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData;
        use crate::geometry::coordinates::conversion::CartesianConvertible;
        use crate::geometry::coordinates::spherical::RotatedSpherical;
        use crate::geometry::spacetimes::euclidean_spherical::EuclideanSpaceSpherical;
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::geometry::spacetimes::kerr_bl::KerrBL;
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use crate::rendering::ray::{IntegratedRay, Ray};

        fn rotated(rotation: f64) -> SphericalChart {
            SphericalChart::Rotated(RotatedSpherical { rotation })
        }

        fn cartesian<C: GeometryChart>(coordinates: &Vector3<f64>, chart: C) -> Vector3<f64> {
            Point::new(0.0, coordinates[0], coordinates[1], coordinates[2], chart)
                .get_spatial_vector_cartesian()
        }

        /// A photon from `position` towards `direction` (both in the Cartesian view, the direction
        /// as seen by the geometry's tetrad there), integrated tightly with dense output: the true
        /// geodesic.
        fn true_geodesic<G: Geometry>(
            geometry: &G,
            chart: G::Chart,
            position: [f64; 3],
            direction: [f64; 3],
        ) -> IntegratedRay<G::Chart> {
            let position = G::Chart::point_from_cartesian(
                chart,
                &Point::new_cartesian(0.0, position[0], position[1], position[2]),
            );
            let tetrad = geometry.get_tetrad_at(&position);
            let spatial = |e: &FourVector<G::Chart>| e.to_cartesian().get_spatial_vector();
            let frame = nalgebra::Matrix3::from_columns(&[
                spatial(&tetrad.x),
                spatial(&tetrad.y),
                spatial(&tetrad.z),
            ]);
            let n = (frame.try_inverse().unwrap() * Vector3::from(direction)).normalize();
            let momentum = tetrad.t + n[0] * tetrad.x + n[1] * tetrad.y + n[2] * tetrad.z;
            assert!(
                geometry
                    .inner_product(&position, &momentum, &momentum)
                    .abs()
                    < 1e-12
            );
            let integrator = Integrator::new(
                geometry,
                IntegrationConfiguration::new(20000, 40.0, 0.01, 1e-12),
            );
            let (ray, _) = integrator
                .integrate_with_dense_output(&Ray::new(0, 0, position, momentum))
                .unwrap();
            ray
        }

        /// Steps (i, j) of the ray spanning about `length` of Cartesian arc length, starting
        /// after `offset`: a long step built from exact ends.
        fn long_step<C: GeometryChart>(
            ray: &IntegratedRay<C>,
            offset: f64,
            length: f64,
        ) -> (usize, usize) {
            let mut arc = 0.0;
            let mut i = None;
            for k in 1..ray.len() {
                arc += (ray[k].x.get_spatial_vector_cartesian()
                    - ray[k - 1].x.get_spatial_vector_cartesian())
                .norm();
                match i {
                    None if arc >= offset => i = Some((k, arc)),
                    Some((i, start)) if arc - start >= length => return (i, k),
                    _ => {}
                }
            }
            panic!("ray too short");
        }

        /// Coordinate-flat triangle in `home` with vertices around the ray's position halfway
        /// through steps i..j, given in the Cartesian view: edges of about `size`, oblique to the
        /// ray, the crossing off the centroid.
        fn triangle_across<C: GeometryChart>(
            ray: &IntegratedRay<C>,
            (i, j): (usize, usize),
            home: impl Fn(&Point<C>) -> C,
            size: f64,
        ) -> Triangle<C> {
            let k = (i + j) / 2;
            let p = ray[k].x.get_spatial_vector_cartesian();
            let w = (ray[k + 1].x.get_spatial_vector_cartesian() - p).normalize();
            let e1 = w.cross(&Vector3::new(0.3, 0.5, 0.8)).normalize();
            let e2 = w.cross(&e1);
            let e1 = (e1 + 0.3 * w).normalize();
            let chart = home(&ray[k].x);
            let vertex = |a: f64, b: f64| {
                let v = p + size * (a * e1 + b * e2);
                C::point_from_cartesian(chart, &Point::new_cartesian(0.0, v[0], v[1], v[2]))
            };
            triangle_with_vertices([vertex(-0.6, -0.3), vertex(0.9, -0.2), vertex(-0.1, 0.8)])
        }

        /// The segment from step i to step j, in one chart as `Objects` builds it.
        fn segment_between<G: Geometry>(
            geometry: &G,
            ray: &IntegratedRay<G::Chart>,
            (i, j): (usize, usize),
        ) -> Segment<G::Chart> {
            let start = ray[i].in_chart(ray[j].x.chart);
            Segment::new(&start, &ray[j], geometry)
        }

        /// Hit of the Hermite segment from step i to step j, Cartesian view.
        fn cubic_hit<G: Geometry>(
            geometry: &G,
            ray: &IntegratedRay<G::Chart>,
            steps: (usize, usize),
            triangle: &Triangle<G::Chart>,
        ) -> Vector3<f64> {
            let hit = triangle
                .intersects(&segment_between(geometry, ray, steps), geometry)
                .expect("the Hermite segment must hit");
            hit.intersection_point.get_spatial_vector_cartesian()
        }

        /// Hit of the straight chord from step i to step j in the home chart, Cartesian view.
        fn chord_hit<G: Geometry>(
            geometry: &G,
            ray: &IntegratedRay<G::Chart>,
            steps: (usize, usize),
            triangle: &Triangle<G::Chart>,
        ) -> Option<Vector3<f64>> {
            let mut segment = segment_between(geometry, ray, steps).in_chart(triangle.home_chart);
            if let Some(phi) = triangle.centroid_azimuth {
                segment = segment.with_azimuth_near(phi);
            }
            let origin = segment.start.x.vector.fixed_rows::<3>(1).into_owned();
            let direction = segment.end.x.vector.fixed_rows::<3>(1) - origin;
            let hit = moller_trumbore(&origin, &direction, &triangle.vertices)?;
            (0.0..1.0)
                .contains(&hit.t)
                .then(|| cartesian(&(origin + hit.t * direction), triangle.home_chart))
        }

        /// Independent reference: the first crossing of a fine polyline through the true
        /// geodesic (the integrator's dense output, 50 samples per accepted step), with every
        /// sample transitioned into the home chart and the azimuth kept continuous.
        fn reference_hit<C: GeometryChart>(
            ray: &IntegratedRay<C>,
            (i, j): (usize, usize),
            triangle: &Triangle<C>,
        ) -> Vector3<f64> {
            let home = triangle.home_chart;
            let mut samples: Vec<Vector3<f64>> = Vec::new();
            for segment in &ray.dense_segments()[i..j] {
                for k in 0..50 {
                    let x = segment.sample_in_chart(k as f64 / 50.0, home).unwrap().x;
                    let mut v = x.vector.fixed_rows::<3>(1).into_owned();
                    if let Some(index) = home.azimuth_index() {
                        let reference = samples
                            .last()
                            .map_or(triangle.centroid_azimuth.unwrap(), |s| s[index - 1]);
                        v[index - 1] = azimuth_near(v[index - 1], reference);
                    }
                    samples.push(v);
                }
            }
            samples
                .windows(2)
                .find_map(|pair| {
                    let direction = pair[1] - pair[0];
                    let hit = moller_trumbore(&pair[0], &direction, &triangle.vertices)?;
                    (0.0..1.0)
                        .contains(&hit.t)
                        .then(|| cartesian(&(pair[0] + hit.t * direction), home))
                })
                .expect("the true geodesic must hit")
        }

        struct Errors {
            cubic: f64,
            chord: f64,
        }

        fn errors<G: Geometry>(
            geometry: &G,
            ray: &IntegratedRay<G::Chart>,
            steps: (usize, usize),
            triangle: &Triangle<G::Chart>,
        ) -> Errors {
            let reference = reference_hit(ray, steps, triangle);
            let cubic = cubic_hit(geometry, ray, steps, triangle);
            // A chord that misses the triangle is as wrong as can be.
            let chord = chord_hit(geometry, ray, steps, triangle)
                .map_or(f64::INFINITY, |chord| (chord - reference).norm());
            Errors {
                cubic: (cubic - reference).norm(),
                chord,
            }
        }

        /// Errors of the Hermite and the chord hit on two long steps around the same crossing,
        /// at arc length `crossing` along the ray: Cartesian lengths 2 and 1.
        fn errors_on_long_steps<G: Geometry>(
            geometry: &G,
            ray: &IntegratedRay<G::Chart>,
            crossing: f64,
        ) -> [Errors; 2] {
            let short = long_step(ray, crossing - 0.5, 1.0);
            let long = long_step(ray, crossing - 1.0, 2.0);
            assert!(short.1 - short.0 >= 8, "a long step spans many fine steps");
            let triangle = triangle_across(ray, short, |x| x.chart, 1.0);
            [
                errors(geometry, ray, long, &triangle),
                errors(geometry, ray, short, &triangle),
            ]
        }

        /// The Hermite hit is accurate and converges at fourth order in the step length, the
        /// chord's hit is measurably wrong and converges at second order only.
        fn assert_hermite_beats_chord(name: &str, [long, short]: [Errors; 2]) {
            println!(
                "{name}: Hermite {:e} -> {:e}, chord {:e} -> {:e}",
                long.cubic, short.cubic, long.chord, short.chord
            );
            assert!(short.cubic < 1e-3, "Hermite hit off by {:e}", short.cubic);
            assert!(
                short.chord > 1e-2 && short.chord > 30.0 * short.cubic,
                "the chord should be measurably wrong: chord {:e}, Hermite {:e}",
                short.chord,
                short.cubic
            );
            // Halving the step: 2^4 = 16 for the Hermite curve, 2^2 = 4 for the chord.
            assert!(long.cubic / short.cubic > 8.0);
            assert!((2.5..6.0).contains(&(long.chord / short.chord)));
        }

        /// Flat space in a polar chart: the geodesic is a straight line, curved in (r, theta,
        /// phi).
        #[test]
        fn flat_space_in_polar_chart_hits_where_the_line_does() {
            let geometry = EuclideanSpaceSpherical::new();
            let ray = true_geodesic(&geometry, rotated(0.0), [12.0, 3.0, 1.0], [-1.0, 0.1, 0.05]);
            let errors = errors_on_long_steps(&geometry, &ray, 9.0);
            assert_hermite_beats_chord("flat polar", errors);
        }

        #[test]
        fn schwarzschild_hits_where_the_geodesic_does() {
            let geometry = Schwarzschild::new(2.0, 1e-4);
            let ray = true_geodesic(
                &geometry,
                rotated(0.0),
                [15.0, 2.0, 1.0],
                [-1.0, 0.17, -0.15],
            );
            let errors = errors_on_long_steps(&geometry, &ray, 9.0);
            assert_hermite_beats_chord("schwarzschild", errors);
        }

        /// KerrBL integrates in Mino time: the Hermite velocities are the momenta scaled by
        /// Sigma, otherwise the curve would be off by orders of magnitude.
        #[test]
        fn kerr_bl_mino_time_segments_hit_where_the_geodesic_does() {
            let geometry = KerrBL::new(2.0, 0.6, 1e-4);
            let chart = geometry.boyer_lindquist_chart();
            let ray = true_geodesic(&geometry, chart, [15.0, 2.0, 1.0], [-1.0, 0.17, -0.15]);
            let errors = errors_on_long_steps(&geometry, &ray, 9.0);
            assert_hermite_beats_chord("kerr bl", errors);
        }

        fn with_azimuth_shifted<C: GeometryChart>(step: &Step<C>, turns: f64) -> Step<C> {
            let mut shifted = step.clone();
            shifted.x.vector[3] += turns * 2.0 * PI;
            shifted.p.at = shifted.x;
            shifted
        }

        /// A triangle across the azimuth's branch cut (phi = pi in the unrotated chart): its
        /// vertices come out of the Cartesian view as phi ~ pi and phi ~ -pi, and the steps'
        /// azimuth is wherever the integrator or a chart transition left it.
        #[test]
        fn triangles_across_the_azimuth_branch_cut_are_hit() {
            let geometry = EuclideanSpaceSpherical::new();
            let ray = true_geodesic(
                &geometry,
                rotated(0.0),
                [-10.0, 4.0, 0.3],
                [0.1, -1.0, 0.02],
            );
            let steps = long_step(&ray, 3.5, 1.0);
            let triangle = triangle_across(&ray, steps, |x| x.chart, 1.0);
            // Given in the Cartesian view, the vertices come out on both sides of the cut; the
            // triangle takes the short way round, beyond pi on one side.
            let azimuths = triangle.vertices.map(|v| v[2]);
            assert!(azimuths.iter().all(|phi| (phi - azimuths[0]).abs() < 0.5));
            assert!(azimuths.iter().any(|phi| phi.abs() > PI));
            assert!(
                ray.steps[steps.0..=steps.1]
                    .iter()
                    .all(|step| step.x[3].abs() > 2.5)
            );

            let reference = reference_hit(&ray, steps, &triangle);
            let hit = cubic_hit(&geometry, &ray, steps, &triangle);
            println!(
                "across the branch cut: off by {:e}",
                (hit - reference).norm()
            );
            assert!((hit - reference).norm() < 1e-4);
            // The same step with the ends' azimuth on other branches, also on different ones.
            for (start_turns, end_turns) in [(0.0, -1.0), (2.0, 1.0), (-1.0, 0.0), (3.0, 3.0)] {
                let start = with_azimuth_shifted(&ray[steps.0], start_turns);
                let end = with_azimuth_shifted(&ray[steps.1], end_turns);
                let shifted = triangle
                    .intersects(&Segment::new(&start, &end, &geometry), &geometry)
                    .expect("must hit whatever the azimuth's branch")
                    .intersection_point
                    .get_spatial_vector_cartesian();
                assert!((shifted - hit).norm() < 1e-12);
            }
        }

        /// Near the unrotated chart's pole the triangle's home chart is the rotated one, where
        /// the pole region lies on the equator. A segment given in the unrotated chart, both ends
        /// near its pole and sweeping a large azimuth there, is hit as accurately as anywhere.
        #[test]
        fn triangles_near_a_pole_live_in_the_rotated_chart() {
            let geometry = EuclideanSpaceSpherical::new();
            let ray = true_geodesic(
                &geometry,
                rotated(0.0),
                [-3.0, 0.05, 8.0],
                [1.0, 0.0, -0.05],
            );
            let steps = long_step(&ray, 2.5, 1.0);
            let triangle = triangle_across(
                &ray,
                steps,
                |x| {
                    let unrotated = x.chart.transition_point(x, rotated(0.0));
                    unrotated.chart.best_chart(&unrotated)
                },
                0.5,
            );
            assert_eq!(triangle.home_chart, rotated(90.0));

            let start = ray[steps.0].in_chart(rotated(0.0));
            let end = ray[steps.1].in_chart(rotated(0.0));
            assert!(start.x[2].sin() < 0.1 && end.x[2].sin() < 0.1);
            assert!(azimuth_near(end.x[3] - start.x[3], 0.0).abs() > 2.0);
            let hit = triangle
                .intersects(&Segment::new(&start, &end, &geometry), &geometry)
                .expect("must hit")
                .intersection_point
                .get_spatial_vector_cartesian();
            let reference = reference_hit(&ray, steps, &triangle);
            println!("near the pole: off by {:e}", (hit - reference).norm());
            assert!(
                (hit - reference).norm() < 1e-4,
                "off by {:e}",
                (hit - reference).norm()
            );
        }

        /// The same small physical triangle, given in two charts of an atlas, is hit at the same
        /// point: coordinate-flat triangles of size L differ by about L^2 times the curvature of
        /// the charts, a few 1e-6 here for L = 0.01 at r ~ 8.
        #[test]
        fn small_triangles_agree_across_the_charts_of_an_atlas() {
            fn hits_in_two_charts<G: Geometry>(
                geometry: &G,
                ray: &IntegratedRay<G::Chart>,
                charts: [G::Chart; 2],
            ) -> f64 {
                let steps = long_step(ray, 9.0, 0.25);
                let [a, b] = charts.map(|chart| {
                    let triangle = triangle_across(ray, steps, |_| chart, 0.01);
                    cubic_hit(geometry, ray, steps, &triangle)
                });
                println!("two charts differ by {:e}", (a - b).norm());
                (a - b).norm()
            }

            let schwarzschild = Schwarzschild::new(2.0, 1e-4);
            let ray = true_geodesic(
                &schwarzschild,
                rotated(0.0),
                [15.0, 2.0, 1.0],
                [0.3, 0.1, -1.0],
            );
            let difference =
                hits_in_two_charts(&schwarzschild, &ray, [rotated(0.0), rotated(90.0)]);
            assert!(difference < 2e-5, "rotated charts differ by {difference:e}");

            let kerr = Kerr::new(2.0, 0.6, 1e-4);
            let kerr_schild = kerr.kerr_schild_chart();
            let boyer_lindquist =
                KerrChart::BoyerLindquist(BoyerLindquistData { a: 0.6, r_s: 2.0 });
            let ray = true_geodesic(&kerr, kerr_schild, [15.0, 2.0, 1.0], [-1.0, 0.17, -0.15]);
            let difference = hits_in_two_charts(&kerr, &ray, [kerr_schild, boyer_lindquist]);
            assert!(
                difference < 2e-5,
                "Kerr-Schild and Boyer-Lindquist differ by {difference:e}"
            );
        }
    }
}
