use crate::geometry::coordinates::chart::{GeometryChart, RadiusRange};
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::geometry::spherical_coordinates_helper::azimuth_near;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::texture::{TextureMapHandle, UVCoordinates};
use crate::scene_objects::bvh::{Aabb, Bvh};
use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};
use nalgebra::{Vector3, Vector4};
use std::f64::consts::PI;

/// Slack on the barycentric bounds, so that a ray through an edge shared by two triangles hits at
/// least one of them despite rounding.
const BARYCENTRIC_TOLERANCE: f64 = 1e-12;

/// Relative slack on a triangle's bounding box. It covers the barycentric tolerance (1e-12 of an
/// edge) and the rounding of the curve and its hull with a wide margin, so the box test never
/// rejects a segment that the full test hits.
const BOUNDS_TOLERANCE: f64 = 1e-9;

/// Samples per edge when bounding a mesh's distance from the view's origin; the bounds are
/// widened by the samples' spacing, so the nearest point need not be one of them.
const VIEW_RADIUS_SAMPLES: usize = 8;
/// Relative slack on the view-radius bounds of meshes and segments. A triangle is flat in its
/// home chart, not in the view, and the segment's curve in its own chart and in the home chart
/// are two interpolants of the same geodesic; validation warns long before either differs by
/// this much.
const VIEW_RADIUS_SLACK: f64 = 1e-2;

/// The Hermite curve of a segment in a home chart, ready to be intersected with the triangles
/// there: transitioned once, its azimuth (if the chart has one) starting in [-pi, pi], and with the
/// bounding box of its Bézier control points. On s in [0, 1] the cubic Hermite curve is the cubic
/// Bézier curve with control points q0, q0 + m0 / 3, q1 - m1 / 3 and q1 (m: derivatives by s), so
/// by the convex hull property that box encloses the whole curve.
pub(crate) struct HomeCurve {
    coefficients: [Vector4<f64>; 4],
    /// Index of the azimuth among the spatial coordinates.
    azimuth: Option<usize>,
    hull: Aabb,
}

impl HomeCurve {
    pub fn new<C: GeometryChart>(segment: &Segment<C>, home_chart: C) -> HomeCurve {
        let mut segment = segment.in_chart(home_chart);
        let azimuth = home_chart.azimuth_index();
        if azimuth.is_some() {
            segment = segment.with_azimuth_near(0.0);
        }
        let coefficients = segment.hermite_coefficients();
        HomeCurve {
            coefficients,
            azimuth: azimuth.map(|index| index - 1),
            hull: bezier_hull(&coefficients),
        }
    }

    #[cfg(test)]
    pub fn hull(&self) -> &Aabb {
        &self.hull
    }

    /// Whole turns by which to shift the curve's azimuth so that it starts within pi of
    /// `azimuth`, as `Segment::with_azimuth_near` does.
    fn turns_towards(&self, azimuth: f64) -> f64 {
        match self.azimuth {
            Some(i) => -((self.coefficients[0][i + 1] - azimuth) / (2.0 * PI)).round(),
            None => 0.0,
        }
    }

    /// Hull of the curve shifted by `turns` whole turns in azimuth.
    fn hull_turned(&self, turns: f64) -> Aabb {
        match self.azimuth {
            Some(i) if turns != 0.0 => self.hull.shifted(i, turns * 2.0 * PI),
            _ => self.hull,
        }
    }

    /// Coefficients of the curve shifted by `turns` whole turns in azimuth.
    fn coefficients_turned(&self, turns: f64) -> [Vector4<f64>; 4] {
        let mut coefficients = self.coefficients;
        if let Some(i) = self.azimuth {
            coefficients[0][i + 1] += turns * 2.0 * PI;
        }
        coefficients
    }
}

/// Bounding box of the Bézier control points of the cubic c0 + c1 s + c2 s^2 + c3 s^3, spatial
/// part.
pub(crate) fn bezier_hull([c0, c1, c2, c3]: &[Vector4<f64>; 4]) -> Aabb {
    let p0 = c0;
    let p1 = c0 + c1 / 3.0;
    let p2 = c0 + (2.0 * c1 + c2) / 3.0;
    let p3 = c0 + c1 + c2 + c3;
    Aabb::around(&[p0, &p1, &p2, &p3].map(|p| Vector3::new(p[1], p[2], p[3])))
}

/// Hit of a curve with a triangle: segment parameter, barycentric coordinates and the point
/// (time and spatial coordinates in the home chart).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TriangleHit {
    pub s: f64,
    pub u: f64,
    pub v: f64,
    pub point: Vector4<f64>,
}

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
///
/// Triangles are intersected in groups sharing a home chart and a material, see `TriangleMesh`.
#[derive(Clone)]
pub struct Triangle<C: GeometryChart> {
    /// Spatial coordinates in the home chart, the azimuth (if any) within pi of the first vertex.
    vertices: [Vector3<f64>; 3],
    home_chart: C,
    /// edge1 x edge2: normal of the triangle's plane in coordinate space.
    normal: Vector3<f64>,
    /// Azimuth of the centroid in [-pi, pi], for charts with an azimuth.
    centroid_azimuth: Option<f64>,
    /// Bounding box of the vertices, with slack (see `BOUNDS_TOLERANCE`).
    bounds: Aabb,
    /// Texture coordinates of the vertices, interpolated barycentrically.
    uvs: [[f64; 2]; 3],
}

impl<C: GeometryChart> Triangle<C> {
    /// All vertices must be given in the same chart, which becomes the triangle's home chart.
    /// Their time coordinates are ignored: the triangle is static in its home chart. The texture
    /// coordinates default to (0, 0), (1, 0) and (0, 1), so uv are the barycentric coordinates.
    pub fn new([v1, v2, v3]: [Point<C>; 3]) -> Result<Triangle<C>, String> {
        if v1.chart != v2.chart || v1.chart != v3.chart {
            return Err("triangle vertices must share one chart".to_string());
        }
        let home_chart = v1.chart;
        let mut vertices = [v1, v2, v3].map(|p| Vector3::new(p[1], p[2], p[3]));
        // Vertices straddling the azimuth's branch cut would span the whole circle in
        // coordinates; take the short way round instead, then put the centroid in [-pi, pi].
        let centroid_azimuth = home_chart.azimuth_index().map(|index| {
            let i = index - 1;
            let reference = vertices[0][i];
            for vertex in &mut vertices[1..] {
                vertex[i] = azimuth_near(vertex[i], reference);
            }
            let centroid = vertices.iter().map(|v| v[i]).sum::<f64>() / 3.0;
            let shift = azimuth_near(centroid, 0.0) - centroid;
            for vertex in &mut vertices {
                vertex[i] += shift;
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
        let bounds = Aabb::around(&vertices);
        let scale = (bounds.max - bounds.min).amax() + bounds.min.amax().max(bounds.max.amax());
        Ok(Self {
            vertices,
            home_chart,
            normal,
            centroid_azimuth,
            bounds: bounds.expanded(BOUNDS_TOLERANCE * scale),
            uvs: [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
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

    /// Spatial coordinates of the vertices in the home chart, the azimuth (if any) unwrapped
    /// around the centroid.
    pub fn vertices(&self) -> &[Vector3<f64>; 3] {
        &self.vertices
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

    /// Hit of `curve` with the triangle, or `None`. Rejects the curve without solving if its hull
    /// misses the triangle's bounding box, which never changes the result. `TriangleMesh` does the
    /// same through its hierarchy.
    #[cfg(test)]
    pub(crate) fn hit(&self, curve: &HomeCurve) -> Option<TriangleHit> {
        let turns = self.curve_turns(curve);
        if !self.bounds.overlaps(&curve.hull_turned(turns)) {
            return None;
        }
        self.hit_turned(curve, turns, f64::NEG_INFINITY)
    }

    /// `hit` without the bounding box test: the reference for culling.
    #[cfg(test)]
    pub(crate) fn hit_without_culling(&self, curve: &HomeCurve) -> Option<TriangleHit> {
        self.hit_turned(curve, self.curve_turns(curve), f64::NEG_INFINITY)
    }

    fn curve_turns(&self, curve: &HomeCurve) -> f64 {
        self.centroid_azimuth
            .map_or(0.0, |azimuth| curve.turns_towards(azimuth))
    }

    /// Substitute the curve, shifted by `turns` in azimuth, into the triangle's plane: the
    /// smallest root in [0, 1) beyond `after` with barycentric coordinates inside is the hit.
    fn hit_turned(&self, curve: &HomeCurve, turns: f64, after: f64) -> Option<TriangleHit> {
        let spatial = |v: &Vector4<f64>| Vector3::new(v[1], v[2], v[3]);
        let coefficients = curve.coefficients_turned(turns);
        let [c0, c1, c2, c3] = &coefficients;
        let (c1, c2, c3) = (spatial(c1), spatial(c2), spatial(c3));
        let n = &self.normal;
        let plane = [
            n.dot(&(spatial(c0) - self.vertices[0])),
            n.dot(&c1),
            n.dot(&c2),
            n.dot(&c3),
        ];
        // A segment running within a plane parallel to the triangle never crosses it.
        let along = c1.norm() + c2.norm() + c3.norm();
        if plane[1].abs() + plane[2].abs() + plane[3].abs() <= 1e-12 * n.norm() * along {
            return None;
        }

        for &s in cubic_roots_in_unit_interval(plane)
            .iter()
            .filter(|&&s| s > after)
        {
            let [c0, c1, c2, c3] = &coefficients;
            let q = c0 + s * (c1 + s * (c2 + s * c3));
            let (u, v) = self.barycentric(&spatial(&q));
            if inside(u, v) {
                let [a, b, c] = &self.vertices;
                let point = (1.0 - u - v) * a + u * b + v * c;
                return Some(TriangleHit {
                    s,
                    u,
                    v,
                    point: Vector4::new(q[0], point[0], point[1], point[2]),
                });
            }
        }
        None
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
pub(crate) fn cubic_roots_in_unit_interval([c0, c1, c2, c3]: [f64; 4]) -> Roots {
    let f = |s: f64| c0 + s * (c1 + s * (c2 + s * c3));
    let df = |s: f64| c1 + s * (2.0 * c2 + s * 3.0 * c3);

    let mut breaks = [0.0, 1.0, 0.0, 0.0];
    let mut count = 2;
    // Turning points: roots of 3 c3 s^2 + 2 c2 s + c1, solved without cancellation
    // (https://people.csail.mit.edu/bkph/articles/Quadratics.pdf). The quadratic may degenerate;
    // the non-finite roots that produces are skipped.
    let (a, b, c) = (3.0 * c3, 2.0 * c2, c1);
    let discriminant = b * b - 4.0 * a * c;
    if discriminant >= 0.0 {
        let q = -0.5 * (b + discriminant.sqrt().copysign(b));
        for turning_point in [q / a, c / q] {
            if turning_point.is_finite() && turning_point > 0.0 && turning_point < 1.0 {
                breaks[count] = turning_point;
                count += 1;
            }
        }
    }
    let breaks = &mut breaks[..count];
    breaks.sort_unstable_by(f64::total_cmp);

    let mut roots = Roots {
        values: [0.0; 3],
        count: 0,
    };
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

/// The at most three roots of a cubic, stored inline: root finding runs for every segment near
/// a triangle, so it avoids the heap.
pub(crate) struct Roots {
    values: [f64; 3],
    count: usize,
}

impl Roots {
    fn push(&mut self, root: f64) {
        self.values[self.count] = root;
        self.count += 1;
    }
}

impl std::ops::Deref for Roots {
    type Target = [f64];

    fn deref(&self) -> &[f64] {
        &self.values[..self.count]
    }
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

impl<C: GeometryChart> Triangle<C> {
    /// The intersection a hit of this triangle reports: the point in the home chart.
    fn intersection(&self, hit: &TriangleHit) -> Intersection<C> {
        Intersection {
            uv: self.uv_at(hit.u, hit.v),
            intersection_point: Point::new_from_vector(hit.point, self.home_chart),
            s: hit.s,
        }
    }

    /// The intersection with a single triangle, as a mesh of it would report it.
    #[cfg(test)]
    pub(crate) fn intersects(
        &self,
        segment: &Segment<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>> {
        let hit = self.hit(&HomeCurve::new(segment, self.home_chart))?;
        Some(self.intersection(&hit))
    }
}

/// Triangles sharing a home chart and a material (texture and temperature). Each segment is
/// transitioned into the home chart once for all of them; the hit is the one with the smallest
/// segment parameter, ties going to the triangle given first.
pub struct TriangleMesh<C: GeometryChart> {
    home_chart: C,
    triangles: Vec<Triangle<C>>,
    /// Over the triangles' bounding boxes, azimuths around each centroid in [-pi, pi].
    bvh: Bvh,
    texture_mapper: TextureMapHandle,
    /// The triangles are static emitters of constant temperature, like `Sphere`.
    temperature: f64,
    /// Bounds on the triangles' distance from the origin of the Cartesian view, with slack: a
    /// segment whose curve stays outside them misses the mesh, found without transitioning it
    /// into the home chart.
    view_radius: RadiusRange,
}

/// Bounds on the distance from the origin of the Cartesian view of the triangles' points:
/// barycentric samples of each triangle in its home chart, widened by the samples' spacing and
/// by `VIEW_RADIUS_SLACK`.
fn view_radius_of<C: GeometryChart>(triangles: &[Triangle<C>]) -> RadiusRange {
    let n = VIEW_RADIUS_SAMPLES;
    let (mut near, mut far) = (f64::INFINITY, 0.0_f64);
    for triangle in triangles {
        let view = |p: Vector3<f64>| {
            let point = Point::new(0.0, p[0], p[1], p[2], triangle.home_chart);
            let v = C::point_to_cartesian(&point).vector;
            Vector3::new(v[1], v[2], v[3])
        };
        let [a, b, c] = triangle.vertices;
        let corners = [view(a), view(b), view(c)];
        let spacing = (0..3)
            .map(|i| (corners[i] - corners[(i + 1) % 3]).norm())
            .fold(0.0, f64::max)
            / n as f64;
        for i in 0..=n {
            for j in 0..=n - i {
                let (u, v) = (i as f64 / n as f64, j as f64 / n as f64);
                let r = view(a + u * (b - a) + v * (c - a)).norm();
                near = near.min(r - spacing);
                far = far.max(r + spacing);
            }
        }
    }
    RadiusRange::new(near.max(0.0), far).widened(VIEW_RADIUS_SLACK)
}

impl<C: GeometryChart> TriangleMesh<C> {
    pub fn new(
        triangles: Vec<Triangle<C>>,
        texture_mapper: TextureMapHandle,
        temperature: f64,
    ) -> Result<TriangleMesh<C>, String> {
        let home_chart = triangles
            .first()
            .ok_or("a triangle mesh needs at least one triangle")?
            .home_chart;
        if triangles.iter().any(|t| t.home_chart != home_chart) {
            return Err("the triangles of a mesh must share their home chart".to_string());
        }
        let bvh = Bvh::new(&triangles.iter().map(|t| t.bounds).collect::<Vec<_>>());
        let view_radius = view_radius_of(&triangles);
        Ok(TriangleMesh {
            home_chart,
            triangles,
            bvh,
            texture_mapper,
            temperature,
            view_radius,
        })
    }

    /// Whether the segment's curve stays nearer to or farther from the view's origin than every
    /// triangle, judged from the Bézier hull of its curve in its own chart: most segments of a
    /// ray, far from the mesh, are rejected here without a chart transition.
    pub(crate) fn misses_view_radius(&self, segment: &Segment<C>) -> bool {
        let hull = bezier_hull(&segment.hermite_coefficients());
        segment
            .start
            .x
            .chart
            .view_radius_bounds(&hull.min, &hull.max)
            .widened(VIEW_RADIUS_SLACK)
            .is_disjoint_from(&self.view_radius)
    }

    /// The nearest hit of `curve` and the index of the triangle hit.
    #[cfg(test)]
    pub(crate) fn nearest_hit(&self, curve: &HomeCurve) -> Option<(usize, TriangleHit)> {
        self.nearest_hit_after(curve, f64::NEG_INFINITY)
    }

    /// The nearest hit of `curve` beyond the segment parameter `after` and the index of the
    /// triangle hit. Only triangles whose bounding box overlaps the curve's hull are solved for,
    /// found through the hierarchy.
    ///
    /// Each triangle sees the curve shifted by the whole turns that bring its start next to the
    /// triangle's centroid (see `Triangle::hit`). Curve start and centroids lie in [-pi, pi], so
    /// those are -1, 0 or 1 turns: query with the hull shifted by each, and solve a triangle
    /// only in the query of its own shift. That is exactly the set of triangles `Triangle::hit`
    /// does not cull.
    pub(crate) fn nearest_hit_after(
        &self,
        curve: &HomeCurve,
        after: f64,
    ) -> Option<(usize, TriangleHit)> {
        let turns: &[f64] = if curve.azimuth.is_some() {
            &[-1.0, 0.0, 1.0]
        } else {
            &[0.0]
        };
        let mut best: Option<(usize, TriangleHit)> = None;
        for &turn in turns {
            let hull = curve.hull_turned(turn);
            self.bvh.query(&hull, |i| {
                let triangle = &self.triangles[i];
                if triangle.curve_turns(curve) != turn {
                    return;
                }
                if let Some(hit) = triangle.hit_turned(curve, turn, after) {
                    best = nearest([(i, hit)].into_iter().chain(best));
                }
            });
        }
        best
    }

    /// `nearest_hit` testing every triangle in turn, with culling.
    #[cfg(test)]
    pub(crate) fn nearest_hit_linear(&self, curve: &HomeCurve) -> Option<(usize, TriangleHit)> {
        nearest(
            self.triangles
                .iter()
                .enumerate()
                .filter_map(|(i, triangle)| Some((i, triangle.hit(curve)?))),
        )
    }

    /// `nearest_hit` testing every triangle without culling: the reference.
    #[cfg(test)]
    pub(crate) fn nearest_hit_without_culling(
        &self,
        curve: &HomeCurve,
    ) -> Option<(usize, TriangleHit)> {
        nearest(
            self.triangles
                .iter()
                .enumerate()
                .filter_map(|(i, triangle)| Some((i, triangle.hit_without_culling(curve)?))),
        )
    }
}

/// The hit with the smallest segment parameter, ties to the lowest index.
fn nearest(hits: impl Iterator<Item = (usize, TriangleHit)>) -> Option<(usize, TriangleHit)> {
    hits.min_by(|(i, a), (j, b)| a.s.total_cmp(&b.s).then(i.cmp(j)))
}

impl<C: GeometryChart> Hittable<C> for TriangleMesh<C> {
    fn intersects(
        &self,
        segment: &Segment<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>> {
        self.intersects_after(segment, geometry, f64::NEG_INFINITY)
    }

    fn intersects_after(
        &self,
        segment: &Segment<C>,
        _geometry: &dyn Geometry<Chart = C>,
        after: f64,
    ) -> Option<Intersection<C>> {
        if self.misses_view_radius(segment) {
            return None;
        }
        let chart = segment.chart();
        if !chart.carries_segment(&segment.start.x, &segment.end.x, self.home_chart) {
            return None;
        }
        let curve = HomeCurve::new(segment, self.home_chart);
        let (i, hit) = self.nearest_hit_after(&curve, after)?;
        Some(self.triangles[i].intersection(&hit))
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
    use crate::geometry::quotient::Walls;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::rendering::light::color::Color;
    use crate::rendering::texture::CheckerMapper;
    use approx::assert_abs_diff_eq;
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
        Triangle::new(vertices).unwrap()
    }

    fn mesh<C: GeometryChart>(triangle: Triangle<C>) -> Box<TriangleMesh<C>> {
        Box::new(TriangleMesh::new(vec![triangle], checker(), 3000.0).unwrap())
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
                walls: Walls::NONE,
            },
            Step {
                x: end,
                p: FourVector::new(d[0], d[1], d[2], d[3], end),
                t: 1.0,
                step: 1,
                walls: Walls::NONE,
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
        assert_eq!(*cubic_roots_in_unit_interval([0.0, 1.0, 0.0, 0.0]), [0.0]);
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
        assert!(Triangle::new([p(0.0), p(1.0), p(3.0)]).is_err());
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
            walls: Walls::NONE,
        };
        let vertices = [(7.0, 1.1, 0.3), (7.5, 1.3, 0.4), (6.5, 1.2, 0.5)]
            .map(|(r, theta, phi)| Point::new_spherical(0.0, r, theta, phi));
        let triangle =
            TriangleMesh::new(vec![Triangle::new(vertices).unwrap()], checker(), 4200.0).unwrap();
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
                objects.add_object(mesh(triangle()));
                objects.add_object(sphere());
            } else {
                objects.add_object(sphere());
                objects.add_object(mesh(triangle()));
            }
            let radiance = objects
                .intersects(&start, &end, &frequency, &[])
                .unwrap()
                .expect("must hit");
            assert_eq!(radiance.as_vector(), expected.as_vector());
        }
    }

    /// Culling must never change a result: randomized comparisons against the unculled test.
    mod culling {
        use super::*;
        use crate::geometry::atlases::spherical::SphericalChart;
        use crate::geometry::coordinates::conversion::CartesianConvertible;
        use crate::geometry::coordinates::spherical::RotatedSpherical;
        use crate::geometry::quotient::Walls;
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;

        /// SplitMix64: a small deterministic generator for the randomized tests.
        pub(super) struct Random(u64);

        impl Random {
            pub fn new(seed: u64) -> Random {
                Random(seed)
            }

            fn next(&mut self) -> u64 {
                self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
                let mut z = self.0;
                z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
                z ^ (z >> 31)
            }

            pub fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
                lo + (hi - lo) * (self.next() >> 11) as f64 / (1u64 << 53) as f64
            }

            pub fn vector(&mut self, scale: &Vector3<f64>) -> Vector3<f64> {
                Vector3::new(
                    self.uniform(-1.0, 1.0) * scale[0],
                    self.uniform(-1.0, 1.0) * scale[1],
                    self.uniform(-1.0, 1.0) * scale[2],
                )
            }

            pub fn chance(&mut self, p: f64) -> bool {
                self.uniform(0.0, 1.0) < p
            }
        }

        pub(super) fn rotated(rotation: f64) -> SphericalChart {
            SphericalChart::Rotated(RotatedSpherical { rotation })
        }

        fn step<C: GeometryChart>(x: Vector3<f64>, v: Vector3<f64>, t: f64, chart: C) -> Step<C> {
            let x = Point::new(t, x[0], x[1], x[2], chart);
            Step {
                x,
                p: FourVector::new(1.0, v[0], v[1], v[2], x),
                t,
                step: 0,
                walls: Walls::NONE,
            }
        }

        /// A random segment from `q0`: straight (constant coordinate velocity) or strongly
        /// curved (end velocities off the chord by up to three times its length).
        pub(super) fn random_segment<C: GeometryChart>(
            random: &mut Random,
            geometry: &dyn Geometry<Chart = C>,
            chart: C,
            q0: Vector3<f64>,
            length: &Vector3<f64>,
        ) -> Segment<C> {
            let q1 = q0 + random.vector(length);
            let h = random.uniform(0.5, 2.0);
            let chord = (q1 - q0) / h;
            let (v0, v1) = if random.chance(0.3) {
                (chord, chord)
            } else {
                let bend = 3.0 * chord.norm().max(length.norm() / h);
                let mut off = || random.vector(&Vector3::repeat(bend));
                (chord + off(), chord + off())
            };
            let t0 = random.uniform(-5.0, 5.0);
            Segment::new(
                &step(q0, v0, t0, chart),
                &step(q1, v1, t0 + h, chart),
                geometry,
            )
        }

        /// Random small triangle around a point of the curve (or near it), in the home chart,
        /// its azimuth (if any) given on a random branch. Some are tiny and right on the curve.
        pub(super) fn random_triangle<C: GeometryChart>(
            random: &mut Random,
            curve: &HomeCurve,
            home_chart: C,
            size: &Vector3<f64>,
        ) -> Triangle<C> {
            loop {
                let s = random.uniform(-0.2, 1.2);
                let [c0, c1, c2, c3] = &curve.coefficients;
                let q = c0 + s * (c1 + s * (c2 + s * c3));
                let mut centre = Vector3::new(q[1], q[2], q[3]);
                let size = if random.chance(0.3) {
                    0.01 * size
                } else {
                    *size
                };
                if random.chance(0.5) {
                    centre += 2.0 * random.vector(&size);
                }
                if let Some(i) = curve.azimuth {
                    centre[i] += 2.0 * PI * (random.uniform(-2.0, 3.0).floor());
                }
                let vertex = |random: &mut Random| {
                    let v = centre + random.vector(&size);
                    Point::new(0.0, v[0], v[1], v[2], home_chart)
                };
                let vertices = [vertex(random), vertex(random), vertex(random)];
                if let Ok(triangle) = Triangle::new(vertices) {
                    return triangle;
                }
            }
        }

        /// A random segment and its curve in a random home chart: Cartesian, or spherical with
        /// the segment in the unrotated chart and the home chart rotated by 0 or 90 degrees, the
        /// segment often near the unrotated chart's poles or across the azimuth's branch cut.
        pub(super) enum Case {
            Cartesian(Segment<CartesianChart>),
            Spherical(Segment<SphericalChart>, SphericalChart),
        }

        pub(super) fn random_case(random: &mut Random) -> Case {
            if random.chance(0.4) {
                let q0 = random.vector(&Vector3::repeat(10.0));
                let segment = random_segment(
                    random,
                    &EuclideanSpace::new(),
                    CartesianChart::Cartesian,
                    q0,
                    &Vector3::repeat(3.0),
                );
                return Case::Cartesian(segment);
            }
            let theta = if random.chance(0.3) {
                random.uniform(0.005, 0.15)
            } else {
                random.uniform(0.2, PI - 0.2)
            };
            let phi = if random.chance(0.4) {
                PI + random.uniform(-0.3, 0.3)
            } else {
                random.uniform(-PI, PI)
            } + 2.0 * PI * random.uniform(-2.0, 3.0).floor();
            let q0 = Vector3::new(random.uniform(3.0, 15.0), theta, phi);
            let segment = random_segment(
                random,
                &Schwarzschild::new(2.0, 1e-4),
                rotated(0.0),
                q0,
                &Vector3::new(1.5, 0.1, 0.4),
            );
            let home = if random.chance(0.5) {
                rotated(0.0)
            } else {
                rotated(90.0)
            };
            Case::Spherical(segment, home)
        }

        pub(super) const CARTESIAN_SIZE: Vector3<f64> = Vector3::new(0.6, 0.6, 0.6);
        pub(super) const SPHERICAL_SIZE: Vector3<f64> = Vector3::new(0.6, 0.06, 0.06);

        fn bits(hit: Option<TriangleHit>) -> Option<[u64; 7]> {
            hit.map(|h| {
                [
                    h.s, h.u, h.v, h.point[0], h.point[1], h.point[2], h.point[3],
                ]
                .map(f64::to_bits)
            })
        }

        /// Compare culled and unculled hits of 20 random triangles with `curve`; count the hits
        /// and the culled triangles.
        fn compare<C: GeometryChart>(
            random: &mut Random,
            curve: &HomeCurve,
            home: C,
            size: &Vector3<f64>,
            counts: &mut (usize, usize),
        ) {
            for _ in 0..20 {
                let triangle = random_triangle(random, curve, home, size);
                let reference = triangle.hit_without_culling(curve);
                assert_eq!(bits(triangle.hit(curve)), bits(reference));
                counts.0 += reference.is_some() as usize;
                let turned = curve.hull_turned(triangle.curve_turns(curve));
                counts.1 += !triangle.bounds.overlaps(&turned) as usize;
            }
        }

        /// Hits with and without the bounding box test agree bit for bit.
        #[test]
        fn culled_hits_equal_unculled_hits() {
            let mut random = Random::new(162);
            let mut counts = (0, 0);
            for _ in 0..5000 {
                match random_case(&mut random) {
                    Case::Cartesian(segment) => {
                        let home = CartesianChart::Cartesian;
                        let curve = HomeCurve::new(&segment, home);
                        compare(&mut random, &curve, home, &CARTESIAN_SIZE, &mut counts);
                    }
                    Case::Spherical(segment, home) => {
                        let curve = HomeCurve::new(&segment, home);
                        compare(&mut random, &curve, home, &SPHERICAL_SIZE, &mut counts);
                    }
                }
            }
            let (hits, culled) = counts;
            println!("{hits} hits, {culled} of 100000 triangles culled");
            assert!(hits > 5000 && culled > 20000);
        }

        fn hit_bits(hit: Option<(usize, TriangleHit)>) -> Option<(usize, [u64; 7])> {
            hit.map(|(i, hit)| (i, bits(Some(hit)).unwrap()))
        }

        /// A random mesh around `curve`: up to 40 triangles, most of them near the curve.
        fn random_mesh<C: GeometryChart>(
            random: &mut Random,
            curve: &HomeCurve,
            home: C,
            size: &Vector3<f64>,
        ) -> TriangleMesh<C> {
            let count = 1 + (random.uniform(0.0, 40.0) as usize);
            let triangles = (0..count)
                .map(|_| random_triangle(random, curve, home, size))
                .collect();
            TriangleMesh::new(triangles, checker(), 0.0).unwrap()
        }

        /// Compare the nearest hit of a random mesh around `curve`, found through its hierarchy,
        /// with its triangles tested in turn, with and without culling. The view-radius test
        /// must not reject `segment` (whose curve `curve` is) when it hits. True if it is hit.
        fn compare_mesh<C: GeometryChart>(
            random: &mut Random,
            segment: &Segment<C>,
            curve: &HomeCurve,
            home: C,
            size: &Vector3<f64>,
        ) -> bool {
            let mesh = random_mesh(random, curve, home, size);
            let hit = mesh.nearest_hit(curve);
            assert!(hit.is_none() || !mesh.misses_view_radius(segment));
            assert_eq!(hit_bits(hit), hit_bits(mesh.nearest_hit_linear(curve)));
            assert_eq!(
                hit_bits(hit),
                hit_bits(mesh.nearest_hit_without_culling(curve))
            );
            hit.is_some()
        }

        /// The nearest hit of a mesh (index and hit) equals the nearest unculled hit of its
        /// triangles, bit for bit.
        #[test]
        fn mesh_hits_equal_the_nearest_unculled_triangle_hit() {
            let mut random = Random::new(2027);
            let mut hits = 0;
            for _ in 0..3000 {
                let hit = match random_case(&mut random) {
                    Case::Cartesian(segment) => {
                        let home = CartesianChart::Cartesian;
                        let curve = HomeCurve::new(&segment, home);
                        compare_mesh(&mut random, &segment, &curve, home, &CARTESIAN_SIZE)
                    }
                    Case::Spherical(segment, home) => {
                        let curve = HomeCurve::new(&segment, home);
                        compare_mesh(&mut random, &segment, &curve, home, &SPHERICAL_SIZE)
                    }
                };
                hits += hit as usize;
            }
            println!("{hits} of 3000 meshes hit");
            assert!(hits > 1000);
        }

        /// The view-radius test rejects segments that stay nearer to or farther from the origin
        /// than a mesh, and keeps those that cross its shell.
        #[test]
        fn segments_outside_a_mesh_s_view_radius_are_rejected() {
            let geometry = Schwarzschild::new(2.0, 1e-4);
            let home = rotated(0.0);
            let vertex = |r: f64, theta: f64, phi: f64| Point::new(0.0, r, theta, phi, home);
            let triangle = Triangle::new([
                vertex(10.0, 1.5, 0.0),
                vertex(10.5, 1.6, 0.1),
                vertex(10.0, 1.7, -0.1),
            ])
            .unwrap();
            let mesh = TriangleMesh::new(vec![triangle], checker(), 0.0).unwrap();
            let segment = |r0: f64, r1: f64| {
                Segment::new(
                    &step(
                        Vector3::new(r0, 1.6, 0.0),
                        Vector3::new(r1 - r0, 0.0, 0.0),
                        0.0,
                        home,
                    ),
                    &step(
                        Vector3::new(r1, 1.6, 0.0),
                        Vector3::new(r1 - r0, 0.0, 0.0),
                        1.0,
                        home,
                    ),
                    &geometry,
                )
            };
            assert!(mesh.misses_view_radius(&segment(100.0, 90.0)));
            assert!(mesh.misses_view_radius(&segment(4.0, 5.0)));
            assert!(!mesh.misses_view_radius(&segment(12.0, 8.0)));
            assert!(mesh.intersects(&segment(12.0, 8.0), &geometry).is_some());
        }

        /// Rays passing just outside an edge, within the barycentric tolerance, hit the triangle
        /// and must not be culled by its bounding box: the box has slack beyond that tolerance.
        #[test]
        fn hits_within_the_edge_tolerance_are_not_culled() {
            let geometry = EuclideanSpace::new();
            let triangle = triangle();
            for (x, y) in [(1.0, -5e-13), (-5e-13, 1.0), (2.0 + 5e-13, 0.0)] {
                let (start, end) = segment((x, y, 0.0), (x, y, 10.0));
                let curve = HomeCurve::new(
                    &Segment::new(&start, &end, &geometry),
                    CartesianChart::Cartesian,
                );
                assert!(triangle.hit_without_culling(&curve).is_some());
                assert_eq!(
                    bits(triangle.hit(&curve)),
                    bits(triangle.hit_without_culling(&curve))
                );
            }
        }

        /// The hull of the Bézier control points contains the whole curve.
        #[test]
        fn the_hull_contains_the_curve() {
            let mut random = Random::new(7);
            for _ in 0..3000 {
                let curve = match random_case(&mut random) {
                    Case::Cartesian(segment) => HomeCurve::new(&segment, CartesianChart::Cartesian),
                    Case::Spherical(segment, home) => HomeCurve::new(&segment, home),
                };
                let hull = curve.hull();
                let scale = (hull.max - hull.min).amax() + hull.min.amax().max(hull.max.amax());
                let hull = hull.expanded(1e-12 * scale);
                let [c0, c1, c2, c3] = &curve.coefficients;
                for k in 0..=2000 {
                    let s = k as f64 / 2000.0;
                    let q = c0 + s * (c1 + s * (c2 + s * c3));
                    let q = Vector3::new(q[1], q[2], q[3]);
                    assert!(
                        (0..3).all(|i| hull.min[i] <= q[i] && q[i] <= hull.max[i]),
                        "{q:?} at s = {s} outside {hull:?}"
                    );
                }
            }
        }

        /// Segments and triangles for timing: segments of rays anywhere out to r = 60 in the
        /// unrotated spherical chart, small triangles clustered near r = 8 in the chart rotated by
        /// 90 degrees, so that every intersection needs a chart transition.
        pub(super) fn benchmark_scene(
            segments: usize,
            triangles: usize,
        ) -> (Vec<Segment<SphericalChart>>, Vec<Triangle<SphericalChart>>) {
            let mut random = Random::new(2026);
            let geometry = Schwarzschild::new(2.0, 1e-4);
            let segments = (0..segments)
                .map(|_| {
                    let q0 = Vector3::new(
                        random.uniform(3.0, 60.0),
                        random.uniform(0.2, PI - 0.2),
                        random.uniform(-PI, PI),
                    );
                    let length = Vector3::new(1.0, 0.05, 0.05);
                    random_segment(&mut random, &geometry, rotated(0.0), q0, &length)
                })
                .collect();
            let home = rotated(90.0);
            let triangles = (0..triangles)
                .map(|_| {
                    loop {
                        let centre =
                            Vector3::new(8.0, 0.0, 0.0) + random.vector(&Vector3::repeat(3.0));
                        let vertex = |random: &mut Random| {
                            let v = centre + random.vector(&Vector3::repeat(0.3));
                            let v = Point::new_cartesian(0.0, v[0], v[1], v[2]);
                            SphericalChart::point_from_cartesian(home, &v)
                        };
                        let vertices = [
                            vertex(&mut random),
                            vertex(&mut random),
                            vertex(&mut random),
                        ];
                        if let Ok(triangle) = Triangle::new(vertices) {
                            break triangle;
                        }
                    }
                })
                .collect();
            (segments, triangles)
        }

        /// Times `intersect` over all segments and returns the seconds and the number of hits.
        pub(super) fn time<T>(
            segments: &[T],
            intersect: impl Fn(&T) -> Option<f64>,
        ) -> (f64, usize) {
            let start = std::time::Instant::now();
            let hits = segments
                .iter()
                .filter(|segment| std::hint::black_box(intersect(segment)).is_some())
                .count();
            (start.elapsed().as_secs_f64(), hits)
        }

        /// Timing, not a test: `cargo test --release culling_speedup -- --ignored --nocapture`.
        #[test]
        #[ignore]
        fn culling_speedup() {
            for triangles in [3, 100, 1000] {
                culling_speedup_with(triangles);
            }
        }

        fn culling_speedup_with(triangles: usize) {
            let (segments, triangles) = benchmark_scene(20000, triangles);
            let home = rotated(90.0);
            let nearest = |hits: &mut dyn Iterator<Item = Option<TriangleHit>>| {
                hits.flatten().map(|hit| hit.s).min_by(f64::total_cmp)
            };
            let (unculled, unculled_hits) =
                time(&segments, |segment| {
                    nearest(&mut triangles.iter().map(|triangle| {
                        triangle.hit_without_culling(&HomeCurve::new(segment, home))
                    }))
                });
            let (culled, culled_hits) = time(&segments, |segment| {
                nearest(
                    &mut triangles
                        .iter()
                        .map(|triangle| triangle.hit(&HomeCurve::new(segment, home))),
                )
            });
            let mesh = TriangleMesh::new(triangles.clone(), checker(), 0.0).unwrap();
            let (grouped, grouped_hits) = time(&segments, |segment| {
                mesh.nearest_hit_linear(&HomeCurve::new(segment, home))
                    .map(|(_, hit)| hit.s)
            });
            let (hierarchy, hierarchy_hits) = time(&segments, |segment| {
                mesh.nearest_hit(&HomeCurve::new(segment, home))
                    .map(|(_, hit)| hit.s)
            });
            let geometry = Schwarzschild::new(2.0, 1e-4);
            let (rejecting, rejecting_hits) = time(&segments, |segment| {
                mesh.intersects(segment, &geometry).map(|_| 0.0)
            });
            assert_eq!(unculled_hits, culled_hits);
            assert_eq!(unculled_hits, grouped_hits);
            assert_eq!(unculled_hits, hierarchy_hits);
            assert_eq!(unculled_hits, rejecting_hits);
            println!(
                "{} segments x {} triangles, {unculled_hits} hits: unculled {unculled:.3} s; \
                 bounding boxes {culled:.3} s ({:.1}x); one transition per mesh {grouped:.3} s \
                 ({:.1}x); hierarchy {hierarchy:.4} s ({:.0}x); with the view-radius test \
                 {rejecting:.4} s ({:.0}x)",
                segments.len(),
                triangles.len(),
                unculled / culled,
                unculled / grouped,
                unculled / hierarchy,
                unculled / rejecting
            );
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
        use crate::rendering::integration::dense_output::DenseRaySegment;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use crate::rendering::ray::{IntegratedRay, Ray};

        fn rotated(rotation: f64) -> SphericalChart {
            SphericalChart::Rotated(RotatedSpherical { rotation })
        }

        fn cartesian<C: GeometryChart>(coordinates: &Vector3<f64>, chart: C) -> Vector3<f64> {
            Point::new(0.0, coordinates[0], coordinates[1], coordinates[2], chart)
                .get_spatial_vector_cartesian()
        }

        /// A tightly integrated ray with the Hermite curves of its steps (the integrator's dense
        /// output); usable as the ray itself.
        struct DenseRay<C: GeometryChart> {
            ray: IntegratedRay<C>,
            segments: Vec<DenseRaySegment<C>>,
        }

        impl<C: GeometryChart> std::ops::Deref for DenseRay<C> {
            type Target = IntegratedRay<C>;

            fn deref(&self) -> &IntegratedRay<C> {
                &self.ray
            }
        }

        /// A photon from `position` towards `direction` (both in the Cartesian view, the direction
        /// as seen by the geometry's tetrad there), integrated tightly with dense output: the true
        /// geodesic.
        fn true_geodesic<G: Geometry>(
            geometry: &G,
            chart: G::Chart,
            position: [f64; 3],
            direction: [f64; 3],
        ) -> DenseRay<G::Chart> {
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
            let (ray, segments, _) = integrator
                .integrate_with_dense_output(&Ray::new(0, 0, position, momentum))
                .unwrap();
            DenseRay { ray, segments }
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
            ray: &DenseRay<C>,
            (i, j): (usize, usize),
            triangle: &Triangle<C>,
        ) -> Vector3<f64> {
            let home = triangle.home_chart;
            let mut samples: Vec<Vector3<f64>> = Vec::new();
            for segment in &ray.segments[i..j] {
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
            ray: &DenseRay<G::Chart>,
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
            ray: &DenseRay<G::Chart>,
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

    /// A ray from the north pole of a 3-sphere along z runs through the south pole and back. It
    /// crosses a triangle in the north chart and one in the south chart once each, at the
    /// distances of their great-circle positions, and nothing else: in particular not the north
    /// triangle again when the steps straddling the south pole are carried into the north chart,
    /// where their cubics pass through its origin.
    #[test]
    fn rays_on_the_three_sphere_hit_triangles_in_both_charts_exactly_once() {
        use crate::geometry::atlases::stereographic::StereographicChart::{
            WithNorthPole, WithSouthPole,
        };
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use crate::rendering::ray::Ray;

        let radius = 1.0;
        let geometry = HyperSphere { radius };
        // Triangles across the z-axis at u_z = 0.5 in the north chart and u_z = 1 / 3 in the
        // south chart, which is u_z = 3 in the north chart.
        let across = |chart, z: f64| {
            mesh(triangle_with_vertices(
                [(0.3, 0.0), (-0.2, 0.25), (-0.2, -0.25)]
                    .map(|(x, y)| Point::new(0.0, x * z, y * z, z, chart)),
            ))
        };
        let north = across(WithNorthPole, 0.5);
        let south = across(WithSouthPole, 1.0 / 3.0);

        let camera = Point::new(0.0, 0.0, 0.0, 0.0, WithNorthPole);
        let ray = Ray::new(
            0,
            0,
            camera,
            FourVector::new(-1.0, 0.0, 0.0, 0.5 / radius, camera),
        );
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(10_000, 1e9, 0.01, 1e-9),
        );
        let (steps, _) = integrator.integrate(&ray).unwrap();
        assert!(steps.steps.iter().any(|step| step.x.chart == WithSouthPole));

        let mut hits = Vec::new();
        for pair in steps.steps.windows(2) {
            let start = pair[0].in_chart(pair[1].x.chart);
            let segment = Segment::new(&start, &pair[1], &geometry);
            for (name, mesh) in [("north", &north), ("south", &south)] {
                if let Some(hit) = mesh.intersects(&segment, &geometry) {
                    let t = start.x[0] + hit.s * (pair[1].x[0] - start.x[0]);
                    hits.push((name, -t));
                }
            }
        }
        let expected = [
            ("north", 2.0 * 0.5f64.atan() * radius),
            ("south", 2.0 * 3.0f64.atan() * radius),
        ];
        assert_eq!(hits.len(), 2, "{hits:?}");
        for ((name, distance), (expected_name, expected_distance)) in hits.iter().zip(expected) {
            assert_eq!(*name, expected_name);
            assert!((distance - expected_distance).abs() < 1e-6, "{hits:?}");
        }
    }

    #[test]
    fn stereographic_steps_near_the_origin_are_not_carried_into_the_other_chart() {
        use crate::geometry::atlases::Atlas;
        use crate::geometry::atlases::stereographic::StereographicChart::{
            WithNorthPole, WithSouthPole,
        };
        let p = |x, y, z| Point::new(0.0, x, y, z, WithSouthPole);
        // Straddling the origin, starting at it, and passing it at less than the step length.
        for (start, end) in [
            (p(-0.02, 0.0, 0.0), p(0.02, 0.0, 0.0)),
            (p(0.0, 0.0, 0.0), p(0.0, 0.01, 0.0)),
            (p(-0.05, 0.03, 0.0), p(0.05, 0.03, 0.0)),
        ] {
            assert!(!WithSouthPole.carries_segment(&start, &end, WithNorthPole));
            // Within the chart there is nothing to carry.
            assert!(WithSouthPole.carries_segment(&start, &end, WithSouthPole));
        }
        for (start, end) in [
            (p(-0.02, 0.05, 0.0), p(0.02, 0.05, 0.0)),
            (p(0.5, 0.2, 0.1), p(0.6, 0.25, 0.1)),
        ] {
            assert!(WithSouthPole.carries_segment(&start, &end, WithNorthPole));
        }
    }
}
