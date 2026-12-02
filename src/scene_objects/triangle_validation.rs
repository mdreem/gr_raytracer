//! Checks run once per configured triangle at scene setup. They never reject a scene, they warn
//! about triangles that will not render as intended.

use crate::geometry::atlases::Atlas;
use crate::geometry::coordinates::chart::{Chart, GeometryChart};
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::scene_objects::triangles::Triangle;
use log::{debug, warn};
use nalgebra::{Vector3, Vector4};
use std::f64::consts::FRAC_PI_2;

/// Default bound on a triangle's relative flatness deviation d / r (see `flatness_deviation`).
pub const DEFAULT_FLATNESS_TOLERANCE: f64 = 1e-4;
/// Vertices with |sin theta| below this lie where the home chart degenerates; the rotated
/// spherical atlas leaves a chart at the same value.
const POLE_SIN_THETA: f64 = 0.1;
/// Larger azimuth spans make coordinate-flat triangles in polar charts strongly curved.
const MAX_AZIMUTH_SPAN: f64 = FRAC_PI_2;

/// The worst triangle of a check: its index in configuration order, the value of the check and
/// its vertices in the Cartesian view.
#[derive(Debug, Clone, PartialEq)]
pub struct Worst {
    pub index: usize,
    pub value: f64,
    pub vertices: [Vector3<f64>; 3],
}

/// Outcome of one check over all triangles: how many fail and the worst failure.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Check {
    pub failures: usize,
    pub worst: Option<Worst>,
}

impl Check {
    /// Record a failure of triangle `index` with `value`; `worse` says whether it beats the worst
    /// so far.
    fn fail(&mut self, worst: Worst, worse: impl Fn(f64, f64) -> bool) {
        self.failures += 1;
        if self
            .worst
            .as_ref()
            .is_none_or(|w| worse(worst.value, w.value))
        {
            self.worst = Some(worst);
        }
    }
}

/// Per-check results for all triangles of a scene.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TriangleValidation {
    /// Relative flatness deviation d / r above the triangle's tolerance; worst is the largest
    /// ratio of deviation to tolerance, `value` the deviation.
    pub flatness: Check,
    /// A vertex near a pole of a polar home chart; worst is the smallest |sin theta|.
    pub pole: Check,
    /// Azimuth span above pi / 2; worst is the largest span.
    pub azimuth_span: Check,
    /// A vertex or the centroid inside the horizon; worst is the smallest radial coordinate.
    pub horizon: Check,
    /// Touching or crossing a naked singular disc; worst is the smallest distance from the axis
    /// at which the triangle crosses the disc's plane.
    pub singular_disc: Check,
    /// A vertex outside the fundamental domain of a quotient space; worst is the largest depth
    /// outside (see `FundamentalDomain::depth`).
    pub outside_domain: Check,
    /// Suggested factor by which to subdivide the worst flatness failure's edges: the deviation
    /// scales with the square of the edge length.
    pub flatness_refinement: Option<f64>,
}

/// Measurements of one triangle.
#[derive(Debug, Clone, PartialEq)]
pub struct TriangleMeasures {
    /// Flatness deviation d, absolute, in the Cartesian view; on a 3-sphere the geodesic one in
    /// units of the radius (see `geodesic_flatness_deviation`).
    pub deviation: f64,
    /// d / r_c, with r_c the centroid's distance from the origin (at least the longest edge); on
    /// a 3-sphere d itself.
    pub relative_deviation: f64,
    pub min_sin_theta: Option<f64>,
    pub azimuth_span: Option<f64>,
    /// Smallest radial coordinate of the vertices and the centroid, if one is inside the horizon.
    pub inside_horizon: Option<f64>,
    /// Closest approach to the axis where the triangle crosses a naked singular disc's plane, if
    /// within the disc.
    pub singular_disc: Option<f64>,
    /// How far the vertex furthest outside the fundamental domain of a quotient space lies
    /// outside it, if one does. The domain is convex, so a triangle whose vertices are inside is
    /// inside (to within its flatness deviation).
    pub outside_domain: Option<f64>,
}

fn cartesian<C: GeometryChart>(coordinates: &Vector3<f64>, chart: C) -> Vector3<f64> {
    Point::new(0.0, coordinates[0], coordinates[1], coordinates[2], chart)
        .get_spatial_vector_cartesian()
}

/// How far the triangle, flat in its home chart, departs from the triangle that is flat in the
/// Cartesian view through the same vertices: the largest distance, in the Cartesian view, between
/// the home-chart midpoint of an edge (or the centroid) and the Cartesian one.
///
/// To leading order in the edge length L, a coordinate-straight edge deviates from the Cartesian
/// straight edge by a parabola ~ Gamma L^2 s (1 - s) / 2, largest at the midpoint, so every
/// edge of the triangle stays within d of the Cartesian edge. Two triangles sharing an edge but
/// flat in different home charts therefore open a seam of at most d1 + d2 along it, whatever the
/// charts; d = 0 for home charts whose spatial coordinates are the Cartesian view's (Cartesian,
/// Kerr-Schild), whose seams close exactly.
pub fn flatness_deviation<C: GeometryChart>(triangle: &Triangle<C>) -> f64 {
    let home = triangle.home_chart();
    let vertices = triangle.vertices();
    let in_cartesian = vertices.map(|v| cartesian(&v, home));
    let mut deviation: f64 = 0.0;
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        let home_midpoint = cartesian(&((vertices[i] + vertices[j]) / 2.0), home);
        let midpoint = (in_cartesian[i] + in_cartesian[j]) / 2.0;
        deviation = deviation.max((home_midpoint - midpoint).norm());
    }
    let home_centroid = cartesian(&((vertices[0] + vertices[1] + vertices[2]) / 3.0), home);
    let centroid = (in_cartesian[0] + in_cartesian[1] + in_cartesian[2]) / 3.0;
    deviation.max((home_centroid - centroid).norm())
}

/// The flatness deviation where space is a round 3-sphere (see
/// `Geometry::unit_three_sphere_embedding`), which has no flat triangles to compare with: the
/// largest chordal distance, on the unit 3-sphere in R^4, between the home-chart midpoint of an
/// edge (or the centroid) and the geodesic one, the normalised mean of the edge's (the
/// triangle's) vertices. In units of the radius, like the Cartesian view of `HyperSphere`.
///
/// The geodesic triangle through the vertices is the one that great-circle edges, and a face of
/// a polytope inscribed in the sphere, bound. As in flat space the deviation scales with the
/// square of the edge length, so subdividing a geodesic triangle (normalising a barycentric grid
/// of the flat triangle in R^4 onto the sphere) brings it below any tolerance. `None` where space
/// is not a 3-sphere.
pub fn geodesic_flatness_deviation<G: Geometry>(
    geometry: &G,
    triangle: &Triangle<G::Chart>,
) -> Option<f64> {
    let home = triangle.home_chart();
    let vertices = triangle.vertices();
    let on_sphere = |v: &Vector3<f64>| {
        geometry.unit_three_sphere_embedding(&Point::new(0.0, v[0], v[1], v[2], home))
    };
    let embedded = [
        on_sphere(&vertices[0])?,
        on_sphere(&vertices[1])?,
        on_sphere(&vertices[2])?,
    ];
    let mut deviation: f64 = 0.0;
    for indices in [&[0, 1][..], &[1, 2], &[2, 0], &[0, 1, 2]] {
        let n = indices.len() as f64;
        let home_mean = indices.iter().map(|&i| vertices[i]).sum::<Vector3<f64>>() / n;
        let geodesic = indices
            .iter()
            .map(|&i| embedded[i])
            .sum::<Vector4<f64>>()
            .normalize();
        deviation = deviation.max((on_sphere(&home_mean)? - geodesic).norm());
    }
    Some(deviation)
}

/// Smallest distance from the z-axis at which the triangle, flat in the Cartesian view through
/// its vertices, meets the plane z = 0; `None` if it does not. A home-chart triangle departs from
/// it by the flatness deviation at most.
fn closest_approach_in_equatorial_plane(vertices: &[Vector3<f64>; 3]) -> Option<f64> {
    let in_plane: Vec<Vector3<f64>> = if vertices.iter().all(|v| v[2] == 0.0) {
        // In the plane: the closest point of the triangle to the axis.
        return Some(distance_to_origin_2d(vertices));
    } else {
        [(0, 1), (1, 2), (2, 0)]
            .into_iter()
            .filter_map(|(i, j)| {
                let (a, b) = (vertices[i], vertices[j]);
                if a[2] == 0.0 {
                    Some(a)
                } else if (a[2] < 0.0) != (b[2] < 0.0) && b[2] != 0.0 {
                    Some(a + (a[2] / (a[2] - b[2])) * (b - a))
                } else {
                    None
                }
            })
            .collect()
    };
    match in_plane.as_slice() {
        [] => None,
        [p] => Some(p.xy().norm()),
        [p, q, ..] => Some(distance_to_segment_2d(&p.xy(), &q.xy())),
    }
}

fn distance_to_segment_2d(p: &nalgebra::Vector2<f64>, q: &nalgebra::Vector2<f64>) -> f64 {
    let d = q - p;
    let t = if d.norm_squared() > 0.0 {
        (-p.dot(&d) / d.norm_squared()).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p + t * d).norm()
}

/// Distance from the origin to a triangle lying in the plane z = 0.
fn distance_to_origin_2d(vertices: &[Vector3<f64>; 3]) -> f64 {
    let [a, b, c] = vertices.map(|v| v.xy());
    let cross = |p: nalgebra::Vector2<f64>, q: nalgebra::Vector2<f64>| p.x * q.y - p.y * q.x;
    let signs = [cross(b - a, -a), cross(c - b, -b), cross(a - c, -c)];
    if signs.iter().all(|s| *s >= 0.0) || signs.iter().all(|s| *s <= 0.0) {
        return 0.0;
    }
    [(a, b), (b, c), (c, a)]
        .iter()
        .map(|(p, q)| distance_to_segment_2d(p, q))
        .fold(f64::INFINITY, f64::min)
}

pub fn measure<G: Geometry>(geometry: &G, triangle: &Triangle<G::Chart>) -> TriangleMeasures {
    let home = triangle.home_chart();
    let vertices = triangle.vertices();
    let in_cartesian = vertices.map(|v| cartesian(&v, home));
    let centroid = (in_cartesian[0] + in_cartesian[1] + in_cartesian[2]) / 3.0;
    let longest_edge = [(0, 1), (1, 2), (2, 0)]
        .iter()
        .map(|&(i, j)| (in_cartesian[i] - in_cartesian[j]).norm())
        .fold(0.0, f64::max);
    // On a 3-sphere the deviation is already relative to its radius.
    let (deviation, relative_deviation) = match geodesic_flatness_deviation(geometry, triangle) {
        Some(deviation) => (deviation, deviation),
        None => {
            let deviation = flatness_deviation(triangle);
            (deviation, deviation / centroid.norm().max(longest_edge))
        }
    };

    let min_sin_theta = home.polar_angle_index().map(|index| {
        vertices
            .iter()
            .map(|v| v[index - 1].sin().abs())
            .fold(f64::INFINITY, f64::min)
    });
    let azimuth_span = home.azimuth_index().map(|index| {
        let phis = vertices.map(|v| v[index - 1]);
        phis.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b))
            - phis.iter().fold(f64::INFINITY, |a, &b| a.min(b))
    });

    // The geometry's horizon test and radial coordinate expect its integration chart.
    let home_centroid = (vertices[0] + vertices[1] + vertices[2]) / 3.0;
    let points = [vertices[0], vertices[1], vertices[2], home_centroid].map(|v| {
        let point = Point::new(0.0, v[0], v[1], v[2], home);
        point
            .chart
            .transition_point(&point, geometry.integration_chart(&point))
    });
    let inside_horizon = points.iter().any(|p| geometry.inside_horizon(p)).then(|| {
        points
            .iter()
            .map(|p| geometry.get_radial_coordinate(p))
            .fold(f64::INFINITY, f64::min)
    });
    let singular_disc = geometry.singular_disc_radius().and_then(|radius| {
        closest_approach_in_equatorial_plane(&in_cartesian).filter(|rho| *rho <= radius)
    });

    let outside_domain = geometry.quotient().and_then(|quotient| {
        let outside = vertices
            .iter()
            .map(|v| {
                -quotient
                    .domain()
                    .depth(&quotient.embed(&Point::new(0.0, v[0], v[1], v[2], home)))
            })
            .fold(f64::NEG_INFINITY, f64::max);
        (outside > 0.0).then_some(outside)
    });

    TriangleMeasures {
        deviation,
        relative_deviation,
        min_sin_theta,
        azimuth_span,
        inside_horizon,
        singular_disc,
        outside_domain,
    }
}

/// Run all checks on `triangles` (with their flatness tolerances), in configuration order.
pub fn validate<G: Geometry>(
    geometry: &G,
    triangles: &[(Triangle<G::Chart>, f64)],
) -> TriangleValidation {
    let mut validation = TriangleValidation::default();
    let mut worst_flatness_ratio = 0.0;
    for (index, (triangle, tolerance)) in triangles.iter().enumerate() {
        let measures = measure(geometry, triangle);
        debug!(
            "Triangle {index} in {:?}: {measures:?}",
            triangle.home_chart()
        );
        let vertices = triangle
            .vertices()
            .map(|v| cartesian(&v, triangle.home_chart()));
        let worst = |value| Worst {
            index,
            value,
            vertices,
        };
        let ratio = measures.relative_deviation / tolerance;
        if ratio > 1.0 {
            validation
                .flatness
                .fail(worst(measures.relative_deviation), |_, _| {
                    ratio > worst_flatness_ratio
                });
            if ratio > worst_flatness_ratio {
                worst_flatness_ratio = ratio;
                validation.flatness_refinement = Some(ratio.sqrt());
            }
        }
        if let Some(sin_theta) = measures.min_sin_theta.filter(|s| *s < POLE_SIN_THETA) {
            validation.pole.fail(worst(sin_theta), |a, b| a < b);
        }
        if let Some(span) = measures.azimuth_span.filter(|s| *s > MAX_AZIMUTH_SPAN) {
            validation.azimuth_span.fail(worst(span), |a, b| a > b);
        }
        if let Some(r) = measures.inside_horizon {
            validation.horizon.fail(worst(r), |a, b| a < b);
        }
        if let Some(rho) = measures.singular_disc {
            validation.singular_disc.fail(worst(rho), |a, b| a < b);
        }
        if let Some(outside) = measures.outside_domain {
            validation.outside_domain.fail(worst(outside), |a, b| a > b);
        }
    }
    validation
}

impl TriangleValidation {
    #[cfg(test)]
    pub fn has_warnings(&self) -> bool {
        [
            &self.flatness,
            &self.pole,
            &self.azimuth_span,
            &self.horizon,
            &self.singular_disc,
            &self.outside_domain,
        ]
        .iter()
        .any(|check| check.failures > 0)
    }

    /// One warning per failing check.
    pub fn log(&self) {
        let report = |check: &Check, what: &str, value: &str, hint: String| {
            if let Some(worst) = &check.worst {
                warn!(
                    "{} triangle(s) {what}; worst: triangle {} with {value} {:.3e}, vertices {:?}{hint}",
                    check.failures,
                    worst.index,
                    worst.value,
                    worst.vertices.map(|v| [v.x, v.y, v.z]),
                );
            }
        };
        report(
            &self.flatness,
            "deviate from flat in the Cartesian view (from geodesic, on a 3-sphere) beyond \
             their flatness tolerance (seams between home charts open by up to the sum of two \
             deviations)",
            "relative deviation",
            self.flatness_refinement
                .map(|f| format!("; subdivide its edges by about {f:.1}"))
                .unwrap_or_default(),
        );
        report(
            &self.pole,
            "have a vertex near a pole of their home chart; pick a home chart without a pole there \
             (a rotated spherical chart, or KerrSchild for Kerr)",
            "|sin theta|",
            String::new(),
        );
        report(
            &self.azimuth_span,
            "span more than pi/2 in azimuth; subdivide them",
            "span",
            String::new(),
        );
        report(
            &self.horizon,
            "reach inside the horizon, which no ray returns from",
            "radial coordinate",
            String::new(),
        );
        report(
            &self.singular_disc,
            "touch or cross the singular disc r = 0",
            "distance from the axis",
            String::new(),
        );
        report(
            &self.outside_domain,
            "reach outside the fundamental domain of the quotient space; a ray meets copies of \
             them only in the copies of the domain it passes through, so near the domain's edges \
             some are missed: move them inside",
            "distance outside",
            String::new(),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::atlases::spherical::SphericalChart;
    use crate::geometry::coordinates::cartesian::CartesianChart;
    use crate::geometry::coordinates::spherical::RotatedSpherical;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::geometry::spacetimes::kerr::Kerr;
    use crate::geometry::spacetimes::schwarzschild::Schwarzschild;

    fn rotated(rotation: f64) -> SphericalChart {
        SphericalChart::Rotated(RotatedSpherical { rotation })
    }

    /// The triangle through the given Cartesian vertices, flat in `chart`.
    fn triangle_in<C: GeometryChart>(chart: C, vertices: [Vector3<f64>; 3]) -> Triangle<C> {
        Triangle::new(
            vertices.map(|v| {
                C::point_from_cartesian(chart, &Point::new_cartesian(0.0, v[0], v[1], v[2]))
            }),
        )
        .unwrap()
    }

    /// Triangle of size `size` around `centre`, oblique to the coordinate directions.
    fn around(centre: Vector3<f64>, size: f64) -> [Vector3<f64>; 3] {
        [
            centre + size * Vector3::new(0.5, -0.4, 0.1),
            centre + size * Vector3::new(-0.3, 0.6, -0.2),
            centre + size * Vector3::new(-0.2, -0.3, 0.5),
        ]
    }

    fn distance_to_segment(p: &Vector3<f64>, a: &Vector3<f64>, b: &Vector3<f64>) -> f64 {
        let d = b - a;
        let t = ((p - a).dot(&d) / d.norm_squared()).clamp(0.0, 1.0);
        (a + t * d - p).norm()
    }

    /// Independent estimate of how far the edges bend away from the Cartesian edges: each edge
    /// sampled densely in the home chart, mapped to the Cartesian view and compared with the
    /// straight Cartesian segment between its ends.
    fn sampled_edge_deviation<C: GeometryChart>(triangle: &Triangle<C>) -> f64 {
        let home = triangle.home_chart();
        let v = triangle.vertices();
        let mut deviation: f64 = 0.0;
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let (a, b) = (cartesian(&v[i], home), cartesian(&v[j], home));
            for k in 0..=1000 {
                let t = k as f64 / 1000.0;
                let p = cartesian(&(v[i] + t * (v[j] - v[i])), home);
                deviation = deviation.max(distance_to_segment(&p, &a, &b));
            }
        }
        deviation
    }

    #[test]
    fn coarse_polar_triangles_are_flagged_with_their_deviation() {
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let centre = Vector3::new(4.0, 3.0, 0.5);
        let coarse = triangle_in(rotated(0.0), around(centre, 1.0));
        let d = flatness_deviation(&coarse);
        let sampled = sampled_edge_deviation(&coarse);
        println!("coarse: d = {d:e}, sampled edge deviation {sampled:e}");
        // The edges bulge most at their midpoints, where d measures them.
        assert!(d > 0.999 * sampled && d < 1.5 * sampled);

        // The deviation scales with the square of the size.
        let half = triangle_in(rotated(0.0), around(centre, 0.5));
        let ratio = d / flatness_deviation(&half);
        println!("halving the size divides d by {ratio}");
        assert!((3.5..4.5).contains(&ratio));

        let validation = validate(&geometry, &[(coarse, DEFAULT_FLATNESS_TOLERANCE)]);
        let measures = measure(&geometry, &triangle_in(rotated(0.0), around(centre, 1.0)));
        assert_eq!(validation.flatness.failures, 1);
        let worst = validation.flatness.worst.unwrap();
        assert_eq!(worst.index, 0);
        assert_eq!(worst.value, measures.relative_deviation);
        assert_eq!(
            validation.flatness_refinement,
            Some((measures.relative_deviation / DEFAULT_FLATNESS_TOLERANCE).sqrt())
        );
    }

    #[test]
    fn fine_polar_triangles_pass() {
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let fine = triangle_in(rotated(0.0), around(Vector3::new(4.0, 3.0, 0.5), 0.02));
        let measures = measure(&geometry, &fine);
        assert!(measures.relative_deviation < DEFAULT_FLATNESS_TOLERANCE);
        assert!(!validate(&geometry, &[(fine, DEFAULT_FLATNESS_TOLERANCE)]).has_warnings());
    }

    /// Kerr-Schild coordinates are the Cartesian view of Kerr, so triangles flat there are flat
    /// in the view, exactly; Boyer-Lindquist ones are not.
    #[test]
    fn cartesian_like_home_charts_are_exactly_flat() {
        let vertices = around(Vector3::new(4.0, 3.0, 0.5), 1.0);
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        assert_eq!(
            flatness_deviation(&triangle_in(kerr.kerr_schild_chart(), vertices)),
            0.0
        );
        assert_eq!(
            flatness_deviation(&triangle_in(CartesianChart::Cartesian, vertices)),
            0.0
        );
        let bl = crate::geometry::atlases::kerr::KerrChart::BoyerLindquist(
            crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData { a: 0.5, r_s: 1.0 },
        );
        assert!(flatness_deviation(&triangle_in(bl, vertices)) > 1e-3);
    }

    /// Two triangles sharing an edge but flat in different home charts: the seam along the
    /// edge stays within the sum of their deviations.
    #[test]
    fn seams_between_home_charts_stay_within_the_summed_deviations() {
        let (p, q) = (Vector3::new(4.0, 2.0, 1.0), Vector3::new(3.0, 3.2, 1.8));
        let a = triangle_in(rotated(0.0), [p, q, Vector3::new(4.5, 3.0, 0.2)]);
        let b = triangle_in(rotated(90.0), [q, p, Vector3::new(3.0, 2.0, 2.5)]);
        let edge = |triangle: &Triangle<SphericalChart>, i: usize, j: usize| {
            let v = triangle.vertices();
            (0..=2000)
                .map(|k| {
                    let t = k as f64 / 2000.0;
                    cartesian(&(v[i] + t * (v[j] - v[i])), triangle.home_chart())
                })
                .collect::<Vec<_>>()
        };
        let (edge_a, edge_b) = (edge(&a, 0, 1), edge(&b, 1, 0));
        let gap = edge_a
            .iter()
            .map(|x| {
                edge_b
                    .windows(2)
                    .map(|w| distance_to_segment(x, &w[0], &w[1]))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max);
        let bound = flatness_deviation(&a) + flatness_deviation(&b);
        println!("seam gap {gap:e}, bound {bound:e}");
        assert!(gap <= bound);
        assert!(gap > 0.1 * bound, "the bound should not be vacuous");
    }

    #[test]
    fn vertices_near_a_pole_of_the_home_chart_are_flagged() {
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let vertices = around(Vector3::new(0.2, 0.1, 6.0), 0.5);
        let unrotated = validate(&geometry, &[(triangle_in(rotated(0.0), vertices), 1.0)]);
        assert_eq!(unrotated.pole.failures, 1);
        assert!(unrotated.pole.worst.unwrap().value < POLE_SIN_THETA);
        let rotated = validate(&geometry, &[(triangle_in(rotated(90.0), vertices), 1.0)]);
        assert_eq!(rotated.pole.failures, 0);
    }

    #[test]
    fn wide_azimuth_spans_are_flagged() {
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let wide = [
            Vector3::new(6.0, 0.0, 0.0),
            Vector3::new(-3.0, 5.0, 0.5),
            Vector3::new(3.0, 5.0, -0.5),
        ];
        let validation = validate(&geometry, &[(triangle_in(rotated(0.0), wide), 1.0)]);
        assert_eq!(validation.azimuth_span.failures, 1);
        assert!(validation.azimuth_span.worst.unwrap().value > MAX_AZIMUTH_SPAN);
        let narrow = around(Vector3::new(4.0, 3.0, 0.5), 1.0);
        let validation = validate(&geometry, &[(triangle_in(rotated(0.0), narrow), 1.0)]);
        assert_eq!(validation.azimuth_span.failures, 0);
    }

    #[test]
    fn triangles_reaching_inside_the_horizon_are_flagged() {
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let inside = around(Vector3::new(1.2, 0.5, 0.3), 1.0);
        let validation = validate(&geometry, &[(triangle_in(rotated(0.0), inside), 1.0)]);
        assert_eq!(validation.horizon.failures, 1);
        assert!(validation.horizon.worst.unwrap().value <= 2.0);

        let kerr = Kerr::new(1.0, 0.4, 1e-4);
        let chart = kerr.kerr_schild_chart();
        let validation = validate(
            &kerr,
            &[(triangle_in(chart, around(Vector3::zeros(), 1.0)), 1.0)],
        );
        assert_eq!(validation.horizon.failures, 1);
        let outside = around(Vector3::new(4.0, 3.0, 0.5), 1.0);
        let validation = validate(&kerr, &[(triangle_in(chart, outside), 1.0)]);
        assert!(!validation.has_warnings());
    }

    #[test]
    fn triangles_touching_a_naked_singular_disc_are_flagged() {
        let naked = Kerr::new(1.0, 0.8, 1e-4);
        let chart = naked.kerr_schild_chart();
        // Crossing z = 0 at a distance of about 0.5 from the axis, inside the disc of radius 0.8.
        let crossing = [
            Vector3::new(0.5, -0.3, -0.5),
            Vector3::new(0.5, 0.3, -0.5),
            Vector3::new(0.5, 0.0, 0.5),
        ];
        let validation = validate(&naked, &[(triangle_in(chart, crossing), 1.0)]);
        assert_eq!(validation.singular_disc.failures, 1);
        let rho = validation.singular_disc.worst.unwrap().value;
        assert!((rho - 0.5).abs() < 1e-12);
        // The same triangle further out misses the disc, and sub-extremal Kerr has none.
        let outside = crossing.map(|v| v + Vector3::new(1.0, 0.0, 0.0));
        let validation = validate(&naked, &[(triangle_in(chart, outside), 1.0)]);
        assert_eq!(validation.singular_disc.failures, 0);
        let kerr = Kerr::new(1.0, 0.4, 1e-4);
        let far = crossing.map(|v| 4.0 * v);
        let validation = validate(&kerr, &[(triangle_in(kerr.kerr_schild_chart(), far), 1.0)]);
        assert_eq!(validation.singular_disc.failures, 0);
    }

    #[test]
    fn euclidean_triangles_have_nothing_to_warn_about() {
        let triangle = triangle_in(CartesianChart::Cartesian, around(Vector3::zeros(), 3.0));
        let validation = validate(
            &EuclideanSpace::new(),
            &[(triangle, DEFAULT_FLATNESS_TOLERANCE)],
        );
        assert!(!validation.has_warnings());
    }

    /// Points of the unit 3-sphere at the given angles from the north pole: a regular geodesic
    /// triangle with edges of `edge` radians around the point at `distance` from the pole.
    fn geodesic_triangle(distance: f64, edge: f64) -> [Vector4<f64>; 3] {
        let centre = Vector4::new(distance.cos(), distance.sin(), 0.0, 0.0);
        // Orthonormal tangent directions at the centre.
        let (e1, e2) = (
            Vector4::new(0.0, 0.0, 1.0, 0.0),
            Vector4::new(0.0, 0.0, 0.0, 1.0),
        );
        let circumradius = (edge / 2.0).sin().asin() / (std::f64::consts::PI / 3.0).sin();
        [0.0, 2.0, 4.0].map(|k: f64| {
            let angle = k * std::f64::consts::PI / 3.0 + 0.3;
            let direction = angle.cos() * e1 + angle.sin() * e2;
            circumradius.cos() * centre + circumradius.sin() * direction
        })
    }

    /// The triangle through the given points of the unit 3-sphere, flat in its automatic
    /// stereographic chart.
    fn stereographic_triangle(
        points: [Vector4<f64>; 3],
    ) -> Triangle<crate::geometry::atlases::stereographic::StereographicChart> {
        use crate::geometry::atlases::stereographic::StereographicChart::{
            WithNorthPole, WithSouthPole,
        };
        let centroid: Vector4<f64> = points.iter().sum();
        let chart = if centroid[0] >= 0.0 {
            WithNorthPole
        } else {
            WithSouthPole
        };
        let sign = if chart == WithNorthPole { 1.0 } else { -1.0 };
        Triangle::new(points.map(|x| {
            let u = Vector3::new(x[1], x[2], x[3]) / (1.0 + sign * x[0]);
            Point::new(0.0, u[0], u[1], u[2], chart)
        }))
        .unwrap()
    }

    /// On the 3-sphere triangles are compared with geodesic triangles, relative to the radius:
    /// the deviation of a coordinate-flat triangle scales with the square of its size, so coarse
    /// triangles warn and subdivided ones pass, in both charts.
    #[test]
    fn three_sphere_triangles_are_compared_with_geodesic_triangles() {
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        let geometry = HyperSphere { radius: 3.0 };
        for distance in [0.4, 1.3, 2.2, 2.9] {
            let coarse = stereographic_triangle(geodesic_triangle(distance, 0.6));
            let d = geodesic_flatness_deviation(&geometry, &coarse).unwrap();
            let half = stereographic_triangle(geodesic_triangle(distance, 0.3));
            let ratio = d / geodesic_flatness_deviation(&geometry, &half).unwrap();
            println!("distance {distance}: d = {d:e}, halving divides it by {ratio}");
            assert!((3.5..4.5).contains(&ratio));
            let measures = measure(&geometry, &coarse);
            assert_eq!(measures.deviation, d);
            assert_eq!(measures.relative_deviation, d);

            let validation = validate(&geometry, &[(coarse, DEFAULT_FLATNESS_TOLERANCE)]);
            assert_eq!(validation.flatness.failures, 1);
            let fine = stereographic_triangle(geodesic_triangle(distance, 0.01));
            assert!(!validate(&geometry, &[(fine, DEFAULT_FLATNESS_TOLERANCE)]).has_warnings());
        }
    }

    /// The geodesic deviation is the distance on the sphere from the geodesic edge: sampling
    /// the coordinate-straight edges densely finds the same maximum at the midpoints.
    #[test]
    fn geodesic_deviation_matches_the_sampled_distance_from_the_great_circles() {
        use crate::geometry::spacetimes::hypersphere::{HyperSphere, unit_embedding};
        let geometry = HyperSphere { radius: 1.0 };
        let triangle = stereographic_triangle(geodesic_triangle(1.0, 0.5));
        let (home, v) = (triangle.home_chart(), triangle.vertices());
        let embed = |u: Vector3<f64>| unit_embedding(&Point::new(0.0, u[0], u[1], u[2], home));
        let mut sampled: f64 = 0.0;
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let (a, b) = (embed(v[i]), embed(v[j]));
            // The great circle through a and b is the unit circle of the plane they span: the
            // nearest point of it is the normalised projection onto that plane.
            let e1 = a;
            let e2 = (b - a.dot(&b) * a).normalize();
            for k in 0..=1000 {
                let p = embed(v[i] + (k as f64 / 1000.0) * (v[j] - v[i]));
                let in_plane = p.dot(&e1) * e1 + p.dot(&e2) * e2;
                sampled = sampled.max((p - in_plane.normalize()).norm());
            }
        }
        let d = geodesic_flatness_deviation(&geometry, &triangle).unwrap();
        println!("d = {d:e}, sampled edge deviation {sampled:e}");
        assert!(d >= 0.999 * sampled && d < 1.5 * sampled);
    }

    #[test]
    fn flat_spaces_have_no_geodesic_reference() {
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let triangle = triangle_in(
            kerr.kerr_schild_chart(),
            around(Vector3::new(4.0, 3.0, 0.5), 1.0),
        );
        assert_eq!(geodesic_flatness_deviation(&kerr, &triangle), None);
    }

    /// In a quotient space a triangle reaching outside the fundamental domain warns, with how
    /// far its worst vertex lies outside; triangles inside, even touching a wall, do not.
    #[test]
    fn triangles_outside_the_fundamental_domain_are_flagged() {
        use crate::geometry::quotient::QuotientSpace;
        use crate::geometry::spacetimes::flat_quotient::FlatQuotientKind;
        let geometry = QuotientSpace::flat(
            FlatQuotientKind::HalfTurn,
            2.0,
            Vector3::new(0.0, 1.0, 0.0),
            16.0,
        );
        let cartesian = CartesianChart::Cartesian;
        let inside = triangle_in(cartesian, around(Vector3::new(0.3, 1.2, -0.4), 0.5));
        let touching = triangle_in(
            cartesian,
            [
                Vector3::new(1.0, 1.0, 0.0),
                Vector3::new(0.5, 0.0, 0.0),
                Vector3::new(0.5, 1.0, 1.0),
            ],
        );
        let outside = triangle_in(cartesian, around(Vector3::new(0.9, 0.2, 0.9), 0.5));
        assert_eq!(measure(&geometry, &inside).outside_domain, None);
        assert_eq!(measure(&geometry, &touching).outside_domain, None);
        let validation = validate(
            &geometry,
            &[(inside, 1e-4), (touching, 1e-4), (outside.clone(), 1e-4)],
        );
        assert_eq!(validation.outside_domain.failures, 1);
        let worst = validation.outside_domain.worst.as_ref().unwrap();
        assert_eq!(worst.index, 2);
        // Vertex (0.9, 0.2, 0.9) + 0.5 (0.5, -0.4, 0.1) is 0.15 beyond the face x = 1.
        assert!((worst.value - 0.15).abs() < 1e-12, "{}", worst.value);
        assert!(validation.has_warnings());
        assert_eq!(
            measure(&EuclideanSpace::new(), &outside).outside_domain,
            None
        );
    }
}
