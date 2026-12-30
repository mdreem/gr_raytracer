//! Hyperbolic closed universes: hyperbolic space modulo a group of its isometries, with a
//! regular polyhedron around the origin as the fundamental domain (see `geometry::quotient`).
//!
//! Faces and pairings live on the hyperboloid model (see `hyperbolic::hyperboloid`): the face at
//! distance r from the origin along the unit vector a is the hyperplane of the points X with
//! <X, N> = 0, N = (sinh r, cosh r a), <., .> the Minkowski product; <X, N> is the sinh of the
//! distance of X from the face's plane, positive on the origin's side.

use crate::geometry::quotient::{Face, FundamentalDomain, QuotientSpace};
use crate::geometry::spacetimes::hyperbolic::{Hyperbolic, boost, rotation};
use nalgebra::{Matrix4, Vector3, Vector4};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Deserialize, Serialize, Debug, PartialEq, Clone, Copy)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum HyperbolicQuotientKind {
    /// The Seifert-Weber space: the regular hyperbolic dodecahedron with dihedral angles of 72
    /// degrees, five around each edge, opposite faces glued with three tenths of a turn. One face
    /// faces +z, and the planes x = 0 and y = 0 cut it symmetrically, as the Poincare space's.
    SeifertWeber,
    /// Hyperbolic space tiled by right-angled dodecahedra, the honeycomb {5,3,4}: the regular
    /// dodecahedron with dihedral angles of 90 degrees, eight around each vertex like cubes, each
    /// face a mirror. Not a manifold but a kaleidoscope: the copies across the faces are mirror
    /// images, and together they tile all of hyperbolic space. The axes are as `SeifertWeber`'s.
    RightAngledDodecahedra,
}

/// The distance from the centre to the faces of the regular dodecahedron with dihedral angle
/// `dihedral`: adjacent faces' normals N_1, N_2 meet at the angle between the face axes, theta
/// with cos theta = 1 / sqrt 5, and cos(dihedral) = <N_1, N_2> = sinh^2 r - cosh^2 r cos theta.
pub fn dodecahedron_inradius(dihedral: f64) -> f64 {
    let cos_theta = 1.0 / 5.0f64.sqrt();
    ((1.0 + dihedral.cos()) / (1.0 - cos_theta)).sqrt().acosh()
}

/// The 12 unit vectors towards the faces of the dodecahedron (the vertices of an icosahedron),
/// turned so that one of them is +z, as `spherical_quotient::group` turns I*.
pub fn dodecahedron_axes() -> Vec<Vector3<f64>> {
    let phi = std::f64::consts::GOLDEN_RATIO;
    let mut axes = Vec::new();
    for (a, b) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
        axes.push(Vector3::new(0.0, a, b / phi));
        axes.push(Vector3::new(a / phi, 0.0, b));
        axes.push(Vector3::new(a, b / phi, 0.0));
    }
    let towards = Vector3::new(0.0, 1.0, 1.0 / phi);
    let turn =
        nalgebra::Rotation3::from_axis_angle(&Vector3::x_axis(), towards.angle(&Vector3::z()));
    axes.into_iter().map(|a| turn * a.normalize()).collect()
}

/// The dodecahedron with inradius `inradius`, each face glued to the opposite one by the
/// translation along its axis by twice the inradius after the turn by `twist` about the axis.
pub fn twisted_dodecahedron(inradius: f64, twist: f64) -> FundamentalDomain {
    let axes = dodecahedron_axes();
    let faces = axes
        .iter()
        .map(|a| {
            let n = Vector4::new(
                inradius.sinh(),
                inradius.cosh() * a[0],
                inradius.cosh() * a[1],
                inradius.cosh() * a[2],
            );
            Face {
                // n . X with the Euclidean product is -<X, N>.
                normal: Vector4::new(-n[0], n[1], n[2], n[3]),
                pairing: boost(a, -2.0 * inradius) * rotation(a, twist),
                paired_face: axes
                    .iter()
                    .position(|b| (a + b).norm() < 1e-12)
                    .expect("the axes come in opposite pairs"),
            }
        })
        .collect();
    FundamentalDomain::new(faces).expect("opposite faces' gluings are inverse to each other")
}

/// The dodecahedron with inradius `inradius`, each face glued to itself by the reflection in its
/// plane. The copies tile hyperbolic space only if the dihedral angle divides 180 degrees.
pub fn mirrored_dodecahedron(inradius: f64) -> FundamentalDomain {
    let faces = dodecahedron_axes()
        .iter()
        .enumerate()
        .map(|(index, a)| {
            // The face's plane has the unit normal N with <N, N> = 1, and <X, N> is the product
            // of X with the face's Euclidean `normal`, so the reflection X - 2 <X, N> N is
            // I - 2 N normal^T.
            let n = Vector4::new(
                inradius.sinh(),
                inradius.cosh() * a[0],
                inradius.cosh() * a[1],
                inradius.cosh() * a[2],
            );
            let normal = Vector4::new(-n[0], n[1], n[2], n[3]);
            Face {
                normal,
                pairing: Matrix4::identity() - 2.0 * n * normal.transpose(),
                paired_face: index,
            }
        })
        .collect();
    FundamentalDomain::new(faces).expect("reflections are their own inverses")
}

/// The right-angled dodecahedron's domain, every face a mirror.
pub fn right_angled_dodecahedra() -> FundamentalDomain {
    mirrored_dodecahedron(dodecahedron_inradius(PI / 2.0))
}

/// The Seifert-Weber space's domain: dihedral angle 2 pi / 5, twist three tenths of a turn
/// (counterclockwise about the outward axis of the face a ray leaves through).
pub fn seifert_weber() -> FundamentalDomain {
    twisted_dodecahedron(dodecahedron_inradius(2.0 * PI / 5.0), 3.0 * PI / 5.0)
}

/// Rays travel this far, in units of R, by default. Copies shrink as e^-d, so a figure inside the
/// domain is smaller than a pixel well before; and neighbouring geodesics separate as e^d, so
/// much farther an integration error of 1e-9 would grow to the size of the objects and the image
/// would no longer converge.
pub const DEFAULT_MAX_DISTANCE: f64 = 12.0;

impl QuotientSpace<Hyperbolic> {
    pub fn hyperbolic(
        kind: HyperbolicQuotientKind,
        radius: f64,
        max_distance: Option<f64>,
    ) -> QuotientSpace<Hyperbolic> {
        QuotientSpace {
            cover: Hyperbolic {
                radius,
                escape_distance: f64::INFINITY,
            },
            domain: match kind {
                HyperbolicQuotientKind::SeifertWeber => seifert_weber(),
                HyperbolicQuotientKind::RightAngledDodecahedra => right_angled_dodecahedra(),
            },
            max_distance: max_distance.unwrap_or(DEFAULT_MAX_DISTANCE * radius),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::atlases::poincare_ball::PoincareBallChart;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::geometry::{Geometry, InnerProduct};
    use crate::geometry::point::Point;
    use crate::geometry::quotient::{CoverSpace, Quotient, testing};
    use crate::geometry::spacetimes::hyperbolic::{ball, conformal_factor, hyperboloid, minkowski};
    use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator, Step};
    use crate::rendering::light::color::Color;
    use crate::rendering::ray::Ray;
    use crate::rendering::texture::CheckerMapper;
    use crate::scene_objects::objects::Objects;
    use crate::scene_objects::triangles::{Triangle, TriangleMesh};
    use std::sync::Arc;

    const RADIUS: f64 = 1.0;
    const ORIGIN: Vector4<f64> = Vector4::new(1.0, 0.0, 0.0, 0.0);

    fn distance(a: &Vector4<f64>, b: &Vector4<f64>) -> f64 {
        minkowski(a, b).max(1.0).acosh()
    }

    /// The point at normal coordinates `v` around the origin.
    fn exp(v: &Vector3<f64>) -> Vector4<f64> {
        let r = v.norm();
        if r == 0.0 {
            return ORIGIN;
        }
        let s = r.sinh() / r;
        Vector4::new(r.cosh(), s * v[0], s * v[1], s * v[2])
    }

    fn log(x: &Vector4<f64>) -> Vector3<f64> {
        let spatial = Vector3::new(x[1], x[2], x[3]);
        let norm = spatial.norm();
        if norm == 0.0 {
            return Vector3::zeros();
        }
        spatial * (x[0].max(1.0).acosh() / norm)
    }

    /// SplitMix64, as in the triangle tests.
    struct Random(u64);

    impl Random {
        fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^= z >> 31;
            lo + (hi - lo) * (z >> 11) as f64 / (1u64 << 53) as f64
        }

        fn unit(&mut self) -> Vector3<f64> {
            loop {
                let v = Vector3::new(
                    self.uniform(-1.0, 1.0),
                    self.uniform(-1.0, 1.0),
                    self.uniform(-1.0, 1.0),
                );
                if (0.01..1.0).contains(&v.norm_squared()) {
                    return v.normalize();
                }
            }
        }
    }

    fn space(max_distance: f64) -> QuotientSpace<Hyperbolic> {
        space_of(HyperbolicQuotientKind::SeifertWeber, max_distance)
    }

    fn space_of(kind: HyperbolicQuotientKind, max_distance: f64) -> QuotientSpace<Hyperbolic> {
        QuotientSpace::hyperbolic(kind, RADIUS, Some(max_distance))
    }

    fn axis(face: &Face) -> Vector3<f64> {
        Vector3::new(face.normal[1], face.normal[2], face.normal[3]).normalize()
    }

    /// The inward unit normal N of a face, <X, N> >= 0 inside.
    fn inward(face: &Face) -> Vector4<f64> {
        Vector4::new(
            -face.normal[0],
            face.normal[1],
            face.normal[2],
            face.normal[3],
        )
    }

    /// The vertices of the domain: where three faces meet.
    fn vertices(domain: &FundamentalDomain) -> Vec<Vector4<f64>> {
        let faces = domain.faces();
        let mut found: Vec<Vector4<f64>> = Vec::new();
        for i in 0..faces.len() {
            for j in i + 1..faces.len() {
                for k in j + 1..faces.len() {
                    let m = nalgebra::Matrix3x4::from_rows(&[
                        faces[i].normal.transpose(),
                        faces[j].normal.transpose(),
                        faces[k].normal.transpose(),
                    ]);
                    let svd = m.transpose().svd(true, false);
                    let Some(u) = svd.u else { continue };
                    if svd.singular_values.min() < 1e-9 {
                        continue;
                    }
                    let mut v = Vector4::new(1.0, 0.1, 0.2, 0.3);
                    for c in 0..3 {
                        v -= u.column(c).dot(&v) * u.column(c);
                    }
                    // A point of the hyperboloid, if the line is timelike.
                    let norm = minkowski(&v, &v);
                    if norm <= 0.0 {
                        continue;
                    }
                    let v = v * v[0].signum() / norm.sqrt();
                    if domain.depth(&v) > -1e-10 && !found.iter().any(|f| (f - v).norm() < 1e-9) {
                        found.push(v);
                    }
                }
            }
        }
        found
    }

    /// The regular dodecahedron with dihedral angles of 72 degrees has inradius 0.996384 R; its
    /// adjacent faces meet at 72 degrees, one faces +z, and it has 20 vertices.
    #[test]
    fn the_seifert_weber_domain_is_a_dodecahedron_with_right_dihedral_angles() {
        let r = dodecahedron_inradius(2.0 * PI / 5.0);
        assert!((r - 0.996_384).abs() < 1e-6, "{r}");
        let domain = seifert_weber();
        assert_eq!(domain.faces().len(), 12);
        assert!((domain.depth(&ORIGIN) - r.sinh()).abs() < 1e-12);
        assert!(
            domain
                .faces()
                .iter()
                .any(|f| (axis(f) - Vector3::z()).norm() < 1e-12)
        );
        let corners = vertices(&domain);
        assert_eq!(corners.len(), 20);
        let circumradius = distance(&corners[0], &ORIGIN);
        assert!(
            corners
                .iter()
                .all(|c| (distance(c, &ORIGIN) - circumradius).abs() < 1e-9)
        );
        println!("inradius {r}, circumradius {circumradius}");
    }

    /// Each pairing is a Lorentz transformation that maps its face onto the paired face and
    /// points just beyond it just inside.
    #[test]
    fn pairings_are_isometries_from_each_face_onto_its_pair() {
        let eta = Matrix4::from_diagonal(&Vector4::new(1.0, -1.0, -1.0, -1.0));
        let mut random = Random(5);
        let domain = seifert_weber();
        for face in domain.faces() {
            let m = face.pairing;
            assert!((m.transpose() * eta * m - eta).norm() < 1e-12);
            assert!((m.determinant() - 1.0).abs() < 1e-12 && m[(0, 0)] > 0.0);
            let paired = &domain.faces()[face.paired_face];
            let n = inward(face);
            let mut checked = 0;
            while checked < 20 {
                // A point of the face: along the geodesic from the origin until it meets the
                // face's plane, if it meets it inside the domain.
                let d = random.unit();
                let direction = Vector4::new(0.0, d[0], d[1], d[2]);
                // <cosh s O + sinh s D, N> = 0.
                let along = (minkowski(&ORIGIN, &n) / minkowski(&direction, &n)).atanh();
                if !(along.is_finite() && along > 0.0) {
                    continue;
                }
                let on_face = along.cosh() * ORIGIN - along.sinh() * direction;
                let on_face = if minkowski(&on_face, &n).abs() < 1e-9 {
                    on_face
                } else {
                    along.cosh() * ORIGIN + along.sinh() * direction
                };
                if minkowski(&on_face, &n).abs() > 1e-9 || domain.depth(&on_face) < -1e-12 {
                    continue;
                }
                checked += 1;
                let image = m * on_face;
                assert!(minkowski(&image, &inward(paired)).abs() < 1e-9);
                assert!(domain.depth(&image) > -1e-9);
                let beyond = (along + 1e-4).cosh() * ORIGIN
                    + (along + 1e-4).sinh() * (on_face - along.cosh() * ORIGIN) / along.sinh();
                assert!(minkowski(&(m * beyond), &inward(paired)) > 0.0);
            }
        }
    }

    /// The turn by which each face is glued to the opposite one: the angle about the face's
    /// outward axis from a vertex to its image (the translation along the axis keeps it).
    fn twists(domain: &FundamentalDomain) -> Vec<f64> {
        let corners = vertices(domain);
        let mut twists = Vec::new();
        for face in domain.faces() {
            let a = axis(face);
            for v in corners.iter().filter(|v| face.normal.dot(v).abs() < 1e-9) {
                let image = face.pairing * v;
                assert!(corners.iter().any(|c| (c - image).norm() < 1e-9));
                let (v, w) = (log(v), log(&image));
                let (v, w) = (v - v.dot(&a) * a, w - w.dot(&a) * a);
                twists.push(a.dot(&v.cross(&w)).atan2(v.dot(&w)));
            }
        }
        twists
    }

    #[test]
    fn opposite_faces_are_glued_with_three_tenths_of_a_turn() {
        let measured = twists(&seifert_weber());
        assert_eq!(measured.len(), 60);
        for t in measured {
            assert!(
                (t - 3.0 * PI / 5.0).abs() < 1e-9,
                "twist {}",
                t.to_degrees()
            );
        }
    }

    /// Around every edge five copies of the domain meet at 72 degrees: going around an edge
    /// crosses five walls and comes back with the identity. With a tenth of a turn or none the
    /// gluing does not close up.
    #[test]
    fn the_gluing_closes_up_around_each_edge_after_five_walls() {
        let r = dodecahedron_inradius(2.0 * PI / 5.0);
        for (twist, closes) in [(3.0 * PI / 5.0, true), (PI / 5.0, false), (0.0, false)] {
            let domain = twisted_dodecahedron(r, twist);
            let faces = domain.faces();
            let corners = vertices(&domain);
            let on = |face: usize, x: &Vector4<f64>| faces[face].normal.dot(x).abs() < 1e-9;
            let mut edges = 0;
            for i in 0..faces.len() {
                for j in 0..faces.len() {
                    let shared: Vec<_> = corners.iter().filter(|c| on(i, c) && on(j, c)).collect();
                    if i == j || shared.len() != 2 {
                        continue;
                    }
                    edges += 1;
                    assert!(
                        (minkowski(&inward(&faces[i]), &inward(&faces[j]))
                            - (2.0 * PI / 5.0).cos())
                        .abs()
                            < 1e-12
                    );
                    let start = (shared[0] + shared[1])
                        / minkowski(&(shared[0] + shared[1]), &(shared[0] + shared[1])).sqrt();
                    let (mut x, mut crossing, mut product) = (start, i, Matrix4::identity());
                    let mut steps = 0;
                    loop {
                        x = faces[crossing].pairing * x;
                        product = faces[crossing].pairing * product;
                        let entered = faces[crossing].paired_face;
                        steps += 1;
                        let Some(next) = (0..faces.len()).find(|&f| f != entered && on(f, &x))
                        else {
                            break;
                        };
                        crossing = next;
                        if steps >= 10 || ((x - start).norm() < 1e-9 && crossing == i) {
                            break;
                        }
                    }
                    let closed = steps == 5 && (product - Matrix4::identity()).norm() < 1e-9;
                    assert_eq!(closed, closes, "twist {}", twist.to_degrees());
                }
            }
            assert_eq!(edges, 60);
        }
    }

    /// Every point within 4 R of the origin is carried into the domain by the walk across the
    /// walls, and within 2 R exactly one copy of the tiling contains it.
    #[test]
    fn every_point_has_one_image_in_the_domain() {
        let domain = seifert_weber();
        let corners = vertices(&domain);
        let circumradius = distance(&corners[0], &ORIGIN);
        let copies = testing::tiling(&domain, &ORIGIN, 2.0 + circumradius + 0.1, distance);
        let mut random = Random(9);
        for _ in 0..2000 {
            let x = exp(&(random.uniform(0.0, 4.0) * random.unit()));
            let walls = domain.walls_crossed(&ORIGIN, &x).unwrap();
            assert!(domain.depth(&(domain.across(&walls) * x)) > -1e-9);
            let near = exp(&(random.uniform(0.0, 2.0) * random.unit()));
            let inside = copies
                .iter()
                .filter(|g| domain.depth(&(g.try_inverse().unwrap() * near)) > 1e-9)
                .count();
            let on_walls = copies
                .iter()
                .filter(|g| domain.depth(&(g.try_inverse().unwrap() * near)).abs() <= 1e-9)
                .count();
            assert!(inside == 1 || (inside == 0 && on_walls >= 2));
        }
        println!(
            "{} copies within {}",
            copies.len(),
            2.0 + circumradius + 0.1
        );
    }

    /// A ray at ball coordinates `u` with unit proper speed along `direction`, forwards in time.
    fn ray(u: &Vector3<f64>, direction: &Vector3<f64>) -> Ray<PoincareBallChart> {
        let p = Point::new(0.0, u[0], u[1], u[2], PoincareBallChart::Ball);
        let v = direction.normalize() / (RADIUS * conformal_factor(&p));
        Ray::new(0, 0, p, FourVector::new(1.0, v[0], v[1], v[2], p))
    }

    fn integrate<G: Geometry<Chart = PoincareBallChart>>(
        geometry: &G,
        ray: &Ray<PoincareBallChart>,
        escape: f64,
    ) -> Vec<Step<PoincareBallChart>> {
        let integrator = Integrator::new(
            geometry,
            IntegrationConfiguration::new(100_000, escape, 0.01, crate::cli::cli::DEFAULT_EPSILON),
        );
        integrator.integrate(ray).unwrap().0.steps
    }

    /// A ray from the centre along a face axis comes back through the centre every 2 r, twice
    /// the inradius: the translation across the face moves along the axis, the twist keeps it.
    #[test]
    fn rays_along_a_face_axis_return_after_twice_the_inradius() {
        rays_along_a_face_axis_pass_the_centre_every_twice_the_inradius(
            HyperbolicQuotientKind::SeifertWeber,
            dodecahedron_inradius(2.0 * PI / 5.0),
        );
    }

    /// A ray along the face axis of a mirror meets it head on and comes straight back.
    #[test]
    fn rays_along_a_face_axis_bounce_between_opposite_mirrors() {
        rays_along_a_face_axis_pass_the_centre_every_twice_the_inradius(
            HyperbolicQuotientKind::RightAngledDodecahedra,
            dodecahedron_inradius(PI / 2.0),
        );
    }

    fn rays_along_a_face_axis_pass_the_centre_every_twice_the_inradius(
        kind: HyperbolicQuotientKind,
        r: f64,
    ) {
        let geometry = space_of(kind, 7.0 * r);
        let steps = integrate(&geometry, &ray(&Vector3::zeros(), &Vector3::z()), 1e9);
        let mut found: Vec<f64> = Vec::new();
        for pair in steps.windows(2) {
            for (start, end) in geometry.copies(&pair[0], &pair[1]) {
                let (a, b) = (geometry.embed(&start.x), geometry.embed(&end.x));
                // The origin on the segment's geodesic: where its distance to the origin vanishes.
                let ua = Vector3::new(start.x[1], start.x[2], start.x[3]);
                let ub = Vector3::new(end.x[1], end.x[2], end.x[3]);
                if ua.dot(&ub) < 0.0 && ua.cross(&ub).norm() < 1e-9 {
                    let fraction = distance(&a, &ORIGIN) / distance(&a, &b);
                    let t = start.x[0] + fraction * (end.x[0] - start.x[0]);
                    if found.last().is_none_or(|last| t - last > 1e-6) {
                        found.push(t);
                    }
                }
            }
        }
        assert_eq!(found.len(), 3, "{found:?}");
        for (k, t) in found.iter().enumerate() {
            assert!(
                (t - 2.0 * (k + 1) as f64 * r * RADIUS).abs() < 1e-7,
                "{found:?}"
            );
        }
    }

    fn texture() -> crate::rendering::texture::TextureMapHandle {
        Arc::new(CheckerMapper::new(
            0.0,
            4.0,
            4.0,
            Color::new(200, 200, 200, 255),
            Color::new(50, 50, 50, 255),
        ))
    }

    fn triangle_around(centre: &Vector3<f64>, size: f64, turn: &Vector3<f64>) -> [Vector4<f64>; 3] {
        let a = turn.normalize();
        let b = a.cross(&Vector3::new(0.3, 0.9, -0.2)).normalize();
        let c = a.cross(&b);
        [
            exp(&(centre + size * b)),
            exp(&(centre + size * (-0.5 * b + 0.8 * c))),
            exp(&(centre + size * (-0.5 * b - 0.8 * c))),
        ]
    }

    fn mesh(triangles: &[[Vector4<f64>; 3]]) -> TriangleMesh<PoincareBallChart> {
        let triangles = triangles
            .iter()
            .map(|t| {
                Triangle::new(t.map(|v| {
                    let u = ball(&v);
                    Point::new(0.0, u[0], u[1], u[2], PoincareBallChart::Ball)
                }))
                .unwrap()
            })
            .collect();
        TriangleMesh::new(triangles, texture(), 0.0).unwrap()
    }

    /// Triangles all over the domain, most near its walls, edges and corners.
    fn scene_triangles(
        domain: &FundamentalDomain,
        random: &mut Random,
    ) -> [Vec<[Vector4<f64>; 3]>; 3] {
        let (mut near, mut far) = (Vec::new(), Vec::new());
        while near.len() < 400 || far.len() < 60 {
            let centre = random.uniform(0.0, 1.9) * random.unit();
            let close = domain.depth(&exp(&centre)) < 0.04;
            if (close && near.len() >= 400) || (!close && far.len() >= 60) {
                continue;
            }
            let triangle = triangle_around(&centre, random.uniform(0.05, 0.2), &random.unit());
            if triangle.iter().all(|v| domain.depth(v) > 1e-6) {
                if close {
                    near.push(triangle)
                } else {
                    far.push(triangle)
                }
            }
        }
        let large = vec![triangle_around(
            &Vector3::new(0.1, 0.2, -0.1),
            0.4,
            &Vector3::y(),
        )];
        [near, far, large]
    }

    /// Rays of length 3 R in the space glued by `domain`, against rays in plain H^3 with the
    /// scene's images placed by the elements of the group `truth` generates, words in its face
    /// pairings found by walking the tiling out to the distance the rays can reach.
    fn tiling_mismatches(
        domain: FundamentalDomain,
        truth: FundamentalDomain,
    ) -> (usize, usize, usize) {
        let length = 3.0;
        let quotient = QuotientSpace {
            cover: Hyperbolic {
                radius: RADIUS,
                escape_distance: f64::INFINITY,
            },
            domain,
            max_distance: length,
        };
        let mut random = Random(11);
        let groups = scene_triangles(&truth, &mut random);
        let circumradius = distance(&vertices(&truth)[0], &ORIGIN);
        let copies = testing::tiling(&truth, &ORIGIN, length + 0.3 + circumradius, distance);
        let mut wrapped = Objects::new(&quotient);
        for triangles in &groups {
            wrapped.add_object(Box::new(mesh(triangles)));
        }
        let plain = Hyperbolic {
            radius: RADIUS,
            escape_distance: f64::INFINITY,
        };

        let (mut mismatches, mut hits) = (0, 0);
        for _ in 0..300 {
            let from = ball(&exp(&(random.uniform(0.0, 0.3) * random.unit())));
            let direction = random.unit();
            let ray = ray(&from, &direction);
            // The tiled scene for this ray: the images in the copies of the domain the ray's
            // geodesic passes within reach of, found from the geodesic itself.
            let start = hyperboloid(&from);
            let tangent =
                hyperboloid(&(from + 1e-6 * direction)) - hyperboloid(&(from - 1e-6 * direction));
            let tangent = tangent + minkowski(&tangent, &start) * start;
            let tangent = tangent / (-minkowski(&tangent, &tangent)).sqrt();
            // The point of the geodesic cosh s A + sinh s T nearest to C minimises the convex
            // cosh s <C, A> + sinh s <C, T>: tanh s = -<C, T> / <C, A>, clamped to the segment.
            let near_ray = |centre: &Vector4<f64>| {
                let (along, across) = (minkowski(centre, &start), minkowski(centre, &tangent));
                let s = (-across / along)
                    .clamp(-1.0, 1.0)
                    .atanh()
                    .clamp(0.0, length);
                distance(centre, &(s.cosh() * start + s.sinh() * tangent)) < circumradius + 0.1
            };
            let mut tiled = Objects::new(&plain);
            let mut tiled_object = Vec::new();
            for g in copies.iter().filter(|g| near_ray(&(*g * ORIGIN))) {
                for (index, triangles) in groups.iter().enumerate() {
                    tiled.add_object(Box::new(testing::Image {
                        inner: Box::new(mesh(triangles)),
                        cover: plain.clone(),
                        to_copy: *g,
                        from_copy: g.try_inverse().unwrap(),
                        centre: g * ORIGIN,
                        reach: circumradius,
                        distance,
                    }));
                    tiled_object.push(index);
                }
            }
            let a = testing::first_hit(&wrapped, &integrate(&quotient, &ray, 1e9), length);
            let b = testing::first_hit(&tiled, &integrate(&plain, &ray, length + 1.0), length)
                .map(|(i, t)| (tiled_object[i], t));
            hits += a.is_some() as usize;
            let same = match (a, b) {
                (None, None) => true,
                (Some((i, s)), Some((j, t))) => i == j && (s - t).abs() < 1e-6 * RADIUS,
                _ => false,
            };
            mismatches += !same as usize;
        }
        (mismatches, hits, copies.len())
    }

    /// The key test: wrapping rays into the dodecahedron never changes a hit, compared with H^3
    /// tiled by the copies of the scene the group's elements place.
    #[test]
    fn wrapping_matches_the_tiling() {
        let (mismatches, hits, copies) = tiling_mismatches(seifert_weber(), seifert_weber());
        println!("{mismatches} mismatches, {hits} hits, {copies} copies");
        assert_eq!(mismatches, 0);
        assert!(hits > 100, "only {hits} of 300 rays hit something");
    }

    /// The same for the mirrors of the right-angled dodecahedron: the copies are the cells of
    /// the honeycomb {5,3,4}, each the mirror image of its neighbours.
    #[test]
    fn reflecting_rays_matches_the_honeycomb() {
        let (mismatches, hits, copies) =
            tiling_mismatches(right_angled_dodecahedra(), right_angled_dodecahedra());
        println!("{mismatches} mismatches, {hits} hits, {copies} copies");
        assert_eq!(mismatches, 0);
        assert!(hits > 100, "only {hits} of 300 rays hit something");
    }

    /// The right-angled dodecahedron: adjacent faces' planes meet at right angles, every face is
    /// glued to itself by the reflection in its plane, which fixes the face and carries points
    /// just beyond it just inside.
    #[test]
    fn the_right_angled_dodecahedron_has_mirrors_meeting_at_right_angles() {
        let r = dodecahedron_inradius(PI / 2.0);
        let domain = right_angled_dodecahedra();
        assert_eq!(vertices(&domain).len(), 20);
        let eta = Matrix4::from_diagonal(&Vector4::new(1.0, -1.0, -1.0, -1.0));
        let faces = domain.faces();
        let mut adjacent = 0;
        for (i, face) in faces.iter().enumerate() {
            let m = face.pairing;
            assert_eq!(face.paired_face, i);
            assert!((m.transpose() * eta * m - eta).norm() < 1e-12);
            assert!((m.determinant() + 1.0).abs() < 1e-12 && m[(0, 0)] > 0.0);
            assert!((m * m - Matrix4::identity()).norm() < 1e-12);
            // The face centre stays, a point beyond it comes inside.
            let centre = exp(&(r * axis(face)));
            assert!((m * centre - centre).norm() < 1e-12);
            let beyond = exp(&((r + 1e-3) * axis(face)));
            assert!(domain.depth(&(m * beyond)) > 0.0);
            for other in &faces[i + 1..] {
                if axis(face).dot(&axis(other)) > 0.4 {
                    adjacent += 1;
                    assert!(face.normal.dot(&inward(other)).abs() < 1e-12);
                }
            }
        }
        assert_eq!(adjacent, 30, "a dodecahedron has 30 edges");
    }

    /// The comparison is sharp: gluing with the Poincare space's tenth of a turn, or without a
    /// twist, changes many hits.
    #[test]
    fn a_wrong_twist_fails_the_tiling_comparison() {
        let r = dodecahedron_inradius(2.0 * PI / 5.0);
        for twist in [PI / 5.0, 0.0, -3.0 * PI / 5.0] {
            let (mismatches, _, _) =
                tiling_mismatches(twisted_dodecahedron(r, twist), seifert_weber());
            println!("twist {}: {mismatches} mismatches", twist.to_degrees());
            assert!(
                mismatches > 30,
                "twist {twist}: only {mismatches} mismatches"
            );
        }
    }

    #[test]
    fn moved_vectors_keep_their_length() {
        let geometry = space(10.0);
        for face in geometry.domain.faces() {
            let p = Point::new(0.0, 0.1, -0.2, 0.15, PoincareBallChart::Ball);
            let v = FourVector::new(1.0, 0.3, 0.2, -0.4, p);
            let moved = geometry.cover.move_vector(&face.pairing, &v);
            let before = geometry.inner_product(&p, &v, &v);
            let after = geometry.inner_product(&moved.at, &moved, &moved);
            assert!((before - after).abs() < 1e-12 * before.abs());
            let _ = hyperboloid(&Vector3::zeros());
        }
    }
}
