//! Spherical closed universes: the 3-sphere modulo a finite group of unit quaternions acting by
//! left multiplication, X -> g X, with the Dirichlet domain about the north pole as the
//! fundamental domain (see `geometry::quotient`).
//!
//! Points of the unit 3-sphere are unit quaternions X = X_0 + X_1 i + X_2 j + X_3 k, with the north
//! pole, the origin of the Cartesian view, at 1 and the Cartesian view's x, y and z axes along i,
//! j and k there. Left multiplication by a unit quaternion is a rotation of R^4 without fixed
//! points (a Clifford translation): it moves every point by the same angle. The Dirichlet domain
//! about 1 is the set of points nearer to 1 than to any other element of the group: bounded by
//! the bisectors between 1 and the group's elements nearest to it, the face facing g glued to the
//! face facing g^-1 by X -> g^-1 X.
//!
//! Left multiplication gives one of the two mirror-image versions of each space; right
//! multiplication would give the other, twisted the other way.

use crate::geometry::atlases::stereographic::StereographicChart;
use crate::geometry::four_vector::FourVector;
use crate::geometry::point::Point;
use crate::geometry::quotient::{CoverSpace, Face, FundamentalDomain, QuotientSpace};
use crate::geometry::spacetimes::hypersphere::{HyperSphere, unit_embedding};
use nalgebra::{Matrix4, Vector3, Vector4};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// The quaternion product a b, quaternions as (w, x, y, z).
pub fn multiply(a: &Vector4<f64>, b: &Vector4<f64>) -> Vector4<f64> {
    left_matrix(a) * b
}

pub fn conjugate(a: &Vector4<f64>) -> Vector4<f64> {
    Vector4::new(a[0], -a[1], -a[2], -a[3])
}

/// The matrix of X -> a X.
pub fn left_matrix(a: &Vector4<f64>) -> Matrix4<f64> {
    #[rustfmt::skip]
    let m = Matrix4::new(
        a[0], -a[1], -a[2], -a[3],
        a[1],  a[0], -a[3],  a[2],
        a[2],  a[3],  a[0], -a[1],
        a[3], -a[2],  a[1],  a[0],
    );
    m
}

/// The unit quaternion cos(angle / 2) + sin(angle / 2) axis; X -> q X q^-1 rotates the pure
/// quaternions (the tangent space at 1) by `angle` about `axis`, right-handed.
pub fn rotation_quaternion(axis: &Vector3<f64>, angle: f64) -> Vector4<f64> {
    let (s, c) = (angle / 2.0).sin_cos();
    let axis = axis.normalize();
    Vector4::new(c, s * axis[0], s * axis[1], s * axis[2])
}

fn stereographic(x: &Vector4<f64>, chart: StereographicChart) -> Vector3<f64> {
    let denominator = match chart {
        StereographicChart::WithNorthPole => 1.0 + x[0],
        StereographicChart::WithSouthPole => 1.0 - x[0],
    };
    Vector3::new(x[1], x[2], x[3]) / denominator
}

/// The derivative of `unit_embedding` at `position` applied to the coordinate vector `du`.
fn embedding_differential(position: &Point<StereographicChart>, du: &Vector3<f64>) -> Vector4<f64> {
    let u = Vector3::new(position[1], position[2], position[3]);
    let d = 1.0 + u.norm_squared();
    let u_du = u.dot(du);
    let dx0 = -4.0 * u_du / (d * d);
    let dx0 = match position.chart {
        StereographicChart::WithNorthPole => dx0,
        StereographicChart::WithSouthPole => -dx0,
    };
    let dy = 2.0 * du / d - 4.0 * u_du * u / (d * d);
    Vector4::new(dx0, dy[0], dy[1], dy[2])
}

/// The derivative of the stereographic projection into `chart` at `x` applied to the tangent
/// vector `dx`.
fn projection_differential(
    x: &Vector4<f64>,
    dx: &Vector4<f64>,
    chart: StereographicChart,
) -> Vector3<f64> {
    let (y, dy) = (
        Vector3::new(x[1], x[2], x[3]),
        Vector3::new(dx[1], dx[2], dx[3]),
    );
    match chart {
        StereographicChart::WithNorthPole => dy / (1.0 + x[0]) - y * dx[0] / (1.0 + x[0]).powi(2),
        StereographicChart::WithSouthPole => dy / (1.0 - x[0]) + y * dx[0] / (1.0 - x[0]).powi(2),
    }
}

/// The 3-sphere is modelled by the unit sphere of R^4 (`unit_embedding`), its isometries by
/// orthogonal matrices. Points and vectors stay in their chart; quotients carry copies near a
/// chart's point at infinity into the other chart (see `Quotient::copies`).
impl CoverSpace for HyperSphere {
    fn embed(&self, position: &Point<StereographicChart>) -> Vector4<f64> {
        unit_embedding(position)
    }

    fn move_point(
        &self,
        isometry: &Matrix4<f64>,
        position: &Point<StereographicChart>,
    ) -> Point<StereographicChart> {
        let u = stereographic(&(isometry * unit_embedding(position)), position.chart);
        Point::new(position[0], u[0], u[1], u[2], position.chart)
    }

    fn move_vector(
        &self,
        isometry: &Matrix4<f64>,
        vector: &FourVector<StereographicChart>,
    ) -> FourVector<StereographicChart> {
        let du = vector.get_spatial_vector();
        let dx = isometry * embedding_differential(&vector.at, &du);
        let at = self.move_point(isometry, &vector.at);
        let du = projection_differential(&(isometry * unit_embedding(&vector.at)), &dx, at.chart);
        FourVector::new(vector[0], du[0], du[1], du[2], at)
    }
}

/// Which finite group of unit quaternions space is the quotient by.
#[derive(Deserialize, Serialize, Debug, PartialEq, Clone, Copy)]
pub enum SphericalQuotientKind {
    /// The binary icosahedral group I* (the 120 vertices of the 600-cell): the Poincare
    /// dodecahedral space. The domain is a regular spherical dodecahedron of inradius pi R / 10,
    /// opposite faces glued with a tenth of a turn; one face faces +z, and the planes x = 0 and
    /// y = 0 cut the dodecahedron symmetrically.
    PoincareDodecahedral,
    /// The quaternion group Q8 = {+-1, +-i, +-j, +-k}: the quaternionic space. The domain is a
    /// spherical cube of inradius pi R / 4 facing the axes, opposite faces glued with a quarter
    /// turn.
    Quaternionic,
    /// The cyclic group of the rotations by multiples of 2 pi / p in the plane of 1 and k: the lens
    /// space L(p, 1). The domain is a lens between two hemispheres facing +-z, pi R / p from the
    /// north pole, glued with a turn by 2 pi / p; for p = 2 one face, real projective space.
    Lens { p: u32 },
}

/// The golden ratio.
const PHI: f64 = std::f64::consts::GOLDEN_RATIO;

/// The group's elements, as unit quaternions.
pub fn group(kind: SphericalQuotientKind) -> Vec<Vector4<f64>> {
    match kind {
        SphericalQuotientKind::PoincareDodecahedral => {
            // Rotate the standard I*, whose nearest elements point along (0, 1, 1/phi) and its
            // images, so that one of them points along +z: a rotation about x, keeping the plane
            // x = 0, which the dodecahedron is symmetric in.
            let towards = Vector3::new(0.0, 1.0, 1.0 / PHI);
            let angle = towards.angle(&Vector3::z());
            let r = rotation_quaternion(&Vector3::x(), angle);
            binary_icosahedral()
                .iter()
                .map(|g| multiply(&multiply(&r, g), &conjugate(&r)))
                .collect()
        }
        SphericalQuotientKind::Quaternionic => (0..4)
            .flat_map(|axis| [1.0, -1.0].map(|sign| Vector4::ith(axis, sign)))
            .collect(),
        // p = 1 leaves S^3 itself; p = 0 is read as 1.
        SphericalQuotientKind::Lens { p } => (0..p.max(1))
            .map(|k| {
                let (s, c) = (2.0 * PI * k as f64 / p.max(1) as f64).sin_cos();
                Vector4::new(c, 0.0, 0.0, s)
            })
            .collect(),
    }
}

/// The 120 elements of I* in the standard orientation: +-1, +-i, +-j, +-k, (+-1 +-i +-j +-k) / 2
/// and the even permutations of (+-phi, +-1, +-1/phi, 0) / 2.
fn binary_icosahedral() -> Vec<Vector4<f64>> {
    let mut elements = Vec::new();
    for axis in 0..4 {
        for sign in [1.0, -1.0] {
            elements.push(Vector4::ith(axis, sign));
        }
    }
    for signs in 0..16 {
        elements.push(Vector4::from_fn(|i, _| {
            if signs & (1 << i) == 0 { 0.5 } else { -0.5 }
        }));
    }
    let values = [PHI, 1.0, 1.0 / PHI, 0.0];
    for permutation in even_permutations() {
        for signs in 0..8 {
            let mut element = Vector4::zeros();
            for (slot, value) in permutation.iter().zip(values) {
                element[*slot] = value / 2.0;
            }
            for (k, slot) in permutation[..3].iter().enumerate() {
                if signs & (1 << k) != 0 {
                    element[*slot] = -element[*slot];
                }
            }
            elements.push(element);
        }
    }
    elements
}

/// The 12 even permutations of (0, 1, 2, 3): where each of the four values goes.
fn even_permutations() -> Vec<[usize; 4]> {
    let mut permutations = Vec::new();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let p = [a, b, c, d];
                    let distinct = (0..4).all(|i| (0..i).all(|j| p[i] != p[j]));
                    let inversions = (0..4)
                        .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
                        .filter(|&(i, j)| p[i] > p[j])
                        .count();
                    if distinct && inversions % 2 == 0 {
                        permutations.push(p);
                    }
                }
            }
        }
    }
    permutations
}

/// The Dirichlet domain about 1 of a finite group of unit quaternions acting from the left: one
/// face for each element nearest to 1, the bisector between 1 and g, glued by X -> g^-1 X to the
/// face of g^-1. For the groups here the nearest elements bound the domain (checked in the
/// tests: every point of S^3 has exactly one image in it).
pub fn dirichlet_domain(elements: &[Vector4<f64>]) -> FundamentalDomain {
    let others: Vec<&Vector4<f64>> = elements
        .iter()
        .filter(|g| (*g - Vector4::x()).norm() > 1e-9)
        .collect();
    let nearest = others
        .iter()
        .map(|g| g[0])
        .fold(f64::NEG_INFINITY, f64::max);
    let faces: Vec<&Vector4<f64>> = others
        .into_iter()
        .filter(|g| g[0] > nearest - 1e-9)
        .collect();
    let index_of = |q: &Vector4<f64>| {
        faces
            .iter()
            .position(|g| (*g - q).norm() < 1e-9)
            .expect("the nearest elements come with their inverses")
    };
    FundamentalDomain::new(
        faces
            .iter()
            .map(|g| Face {
                normal: (*g - Vector4::x()).normalize(),
                pairing: left_matrix(&conjugate(g)),
                paired_face: index_of(&conjugate(g)),
            })
            .collect(),
    )
    .expect("the gluings of a group's Dirichlet domain are consistent")
}

impl QuotientSpace<HyperSphere> {
    /// `max_distance` defaults to the distance after which every ray repeats: pi R where the
    /// group contains -1 (which glues the antipode to the north pole, so every geodesic closes
    /// after half a great circle, back where it started in its original direction), else one
    /// great circle, 2 pi R. Every copy of the domain lies within pi R of the north pole.
    pub fn spherical(
        kind: SphericalQuotientKind,
        radius: f64,
        max_distance: Option<f64>,
    ) -> QuotientSpace<HyperSphere> {
        let elements = group(kind);
        let antipodal = elements.iter().any(|g| (g + Vector4::x()).norm() < 1e-9);
        QuotientSpace {
            cover: HyperSphere { radius },
            domain: dirichlet_domain(&elements),
            max_distance: max_distance.unwrap_or(if antipodal {
                PI * radius
            } else {
                2.0 * PI * radius
            }),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::atlases::Atlas;
    use crate::geometry::geometry::{Geometry, InnerProduct};
    use crate::geometry::quotient::Quotient;
    use crate::rendering::error::RaytracerError;
    use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator, Step};
    use crate::rendering::light::color::Color;
    use crate::rendering::light::radiance::Radiance;
    use crate::rendering::ray::Ray;
    use crate::rendering::texture::CheckerMapper;
    use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};
    use crate::scene_objects::objects::Objects;
    use crate::scene_objects::triangles::{Triangle, TriangleMesh};
    use StereographicChart::{WithNorthPole, WithSouthPole};
    use std::f64::consts::FRAC_PI_2;
    use std::sync::Arc;

    const RADIUS: f64 = 10.0;
    const POINCARE: SphericalQuotientKind = SphericalQuotientKind::PoincareDodecahedral;
    const KINDS: [SphericalQuotientKind; 5] = [
        POINCARE,
        SphericalQuotientKind::Quaternionic,
        SphericalQuotientKind::Lens { p: 2 },
        SphericalQuotientKind::Lens { p: 5 },
        SphericalQuotientKind::Lens { p: 8 },
    ];

    /// The matrix of X -> X a.
    fn right_matrix(a: &Vector4<f64>) -> Matrix4<f64> {
        #[rustfmt::skip]
        let m = Matrix4::new(
            a[0], -a[1], -a[2], -a[3],
            a[1],  a[0],  a[3], -a[2],
            a[2], -a[3],  a[0],  a[1],
            a[3],  a[2], -a[1],  a[0],
        );
        m
    }

    /// The point of the unit 3-sphere at normal coordinates `v` around the north pole.
    fn exp(v: &Vector3<f64>) -> Vector4<f64> {
        let r = v.norm();
        if r == 0.0 {
            return Vector4::x();
        }
        let s = r.sin() / r;
        Vector4::new(r.cos(), s * v[0], s * v[1], s * v[2])
    }

    /// Normal coordinates around the north pole.
    fn log(x: &Vector4<f64>) -> Vector3<f64> {
        let imaginary = Vector3::new(x[1], x[2], x[3]);
        let norm = imaginary.norm();
        if norm == 0.0 {
            return Vector3::zeros();
        }
        imaginary * (norm.atan2(x[0]) / norm)
    }

    fn point(x: &Vector4<f64>) -> Point<StereographicChart> {
        let chart = if x[0] >= 0.0 {
            WithNorthPole
        } else {
            WithSouthPole
        };
        let u = stereographic(x, chart);
        Point::new(0.0, u[0], u[1], u[2], chart)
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

        fn unit<const N: usize>(&mut self) -> nalgebra::SVector<f64, N> {
            loop {
                let v = nalgebra::SVector::<f64, N>::from_fn(|_, _| self.uniform(-1.0, 1.0));
                if (0.01..1.0).contains(&v.norm_squared()) {
                    return v.normalize();
                }
            }
        }
    }

    fn space(kind: SphericalQuotientKind) -> QuotientSpace<HyperSphere> {
        QuotientSpace::spherical(kind, RADIUS, None)
    }

    fn contains(elements: &[Vector4<f64>], q: &Vector4<f64>) -> bool {
        elements.iter().any(|g| (g - q).norm() < 1e-9)
    }

    #[test]
    fn the_groups_are_closed_under_multiplication() {
        for (kind, order) in [
            (POINCARE, 120),
            (SphericalQuotientKind::Quaternionic, 8),
            (SphericalQuotientKind::Lens { p: 5 }, 5),
        ] {
            let elements = group(kind);
            assert_eq!(elements.len(), order);
            for a in &elements {
                assert!((a.norm() - 1.0).abs() < 1e-15);
                for b in &elements {
                    assert!(contains(&elements, &multiply(a, b)), "{kind:?}");
                }
            }
        }
    }

    /// Every point of S^3 has exactly one image in the domain (away from its walls): the
    /// nearest elements bound the Dirichlet domain, and it tiles S^3 with the group's copies.
    #[test]
    fn the_domain_is_a_fundamental_domain() {
        let mut random = Random(3);
        for kind in KINDS {
            let elements = group(kind);
            let domain = dirichlet_domain(&elements);
            for _ in 0..2000 {
                let x: Vector4<f64> = random.unit();
                let depths: Vec<f64> = elements
                    .iter()
                    .map(|g| domain.depth(&multiply(g, &x)))
                    .collect();
                let inside = depths.iter().filter(|d| **d > 1e-9).count();
                let on_walls = depths.iter().filter(|d| d.abs() <= 1e-9).count();
                assert!(inside == 1 || (inside == 0 && on_walls >= 2), "{kind:?}");
            }
        }
    }

    /// The Poincare domain: 12 faces at pi / 10 from the north pole, one facing +z.
    #[test]
    fn the_poincare_domain_is_a_dodecahedron_facing_z() {
        let domain = space(POINCARE).domain;
        assert_eq!(domain.faces().len(), 12);
        assert!((domain.depth(&Vector4::x()) - (PI / 10.0).sin()).abs() < 1e-15);
        assert!(domain.faces().iter().any(|face| {
            let n = face.normal;
            n[1].abs() < 1e-15 && n[2].abs() < 1e-15 && n[3] > 0.0
        }));
        assert_eq!(vertices(&domain).len(), 20);
        let cube = space(SphericalQuotientKind::Quaternionic).domain;
        assert_eq!(cube.faces().len(), 6);
        assert!((cube.depth(&Vector4::x()) - (PI / 4.0).sin()).abs() < 1e-15);
        assert_eq!(vertices(&cube).len(), 8);
    }

    /// The vertices of a domain: where three faces meet.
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
                    // The null space of m: orthogonal to its rows.
                    let mut v = Vector4::from_fn(|r, _| if r == 0 { 1.0 } else { 0.3 * r as f64 });
                    for c in 0..3 {
                        v -= u.column(c).dot(&v) * u.column(c);
                    }
                    let v = v.normalize();
                    for v in [v, -v] {
                        if domain.depth(&v) > -1e-12 && !found.iter().any(|f| (f - v).norm() < 1e-9)
                        {
                            found.push(v);
                        }
                    }
                }
            }
        }
        found
    }

    /// Each pairing is a rotation of R^4 that maps its face onto the paired face, points just
    /// beyond it just inside, and keeps lengths of vectors in either chart.
    #[test]
    fn pairings_are_isometries_from_each_face_onto_its_pair() {
        let mut random = Random(5);
        for kind in KINDS {
            let geometry = space(kind);
            let domain = &geometry.domain;
            for face in domain.faces() {
                let m = face.pairing;
                assert!((m.transpose() * m - Matrix4::identity()).norm() < 1e-14);
                assert!((m.determinant() - 1.0).abs() < 1e-14);
                let paired = &domain.faces()[face.paired_face];
                for _ in 0..20 {
                    // A point of the face: a point inside projected onto the face's hyperplane.
                    let x = exp(&(0.2 * random.unit::<3>()));
                    let on_face = (x - face.normal.dot(&x) * face.normal).normalize();
                    if domain.depth(&on_face) < -1e-12 {
                        continue;
                    }
                    let image = m * on_face;
                    assert!(paired.normal.dot(&image).abs() < 1e-14, "{kind:?}");
                    assert!(domain.depth(&image) > -1e-14, "{kind:?}");
                    let beyond = (on_face + 1e-4 * face.normal).normalize();
                    assert!(paired.normal.dot(&(m * beyond)) < 0.0);
                    // Vectors keep their lengths, in either chart.
                    for chart in [WithNorthPole, WithSouthPole] {
                        let at = point(&on_face)
                            .chart
                            .transition_point(&point(&on_face), chart);
                        let d = random.unit::<3>();
                        let v = FourVector::new(1.0, d[0], d[1], d[2], at);
                        let moved = geometry.cover.move_vector(&m, &v);
                        let cover = &geometry.cover;
                        let before = cover.inner_product(&at, &v, &v);
                        let after = cover.inner_product(&moved.at, &moved, &moved);
                        assert!((before - after).abs() < 1e-9 * before.abs().max(1.0));
                        assert!((unit_embedding(&moved.at) - image).norm() < 1e-12);
                    }
                }
            }
        }
    }

    /// The transvection along the geodesic from 1 along `axis` by `-angle`, after the rotation
    /// by `twist` about `axis`: the gluing of a face at `angle / 2` from the north pole to the
    /// opposite one, turned by `twist`.
    fn twisted_pairing(axis: &Vector3<f64>, angle: f64, twist: f64) -> Matrix4<f64> {
        let q = conjugate(&rotation_quaternion(axis, angle));
        let s = rotation_quaternion(axis, twist);
        left_matrix(&q) * right_matrix(&q) * left_matrix(&s) * right_matrix(&conjugate(&s))
    }

    fn axis(face: &Face) -> Vector3<f64> {
        Vector3::new(face.normal[1], face.normal[2], face.normal[3]).normalize()
    }

    /// The turn by which each face is glued to the opposite one: the angle about the face's
    /// outward axis from the mirror image of a vertex in the plane halfway between the faces (where
    /// gluing by a plain translation along the axis would take it) to its image.
    fn twists(domain: &FundamentalDomain) -> Vec<f64> {
        let corners = vertices(domain);
        let mut twists = Vec::new();
        for face in domain.faces() {
            let a = axis(face);
            for v in corners.iter().filter(|v| face.normal.dot(v).abs() < 1e-12) {
                let image = face.pairing * v;
                assert!(corners.iter().any(|c| (c - image).norm() < 1e-12));
                let (v, w) = (log(v), log(&image));
                let mirrored = v - 2.0 * v.dot(&a) * a;
                let (r, w) = (mirrored - mirrored.dot(&a) * a, w - w.dot(&a) * a);
                twists.push(a.dot(&r.cross(&w)).atan2(r.dot(&w)));
            }
        }
        twists
    }

    /// Opposite faces of the dodecahedron are glued with a tenth of a turn, by the same rotation
    /// as the transvection along the face's axis composed with a turn by -36 degrees about it;
    /// the quaternionic cube with a quarter turn.
    #[test]
    fn opposite_faces_are_glued_with_a_tenth_of_a_turn() {
        for (kind, angle, twist) in [
            (POINCARE, PI / 5.0, -PI / 5.0),
            (SphericalQuotientKind::Quaternionic, FRAC_PI_2, -FRAC_PI_2),
        ] {
            let domain = space(kind).domain;
            let measured = twists(&domain);
            assert_eq!(
                measured.len(),
                5 * domain.faces().len() * (kind == POINCARE) as usize
                    + 4 * domain.faces().len() * (kind != POINCARE) as usize
            );
            for t in measured {
                assert!(
                    (t - twist).abs() < 1e-9,
                    "{kind:?}: twist {}",
                    t.to_degrees()
                );
            }
            for face in domain.faces() {
                let expected = twisted_pairing(&axis(face), angle, twist);
                assert!((face.pairing - expected).norm() < 1e-14, "{kind:?}");
            }
        }
    }

    /// Around every edge three copies of the domain meet, at dihedral angles of 120 degrees: going
    /// around an edge across three walls brings a point on it back with the identity.
    #[test]
    fn the_gluing_closes_up_around_each_edge() {
        for kind in [POINCARE, SphericalQuotientKind::Quaternionic] {
            let domain = space(kind).domain;
            let faces = domain.faces();
            let corners = vertices(&domain);
            let on = |face: usize, x: &Vector4<f64>| faces[face].normal.dot(x).abs() < 1e-12;
            let mut edges = 0;
            for i in 0..faces.len() {
                for j in 0..faces.len() {
                    let shared: Vec<_> = corners.iter().filter(|c| on(i, c) && on(j, c)).collect();
                    if i == j || shared.len() != 2 {
                        continue;
                    }
                    edges += 1;
                    let start = (shared[0] + shared[1]).normalize();
                    // The dihedral angle, between the walls' normals at the edge.
                    let tangent = |n: Vector4<f64>| (n - n.dot(&start) * start).normalize();
                    let dihedral = PI - tangent(faces[i].normal).angle(&tangent(faces[j].normal));
                    assert!((dihedral - 2.0 * PI / 3.0).abs() < 1e-12, "{kind:?}");
                    let (mut x, mut crossing, mut product) = (start, i, Matrix4::identity());
                    let mut steps = 0;
                    loop {
                        x = faces[crossing].pairing * x;
                        product = faces[crossing].pairing * product;
                        let entered = faces[crossing].paired_face;
                        steps += 1;
                        crossing = (0..faces.len())
                            .find(|&f| f != entered && on(f, &x))
                            .expect("an edge lies on two faces");
                        if steps > 10 || ((x - start).norm() < 1e-12 && crossing == i) {
                            break;
                        }
                    }
                    assert_eq!(steps, 3, "{kind:?}");
                    assert!((product - Matrix4::identity()).norm() < 1e-12, "{kind:?}");
                }
            }
            assert_eq!(edges, if kind == POINCARE { 60 } else { 24 });
        }
    }

    /// The momentum of a ray at `x` along the unit tangent `direction` (normal coordinates).
    fn ray(x: &Vector4<f64>, direction: &Vector3<f64>) -> Ray<StereographicChart> {
        let geometry = HyperSphere { radius: RADIUS };
        let at = point(x);
        let tangent = Vector4::new(0.0, direction[0], direction[1], direction[2]);
        // The direction at x: carried from the north pole by left multiplication by x.
        let dx = left_matrix(x) * tangent;
        let du = projection_differential(x, &dx, at.chart);
        let spatial = FourVector::new(0.0, du[0], du[1], du[2], at);
        let norm = (-geometry.inner_product(&at, &spatial, &spatial)).sqrt();
        Ray::new(0, 0, at, FourVector::new(norm, du[0], du[1], du[2], at))
    }

    fn integrate<G: Geometry<Chart = StereographicChart>>(
        geometry: &G,
        ray: &Ray<StereographicChart>,
    ) -> Vec<Step<StereographicChart>> {
        let integrator = Integrator::new(
            geometry,
            IntegrationConfiguration::new(100_000, 1.0, 0.01, 1e-9),
        );
        integrator.integrate(ray).unwrap().0.steps
    }

    /// The distances along the ray (its time coordinate, g_tt = 1), after its start, at which it
    /// passes through `target`,
    /// found on the great-circle arc of each step in every copy of the domain it passes through.
    fn passages(
        geometry: &QuotientSpace<HyperSphere>,
        ray: &Ray<StereographicChart>,
        target: &Vector4<f64>,
    ) -> Vec<f64> {
        let steps = integrate(geometry, ray);
        let mut found: Vec<f64> = Vec::new();
        for pair in steps.windows(2) {
            let start = pair[0].clone();
            let end = pair[1].in_chart(start.x.chart);
            for (start, end) in geometry.copies(&start, &end) {
                let (a, b) = (unit_embedding(&start.x), unit_embedding(&end.x));
                let e = (b - a.dot(&b) * a).normalize();
                let (along, across) = (target.dot(&a), target.dot(&e));
                let off = (target - along * a - across * e).norm();
                let angle = across.atan2(along);
                let fraction = angle / a.angle(&b);
                let t = start.x[0] + fraction * (end.x[0] - start.x[0]);
                if off < 1e-9
                    && (0.0..=1.0).contains(&fraction)
                    && t > 1e-6
                    && found.last().is_none_or(|last| t - last > 1e-6)
                {
                    found.push(t);
                }
            }
        }
        found
    }

    /// Along the axis of a face the ray returns to the north pole after pi R / 5, the shortest
    /// closed geodesic (twice the inradius), in the dodecahedral space, and after pi R / 2 in the
    /// quaternionic space; in a generic direction only after pi R, where -1 glues the antipode
    /// to the start.
    #[test]
    fn rays_along_a_face_axis_return_after_twice_the_inradius() {
        let north = Vector4::x();
        let geometry = space(POINCARE);
        let up = axis(&geometry.domain.faces()[0]);
        let expected: Vec<f64> = (1..=5).map(|k| k as f64 * PI * RADIUS / 5.0).collect();
        let found = passages(&geometry, &ray(&north, &up), &north);
        assert!(
            found.len() == 5
                && found
                    .iter()
                    .zip(&expected)
                    .all(|(a, b)| (a - b).abs() < 1e-6),
            "{found:?}"
        );
        let generic = Vector3::new(0.3, -0.5, 0.8).normalize();
        let found = passages(&geometry, &ray(&north, &generic), &north);
        assert!(
            found.len() == 1 && (found[0] - PI * RADIUS).abs() < 1e-6,
            "{found:?}"
        );
        let cube = space(SphericalQuotientKind::Quaternionic);
        let found = passages(&cube, &ray(&north, &Vector3::z()), &north);
        assert!(
            found.len() == 2 && (found[0] - PI * RADIUS / 2.0).abs() < 1e-6,
            "{found:?}"
        );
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

    /// A triangle of size `size` around the point at normal coordinates `centre`.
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

    /// A mesh of triangles with the given vertices on S^3, split by home chart: the north chart
    /// within the equator, the south one beyond.
    fn meshes(triangles: &[[Vector4<f64>; 3]]) -> Vec<TriangleMesh<StereographicChart>> {
        let mut north = Vec::new();
        let mut south = Vec::new();
        for vertices in triangles {
            let centroid = vertices[0] + vertices[1] + vertices[2];
            let chart = if centroid[0] >= 0.0 {
                WithNorthPole
            } else {
                WithSouthPole
            };
            let triangle = Triangle::new(vertices.map(|v| {
                let u = stereographic(&v, chart);
                Point::new(0.0, u[0], u[1], u[2], chart)
            }))
            .unwrap();
            if chart == WithNorthPole {
                north.push(triangle)
            } else {
                south.push(triangle)
            }
        }
        [north, south]
            .into_iter()
            .filter(|t| !t.is_empty())
            .map(|t| TriangleMesh::new(t, texture(), 0.0).unwrap())
            .collect()
    }

    /// The first object hit within `max_distance` and the distance to it, the time coordinate
    /// there.
    fn first_hit<G: Geometry<Chart = StereographicChart>>(
        geometry: &G,
        objects: &Objects<G>,
        ray: &Ray<StereographicChart>,
        max_distance: f64,
    ) -> Option<(usize, f64)> {
        let steps = integrate(geometry, ray);
        steps.windows(2).find_map(|pair| {
            let segments = objects.segments(&pair[0], &pair[1]);
            let (index, copy, hit) = objects.nearest_hit(&segments, f64::NEG_INFINITY)?;
            let segment = segments.get(copy);
            let t = segment.start.x[0] + hit.s * (segment.end.x[0] - segment.start.x[0]);
            (t <= max_distance).then_some((index, t))
        })
    }

    /// A small marker and a larger triangle beside it, seen from the north pole in the copies of
    /// the domain around it: each image of the marker is hit where the group puts it, at its
    /// distance; where a plain translation across the face would put it there is nothing.
    #[test]
    fn a_ray_hits_the_images_of_an_object_where_they_should_be() {
        let geometry = space(POINCARE);
        let centre = Vector3::new(0.12, -0.08, 0.1);
        let marker = triangle_around(&centre, 0.01, &Vector3::new(0.2, 0.5, 1.0));
        let other = triangle_around(&Vector3::new(-0.1, 0.1, -0.15), 0.05, &Vector3::x());
        let mut objects = Objects::new(&geometry);
        for mesh in meshes(&[marker]).into_iter().chain(meshes(&[other])) {
            objects.add_object(Box::new(mesh));
        }
        let target = exp(&centre);
        let north = Vector4::x();
        let elements = group(POINCARE);
        let mut checked = 0;
        for g in elements.iter().filter(|g| g[0] > 0.4) {
            let image = multiply(g, &target);
            let distance = image.angle(&north) * RADIUS;
            let direction = log(&image).normalize();
            let hit = first_hit(
                &geometry,
                &objects,
                &ray(&north, &direction),
                geometry.max_distance,
            );
            if (g - north).norm() > 1e-9 {
                // Across the face facing g, translated without the twist.
                let a = log(g).normalize();
                let untwisted = twisted_pairing(&a, g.angle(&north), 0.0).transpose() * target;
                let off = log(&untwisted).normalize();
                let miss = first_hit(
                    &geometry,
                    &objects,
                    &ray(&north, &off),
                    geometry.max_distance,
                );
                assert!(miss.is_none_or(|(i, t)| i != 0 || (t - distance).abs() > 1e-3));
            }
            let (index, t) = hit.expect("the image is hit");
            assert_eq!(index, 0, "the marker's image is hidden");
            assert!((t - distance).abs() < 1e-5 * RADIUS, "{t} vs {distance}");
            checked += 1;
        }
        assert_eq!(checked, 1 + 12 + 20);
    }

    /// Triangles all over the domain, most near its walls, edges and corners, where steps
    /// crossing a wall meet them.
    fn scene_triangles(domain: &FundamentalDomain, random: &mut Random) -> Vec<[Vector4<f64>; 3]> {
        let (mut near, mut far) = (0, 0);
        let mut triangles = Vec::new();
        while near < 150 || far < 40 {
            let centre = random.uniform(0.0, 0.39) * random.unit::<3>();
            let close = domain.depth(&exp(&centre)) < 0.03;
            if (close && near >= 150) || (!close && far >= 40) {
                continue;
            }
            let size = random.uniform(0.01, 0.05);
            let triangle = triangle_around(&centre, size, &random.unit::<3>());
            if triangle.iter().all(|v| domain.depth(v) > 1e-6) {
                triangles.push(triangle);
                if close {
                    near += 1;
                } else {
                    far += 1;
                }
            }
        }
        triangles
    }

    /// The image g T of an object T of the quotient's domain in S^3, for the tiling: a ray meets
    /// it where the ray moved by g^-1 meets T.
    ///
    /// Triangles flat in a stereographic chart are not carried onto triangles flat in a chart by
    /// the rotations of S^3 (they are Moebius maps of the charts), so copies built from moved
    /// vertices differ from the images by the triangles' flatness deviation, up to 1e-3 R for the
    /// triangles here, and the comparison would be blurred by that much.
    struct Image {
        inner: TriangleMesh<StereographicChart>,
        to_copy: Matrix4<f64>,
        /// The image's centre on S^3 and the angle within which it lies around it.
        centre: Vector4<f64>,
        reach: f64,
    }

    impl Image {
        fn pulled_back(
            &self,
            segment: &Segment<StereographicChart>,
            geometry: &dyn Geometry<Chart = StereographicChart>,
        ) -> Option<Segment<StereographicChart>> {
            let (a, b) = (
                unit_embedding(&segment.start.x),
                unit_embedding(&segment.end.x),
            );
            if a.angle(&self.centre).min(b.angle(&self.centre)) > self.reach + a.angle(&b) {
                return None;
            }
            let back = self.to_copy.transpose();
            let cover = HyperSphere { radius: RADIUS };
            let moved = |step: &Step<StereographicChart>| Step {
                x: cover.move_point(&back, &step.x),
                p: cover.move_vector(&back, &step.p),
                ..step.clone()
            };
            let (start, end) = (moved(&segment.start), moved(&segment.end));
            let chart = end.x.chart.best_chart(&end.x);
            Some(Segment::new(
                &start.in_chart(chart),
                &end.in_chart(chart),
                geometry,
            ))
        }
    }

    impl Hittable<StereographicChart> for Image {
        fn intersects(
            &self,
            segment: &Segment<StereographicChart>,
            geometry: &dyn Geometry<Chart = StereographicChart>,
        ) -> Option<Intersection<StereographicChart>> {
            self.intersects_after(segment, geometry, f64::NEG_INFINITY)
        }

        fn intersects_after(
            &self,
            segment: &Segment<StereographicChart>,
            geometry: &dyn Geometry<Chart = StereographicChart>,
            after: f64,
        ) -> Option<Intersection<StereographicChart>> {
            let pulled = self.pulled_back(segment, geometry)?;
            let hit = self.inner.intersects_after(&pulled, geometry, after)?;
            let cover = HyperSphere { radius: RADIUS };
            Some(Intersection {
                intersection_point: cover.move_point(&self.to_copy, &hit.intersection_point),
                ..hit
            })
        }

        fn color_at_uv(
            &self,
            data: &ColorComputationData<StereographicChart>,
            geometry: &dyn Geometry<Chart = StereographicChart>,
        ) -> Result<Radiance, RaytracerError> {
            self.inner.color_at_uv(data, geometry)
        }

        fn energy_of_emitter(
            &self,
            geometry: &dyn Geometry<Chart = StereographicChart>,
            step: &Step<StereographicChart>,
        ) -> Result<f64, RaytracerError> {
            self.inner.energy_of_emitter(geometry, step)
        }

        fn temperature_of_emitter(
            &self,
            point: &Point<StereographicChart>,
            geometry: &dyn Geometry<Chart = StereographicChart>,
        ) -> Result<f64, RaytracerError> {
            self.inner.temperature_of_emitter(point, geometry)
        }
    }

    /// Rays in the quotient space against rays in S^3 (no quotient) with the images of the scene
    /// placed by all of `tiling`'s elements: how many first hits differ in the object or the
    /// distance, and how many rays hit something.
    fn tiling_mismatches(
        quotient: &QuotientSpace<HyperSphere>,
        tiling: &[Vector4<f64>],
    ) -> (usize, usize) {
        let mut random = Random(11);
        let domain = &quotient.domain;
        // Three objects: triangles near the walls, those inside, and one large one.
        let all = scene_triangles(domain, &mut random);
        let (near_walls, inside): (Vec<_>, Vec<_>) =
            all.iter().partition(|t| domain.depth(&t[0]) < 0.05);
        let large = vec![triangle_around(
            &Vector3::new(0.05, 0.1, -0.05),
            0.12,
            &Vector3::y(),
        )];
        let groups = [near_walls, inside, large];

        let mut wrapped = Objects::new(quotient);
        let sphere = HyperSphere { radius: RADIUS };
        let mut tiled = Objects::new(&sphere);
        let mut tiled_object = Vec::new();
        for (index, triangles) in groups.iter().enumerate() {
            let [mesh] = <[_; 1]>::try_from(meshes(triangles))
                .ok()
                .expect("near the north pole");
            wrapped.add_object(Box::new(mesh));
            for g in tiling {
                let [inner] = <[_; 1]>::try_from(meshes(triangles)).ok().unwrap();
                tiled.add_object(Box::new(Image {
                    inner,
                    to_copy: left_matrix(g),
                    centre: *g,
                    reach: 0.45,
                }));
                tiled_object.push(index);
            }
        }

        let (mut mismatches, mut hits) = (0, 0);
        for _ in 0..300 {
            let from = exp(&(random.uniform(0.0, 0.25) * random.unit::<3>()));
            let ray = ray(&from, &random.unit::<3>());
            let a = first_hit(quotient, &wrapped, &ray, quotient.max_distance);
            let b = first_hit(&sphere, &tiled, &ray, quotient.max_distance)
                .map(|(i, t)| (tiled_object[i], t));
            hits += a.is_some() as usize;
            let same = match (a, b) {
                (None, None) => true,
                (Some((i, s)), Some((j, t))) => i == j && (s - t).abs() < 1e-6 * RADIUS,
                _ => false,
            };
            mismatches += !same as usize;
        }
        (mismatches, hits)
    }

    /// The key test: wrapping rays into the dodecahedron never changes a hit, compared with S^3
    /// tiled by the 120 copies of the scene the group's elements place.
    #[test]
    fn wrapping_matches_the_tiling_by_120_copies() {
        let (mismatches, hits) = tiling_mismatches(&space(POINCARE), &group(POINCARE));
        assert_eq!(mismatches, 0);
        assert!(hits > 100, "only {hits} of 300 rays hit something");
    }

    /// The comparison is sharp: gluing opposite faces without the twist, or with three tenths of
    /// a turn, changes many hits.
    #[test]
    fn a_wrong_twist_fails_the_tiling_comparison() {
        let right = space(POINCARE);
        for twist in [0.0, -3.0 * PI / 5.0, PI / 5.0] {
            let faces = right
                .domain
                .faces()
                .iter()
                .map(|face| Face {
                    pairing: twisted_pairing(&axis(face), PI / 5.0, twist),
                    ..face.clone()
                })
                .collect();
            let wrong = QuotientSpace {
                cover: HyperSphere { radius: RADIUS },
                domain: FundamentalDomain::new(faces).unwrap(),
                max_distance: right.max_distance,
            };
            let (mismatches, _) = tiling_mismatches(&wrong, &group(POINCARE));
            assert!(
                mismatches > 30,
                "twist {twist}: only {mismatches} mismatches"
            );
        }
    }
}
