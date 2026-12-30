//! Flat closed universes: Euclidean space modulo a group of rigid motions, with a cube as the
//! fundamental domain (see `geometry::quotient`).

use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::four_vector::FourVector;
use crate::geometry::point::Point;
use crate::geometry::quotient::{CoverSpace, Face, FundamentalDomain, QuotientSpace};
use crate::geometry::spacetimes::euclidean::EuclideanSpace;
use nalgebra::{Matrix3, Matrix4, Vector3, Vector4};
use serde::{Deserialize, Serialize};

/// Euclidean space is modelled by the points (x, y, z, 1) of R^4, its rigid motions
/// x -> R x + T by the matrices ((R, T), (0, 1)).
impl CoverSpace for EuclideanSpace {
    fn embed(&self, position: &Point<CartesianChart>) -> Vector4<f64> {
        Vector4::new(position[1], position[2], position[3], 1.0)
    }

    fn move_point(
        &self,
        isometry: &Matrix4<f64>,
        position: &Point<CartesianChart>,
    ) -> Point<CartesianChart> {
        let moved = isometry * self.embed(position);
        Point::new(position[0], moved[0], moved[1], moved[2], position.chart)
    }

    fn move_vector(
        &self,
        isometry: &Matrix4<f64>,
        vector: &FourVector<CartesianChart>,
    ) -> FourVector<CartesianChart> {
        let spatial = isometry.fixed_view::<3, 3>(0, 0) * vector.get_spatial_vector();
        let at = self.move_point(isometry, &vector.at);
        FourVector::new(vector[0], spatial[0], spatial[1], spatial[2], at)
    }
}

/// How the faces of the cube are glued. The x and y faces always by translation; the z faces by
/// translation composed with:
#[derive(Deserialize, Serialize, Default, Debug, PartialEq, Clone, Copy)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum FlatQuotientKind {
    /// nothing: the 3-torus. Every copy of the cube is a translated copy.
    #[default]
    ThreeTorus,
    /// a half-turn about the z-axis through the cube's centre: the half-turn space (dicosm),
    /// orientable. Copies beyond the z faces are turned by 180 degrees, those two cubes away
    /// upright again.
    HalfTurn,
    /// a reflection x -> -x in the plane through the cube's centre: the first amphicosm, a Klein
    /// bottle times a circle, non-orientable. Copies beyond the z faces are mirror images.
    MirrorFlip,
}

/// The rigid motion x -> centre + rotation (x - centre) + translation.
fn rigid_motion(
    rotation: Matrix3<f64>,
    centre: Vector3<f64>,
    translation: Vector3<f64>,
) -> Matrix4<f64> {
    let mut matrix = Matrix4::identity();
    matrix.fixed_view_mut::<3, 3>(0, 0).copy_from(&rotation);
    let offset = centre - rotation * centre + translation;
    matrix.fixed_view_mut::<3, 1>(0, 3).copy_from(&offset);
    matrix
}

/// The cube of side `size` centred at `centre`, faces in the order +x, -x, +y, -y, +z, -z, each
/// glued to the opposite one as `kind` says.
pub fn cube_domain(kind: FlatQuotientKind, size: f64, centre: Vector3<f64>) -> FundamentalDomain {
    let z_twist = match kind {
        FlatQuotientKind::ThreeTorus => Matrix3::identity(),
        FlatQuotientKind::HalfTurn => Matrix3::from_diagonal(&Vector3::new(-1.0, -1.0, 1.0)),
        FlatQuotientKind::MirrorFlip => Matrix3::from_diagonal(&Vector3::new(-1.0, 1.0, 1.0)),
    };
    let mut faces = Vec::new();
    for axis in 0..3 {
        let twist = if axis == 2 {
            z_twist
        } else {
            Matrix3::identity()
        };
        for sign in [1.0, -1.0] {
            let outward: Vector3<f64> = sign * Vector3::ith(axis, 1.0);
            // Inside: outward . (x - centre) <= size / 2.
            let normal = Vector4::new(
                outward[0],
                outward[1],
                outward[2],
                -outward.dot(&centre) - size / 2.0,
            );
            // Leaving through this face, the ray comes back in through the opposite one.
            let pairing = rigid_motion(twist, centre, -size * outward);
            faces.push(Face {
                normal,
                pairing,
                paired_face: 2 * axis + if sign > 0.0 { 1 } else { 0 },
            });
        }
    }
    FundamentalDomain::new(faces).expect("the cube's gluings are consistent")
}

impl QuotientSpace<EuclideanSpace> {
    pub fn flat(
        kind: FlatQuotientKind,
        size: f64,
        centre: Vector3<f64>,
        max_distance: f64,
    ) -> QuotientSpace<EuclideanSpace> {
        QuotientSpace {
            cover: EuclideanSpace::new(),
            domain: cube_domain(kind, size, centre),
            max_distance,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::geometry::Geometry;
    use crate::geometry::quotient::Quotient;
    use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator, Step};
    use crate::rendering::light::color::Color;
    use crate::rendering::ray::Ray;
    use crate::rendering::texture::CheckerMapper;
    use crate::scene_objects::objects::Objects;
    use crate::scene_objects::sphere::Sphere;
    use crate::scene_objects::triangles::{Triangle, TriangleMesh};
    use std::sync::Arc;

    const SIZE: f64 = 2.0;
    const KINDS: [FlatQuotientKind; 3] = [
        FlatQuotientKind::ThreeTorus,
        FlatQuotientKind::HalfTurn,
        FlatQuotientKind::MirrorFlip,
    ];

    fn centre() -> Vector3<f64> {
        Vector3::new(0.1, -0.3, 0.2)
    }

    fn space(kind: FlatQuotientKind, max_distance: f64) -> QuotientSpace<EuclideanSpace> {
        QuotientSpace::flat(kind, SIZE, centre(), max_distance)
    }

    fn point(v: &Vector3<f64>) -> Point<CartesianChart> {
        Point::new_cartesian(0.0, v[0], v[1], v[2])
    }

    fn spatial(p: &Point<CartesianChart>) -> Vector3<f64> {
        Vector3::new(p[1], p[2], p[3])
    }

    fn moved(isometry: &Matrix4<f64>, v: &Vector3<f64>) -> Vector3<f64> {
        spatial(&EuclideanSpace::new().move_point(isometry, &point(v)))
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

        fn in_cube(&mut self, half: f64) -> Vector3<f64> {
            centre()
                + Vector3::new(
                    self.uniform(-half, half),
                    self.uniform(-half, half),
                    self.uniform(-half, half),
                )
        }

        fn direction(&mut self) -> Vector3<f64> {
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

    /// Each pairing is a rigid motion that maps its face onto the paired face, points just
    /// beyond it just inside the paired face, and is undone by the paired face's pairing.
    #[test]
    fn pairings_are_isometries_from_each_face_onto_its_pair() {
        let mut random = Random(1);
        for kind in KINDS {
            let domain = cube_domain(kind, SIZE, centre());
            let faces = domain.faces();
            assert_eq!(faces.len(), 6);
            for (index, face) in faces.iter().enumerate() {
                let rotation = face.pairing.fixed_view::<3, 3>(0, 0).into_owned();
                assert!((rotation.transpose() * rotation - Matrix3::identity()).norm() < 1e-15);
                assert_eq!(
                    face.pairing.row(3),
                    Vector4::new(0.0, 0.0, 0.0, 1.0).transpose()
                );
                let paired = &faces[face.paired_face];
                assert_ne!(face.paired_face, index);
                assert!((paired.pairing * face.pairing - Matrix4::identity()).norm() < 1e-15);
                let outward = face.normal.xyz();
                for _ in 0..20 {
                    // A point of the face: a point of the cube pushed out onto the face's plane.
                    let inside = random.in_cube(SIZE / 2.0);
                    let embedded = |v: &Vector3<f64>| Vector4::new(v[0], v[1], v[2], 1.0);
                    let on_face = inside - face.normal.dot(&embedded(&inside)) * outward;
                    let image = moved(&face.pairing, &on_face);
                    assert!(paired.normal.dot(&embedded(&image)).abs() < 1e-14);
                    assert!(domain.depth(&embedded(&image)) > -1e-14);
                    // A point just beyond the face comes back just inside the paired one.
                    let beyond = on_face + 1e-3 * outward;
                    let back = embedded(&moved(&face.pairing, &beyond));
                    assert!((paired.normal.dot(&back) + 1e-3).abs() < 1e-14);
                    // Distances are kept.
                    let other = random.in_cube(SIZE);
                    let distance = (moved(&face.pairing, &other) - image).norm();
                    assert!((distance - (other - on_face).norm()).abs() < 1e-13);
                }
            }
        }
    }

    #[test]
    fn inconsistent_gluings_are_rejected() {
        let mut faces = cube_domain(FlatQuotientKind::HalfTurn, SIZE, centre())
            .faces()
            .to_vec();
        faces[5].pairing = faces[4].pairing;
        assert!(FundamentalDomain::new(faces.clone()).is_err());
        faces[5].paired_face = 3;
        assert!(FundamentalDomain::new(faces).is_err());
    }

    fn integrate<G: Geometry<Chart = CartesianChart>>(
        geometry: &G,
        from: &Vector3<f64>,
        direction: &Vector3<f64>,
        max_distance: f64,
    ) -> Vec<Step<CartesianChart>> {
        let position = point(from);
        let momentum = FourVector::new(1.0, direction[0], direction[1], direction[2], position);
        let integrator = Integrator::new(
            geometry,
            IntegrationConfiguration::new(100_000, from.norm() + max_distance + 1.0, 0.01, 1e-9),
        );
        let (ray, _) = integrator
            .integrate(&Ray::new(0, 0, position, momentum))
            .unwrap();
        ray.steps
    }

    /// The distances along the ray, after its start, at which it passes through `target`, found on the chord of
    /// each step in every copy of the domain it passes through.
    fn passages(
        geometry: &QuotientSpace<EuclideanSpace>,
        from: &Vector3<f64>,
        direction: &Vector3<f64>,
        target: &Vector3<f64>,
    ) -> Vec<f64> {
        let steps = integrate(geometry, from, direction, geometry.max_distance);
        let mut found: Vec<f64> = Vec::new();
        for pair in steps.windows(2) {
            for (start, end) in geometry.copies(&pair[0], &pair[1]) {
                let (a, b) = (spatial(&start.x), spatial(&end.x));
                let chord = b - a;
                let s = ((target - a).dot(&chord) / chord.norm_squared()).clamp(0.0, 1.0);
                let t = start.t + s * (end.t - start.t);
                if (a + s * chord - target).norm() < 1e-9
                    && t > 1e-6
                    && found.last().is_none_or(|last| t - last > 1e-6)
                {
                    found.push(t);
                }
            }
        }
        found
    }

    fn assert_close(actual: &[f64], expected: &[f64]) {
        assert_eq!(actual.len(), expected.len(), "{actual:?} vs {expected:?}");
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() < 1e-9, "{actual:?} vs {expected:?}");
        }
    }

    /// A ray along a translated axis comes back to its start after one side, along a diagonal
    /// after sqrt 2 sides. Along the twisted axis of the half-turn space it passes the start's
    /// half-turned image after one side and the start itself only after two.
    #[test]
    fn rays_along_the_axes_return_after_one_or_two_sides() {
        let start = centre() + Vector3::new(0.3, 0.2, -0.45);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let z = Vector3::new(0.0, 0.0, 1.0);
        let torus = space(FlatQuotientKind::ThreeTorus, 4.5 * SIZE);
        assert_close(&passages(&torus, &start, &x, &start), &[2.0, 4.0, 6.0, 8.0]);
        assert_close(
            &passages(&torus, &start, &-z, &start),
            &[2.0, 4.0, 6.0, 8.0],
        );
        let diagonal = Vector3::new(1.0, -1.0, 0.0).normalize();
        let root_two = 2.0f64.sqrt() * SIZE;
        assert_close(
            &passages(&torus, &start, &diagonal, &start),
            &[root_two, 2.0 * root_two, 3.0 * root_two],
        );

        let half_turn = space(FlatQuotientKind::HalfTurn, 4.5 * SIZE);
        let turned = centre() + Vector3::new(-0.3, -0.2, -0.45);
        assert_close(&passages(&half_turn, &start, &z, &start), &[4.0, 8.0]);
        assert_close(&passages(&half_turn, &start, &z, &turned), &[2.0, 6.0]);
        assert_close(&passages(&half_turn, &start, &-z, &start), &[4.0, 8.0]);
        assert_close(
            &passages(&half_turn, &start, &x, &start),
            &[2.0, 4.0, 6.0, 8.0],
        );
        // On the axis the half-turn changes nothing.
        let on_axis = centre() + Vector3::new(0.0, 0.0, 0.3);
        assert_close(
            &passages(&half_turn, &on_axis, &z, &on_axis),
            &[2.0, 4.0, 6.0, 8.0],
        );

        let mirror = space(FlatQuotientKind::MirrorFlip, 4.5 * SIZE);
        let mirrored = centre() + Vector3::new(-0.3, 0.2, -0.45);
        assert_close(&passages(&mirror, &start, &z, &mirrored), &[2.0, 6.0]);
        assert_close(&passages(&mirror, &start, &z, &start), &[4.0, 8.0]);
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

    /// The first object hit within `max_distance` and the distance to it.
    fn first_hit<G: Geometry<Chart = CartesianChart>>(
        geometry: &G,
        objects: &Objects<G>,
        from: &Vector3<f64>,
        direction: &Vector3<f64>,
        max_distance: f64,
    ) -> Option<(usize, f64)> {
        let steps = integrate(geometry, from, direction, max_distance);
        steps.windows(2).find_map(|pair| {
            let segments = objects.segments(&pair[0], &pair[1]);
            let (index, copy, hit) = objects.nearest_hit(&segments, f64::NEG_INFINITY)?;
            let segment = segments.get(copy);
            let t = segment.start.t + hit.s * (segment.end.t - segment.start.t);
            (t <= max_distance).then_some((index, t))
        })
    }

    /// A sphere and a small marker on its +x side, seen in copies of the cube: the hits are
    /// where the images of the marker are, half-turned or mirrored beyond the z faces.
    #[test]
    fn a_ray_hits_the_images_of_an_object_where_they_should_be() {
        let ball = centre() + Vector3::new(-0.27, -0.41, 0.56);
        let marker = ball + Vector3::new(0.3, 0.0, 0.0);
        let camera = centre() + Vector3::new(0.65, 0.31, 0.06);
        for kind in KINDS {
            let geometry = space(kind, 6.0 * SIZE);
            let mut objects = Objects::new(&geometry);
            objects.add_object(Box::new(Sphere::new(0.12, texture(), point(&ball), 0.0)));
            objects.add_object(Box::new(Sphere::new(0.06, texture(), point(&marker), 0.0)));
            let domain = &geometry.domain;
            // The copy beyond face F is the image of the cube under the inverse of F's pairing,
            // the pairing of the face opposite.
            let beyond = |face: usize| domain.faces()[domain.faces()[face].paired_face].pairing;
            let twist = match kind {
                FlatQuotientKind::ThreeTorus => Matrix3::identity(),
                FlatQuotientKind::HalfTurn => {
                    Matrix3::from_diagonal(&Vector3::new(-1.0, -1.0, 1.0))
                }
                FlatQuotientKind::MirrorFlip => {
                    Matrix3::from_diagonal(&Vector3::new(-1.0, 1.0, 1.0))
                }
            };
            for (copy, twisted) in [
                (beyond(0), false),
                (beyond(0) * beyond(3), false),
                (beyond(4), true),
                (beyond(5) * beyond(1), true),
                (beyond(0) * beyond(2) * beyond(4), true),
                (beyond(4) * beyond(4), false),
            ] {
                let image = moved(&copy, &marker);
                let image_ball = moved(&copy, &ball);
                // The marker keeps its place on the ball, turned with the copy.
                let offset =
                    if twisted { twist } else { Matrix3::identity() } * Vector3::new(0.3, 0.0, 0.0);
                assert!((image - image_ball - offset).norm() < 1e-12);
                let direction = (image - camera).normalize();
                let (index, distance) = first_hit(
                    &geometry,
                    &objects,
                    &camera,
                    &direction,
                    geometry.max_distance,
                )
                .expect("the marker's image is hit");
                assert_eq!(index, 1, "{kind:?}: the ball hides the marker");
                assert!(
                    ((image - camera).norm() - 0.06 - distance).abs() < 1e-9,
                    "{kind:?}: hit at {distance}, the image is at {}",
                    (image - camera).norm()
                );
            }
        }
    }

    /// The cube's copies within `reach` of `from`: the group elements, found by walking across
    /// the faces of the tiling.
    fn tiling(domain: &FundamentalDomain, from: &Vector3<f64>, reach: f64) -> Vec<Matrix4<f64>> {
        let mut copies = vec![Matrix4::identity()];
        let mut next = 0;
        while next < copies.len() {
            let copy = copies[next];
            next += 1;
            for face in domain.faces() {
                let neighbour = copy * domain.faces()[face.paired_face].pairing;
                let near = (moved(&neighbour, &centre()) - from).norm() < reach;
                if near && !copies.iter().any(|c| (c - neighbour).norm() < 1e-9) {
                    copies.push(neighbour);
                }
            }
        }
        copies
    }

    /// Spheres (centre, radius) and triangles.
    type SceneObjects = (Vec<(Vector3<f64>, f64)>, Vec<[Vector3<f64>; 3]>);

    /// Spheres and triangles near the walls, edges and corners of the cube.
    fn scene_objects() -> SceneObjects {
        let c = centre();
        let spheres = vec![
            (c + Vector3::new(0.2, -0.1, 0.3), 0.35),
            (c + Vector3::new(0.93, 0.1, -0.2), 0.05),
            (c + Vector3::new(-0.9, 0.88, 0.0), 0.08),
            (c + Vector3::new(0.85, -0.85, 0.85), 0.12),
        ];
        let triangles = vec![
            [
                c + Vector3::new(-0.99, -0.99, 0.99),
                c + Vector3::new(-0.3, -0.98, 0.9),
                c + Vector3::new(-0.98, -0.2, 0.4),
            ],
            [
                c + Vector3::new(0.5, 0.99, -0.99),
                c + Vector3::new(0.9, 0.2, -0.99),
                c + Vector3::new(0.1, 0.6, -0.5),
            ],
        ];
        (spheres, triangles)
    }

    fn add_objects<G: Geometry<Chart = CartesianChart>>(
        objects: &mut Objects<G>,
        copies: &[Matrix4<f64>],
    ) {
        let (spheres, triangles) = scene_objects();
        for (position, radius) in spheres {
            for copy in copies {
                let position = moved(copy, &position);
                objects.add_object(Box::new(Sphere::new(
                    radius,
                    texture(),
                    point(&position),
                    0.0,
                )));
            }
        }
        let mesh: Vec<_> = copies
            .iter()
            .flat_map(|copy| {
                triangles.iter().map(|vertices| {
                    Triangle::new(vertices.map(|v| point(&moved(copy, &v)))).unwrap()
                })
            })
            .collect();
        objects.add_object(Box::new(TriangleMesh::new(mesh, texture(), 0.0).unwrap()));
    }

    /// Rays in the quotient space against rays in Euclidean space with the objects copied into
    /// every copy of the cube built from `tiling_kind`'s gluings: how many first hits differ in
    /// the object (sphere or triangles) or the distance, and how many rays hit something.
    fn tiling_mismatches(kind: FlatQuotientKind, tiling_kind: FlatQuotientKind) -> (usize, usize) {
        let max_distance = 2.5 * SIZE;
        let quotient = space(kind, max_distance);
        let mut wrapped = Objects::new(&quotient);
        add_objects(&mut wrapped, &[Matrix4::identity()]);
        let (spheres, _) = scene_objects();

        // Rays start within 0.3 sides of the centre.
        let reach = max_distance + (0.3 + 1.0) * 3.0f64.sqrt() * SIZE;
        let copies = tiling(&cube_domain(tiling_kind, SIZE, centre()), &centre(), reach);
        let euclidean = EuclideanSpace::new();
        let mut tiled = Objects::new(&euclidean);
        add_objects(&mut tiled, &copies);
        // The copies of each sphere are consecutive objects, the mesh comes last.
        let object = |index: usize| (index / copies.len()).min(spheres.len());

        let mut random = Random(7);
        let (mut mismatches, mut hits) = (0, 0);
        for _ in 0..300 {
            let from = random.in_cube(0.3 * SIZE);
            let direction = random.direction();
            let a = first_hit(&quotient, &wrapped, &from, &direction, max_distance);
            let b = first_hit(&euclidean, &tiled, &from, &direction, max_distance);
            hits += a.is_some() as usize;
            let same = match (a, b) {
                (None, None) => true,
                (Some((i, s)), Some((j, t))) => i == object(j) && (s - t).abs() < 1e-9,
                _ => false,
            };
            mismatches += !same as usize;
        }
        (mismatches, hits)
    }

    /// The key test: wrapping rays into the cube never changes a hit, compared with an explicit
    /// tiling of the cover, including near walls, edges and corners.
    #[test]
    fn wrapping_matches_an_explicit_tiling() {
        for kind in KINDS {
            let (mismatches, hits) = tiling_mismatches(kind, kind);
            assert_eq!(mismatches, 0, "{kind:?}");
            assert!(
                hits > 100,
                "{kind:?}: only {hits} of 300 rays hit something"
            );
        }
    }

    /// The comparison is sharp: gluing the z faces by plain translation where the tiling turns
    /// or mirrors them changes many hits.
    #[test]
    fn a_wrong_pairing_fails_the_tiling_comparison() {
        for tiling_kind in [FlatQuotientKind::HalfTurn, FlatQuotientKind::MirrorFlip] {
            let (mismatches, _) = tiling_mismatches(FlatQuotientKind::ThreeTorus, tiling_kind);
            assert!(
                mismatches > 30,
                "{tiling_kind:?}: only {mismatches} mismatches"
            );
        }
    }

    /// Rays stop after `max_distance`, as a closed orbit: they show black if they hit nothing.
    #[test]
    fn rays_stop_after_the_maximum_distance() {
        let geometry = space(FlatQuotientKind::HalfTurn, 7.0);
        let from = centre();
        let direction = Vector3::new(0.3, 0.4, 1.0).normalize();
        let position = point(&from);
        let momentum = FourVector::new(1.0, direction[0], direction[1], direction[2], position);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(1000, 1e4, 0.01, 1e-9),
        );
        let (ray, stop) = integrator
            .integrate(&Ray::new(0, 0, position, momentum))
            .unwrap();
        assert_eq!(
            stop,
            Some(crate::rendering::integration::integrator::StopReason::ClosedOrbitDetected)
        );
        let last = ray.last().unwrap();
        assert!((7.0..8.0).contains(&last.x[0]));
        assert!(
            ray.steps
                .iter()
                .all(|step| geometry.domain.depth(&geometry.embed(&step.x)) >= -1e-12)
        );
        assert!(ray.steps.iter().any(|step| !step.walls.is_empty()));
    }

    /// With `wrap_fade`, the copy of a ball beyond n walls is seen at `wrap_fade`^n of its
    /// brightness, whichever steps the walls were crossed in.
    #[test]
    fn wrap_fade_dims_each_copy_by_the_walls_crossed() {
        use crate::rendering::camera::Camera;
        use crate::rendering::scene::Scene;
        use crate::rendering::texture::TextureData;
        let ball = centre() + Vector3::new(-0.27, -0.41, 0.56);
        let camera_at = centre() + Vector3::new(0.65, 0.31, 0.06);
        let geometry = space(FlatQuotientKind::ThreeTorus, 6.0 * SIZE);
        let domain = &geometry.domain;
        let beyond = |face: usize| domain.faces()[domain.faces()[face].paired_face].pairing;
        let brightness = |wrap_fade: f64, image: &Vector3<f64>| {
            let mut objects = Objects::new(&geometry);
            let grey = Color::new(200, 200, 200, 255);
            let uniform = Arc::new(CheckerMapper::new(0.0, 4.0, 4.0, grey, grey));
            objects.add_object(Box::new(Sphere::new(0.12, uniform, point(&ball), 0.0)));
            let position = point(&camera_at);
            let camera = Camera::new(
                position,
                FourVector::new(1.0, 0.0, 0.0, 0.0, position),
                2.0,
                1,
                1,
                0.0,
                0.0,
                0.0,
                &geometry,
            )
            .unwrap();
            let mut scene = Scene::new(
                IntegrationConfiguration::new(100_000, 1e4, 0.01, 1e-9),
                objects,
                TextureData {
                    celestial_map: texture(),
                },
                &geometry,
                camera,
                false,
                0.0,
            );
            scene.wrap_fade = wrap_fade;
            let d = (image - camera_at).normalize();
            let momentum = FourVector::new(1.0, d[0], d[1], d[2], position);
            let sample = scene
                .color_of_ray(&Ray::new(0, 0, position, momentum))
                .unwrap();
            assert_eq!(sample.color.opacity(), 1.0);
            sample.color.y
        };
        for (copy, walls) in [
            (Matrix4::identity(), 0),
            (beyond(0), 1),
            (beyond(0) * beyond(3), 2),
            (beyond(4) * beyond(4), 2),
            (beyond(0) * beyond(2) * beyond(4), 3),
        ] {
            let image = moved(&copy, &ball);
            let ratio = brightness(0.5, &image) / brightness(1.0, &image);
            assert!(
                (ratio - 0.5f64.powi(walls)).abs() < 1e-12,
                "{walls} walls: {ratio}"
            );
        }
    }
}
