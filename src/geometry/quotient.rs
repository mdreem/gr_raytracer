//! Closed spaces as quotients of a cover by a discrete group of isometries ("closed universes").
//!
//! The quotient is represented by a fundamental domain, a convex polyhedron of the cover, whose
//! faces are glued in pairs: a ray leaving through face F re-enters through its paired face F',
//! carried over by F's pairing, an isometry of the cover. The cover's model is one in which the
//! isometries are 4 x 4 matrices and the faces linear: R^3 as the points (x, y, z, 1) with affine
//! maps, S^3 as the unit sphere of R^4 with rotations, H^3 as a hyperboloid with Lorentz
//! transformations. A point X of the model lies in the domain where n_F . X <= 0 for the normal
//! n_F of every face.
//!
//! Where the wrapping happens. The integrator keeps every step in the domain: when a step ends
//! outside, it maps the step's position and momentum back by the pairings of the faces the step
//! crossed and restarts the solver there, as after a chart switch. The step records those faces
//! (`Step::walls`), so whoever pairs it with the previous step can carry one into the other's
//! copy of the domain, as segments align charts. Objects live in the domain once. A segment that
//! crossed walls is intersected in every copy of the domain it passes through, so a hit split
//! across a wall, or near an edge or a corner, is found exactly as in an explicit tiling of the
//! cover: no margin between objects and the walls is needed, only that objects lie inside.
//!
//! Rays never escape a closed space: `QuotientSpace` stops them after `max_distance`, as the
//! 3-sphere stops them after one circuit, and a ray that has hit nothing by then shows black.

use crate::geometry::circular_orbit::OrbitKillingDecomposition;
use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{
    ConstantsOfMotion, GeodesicSolver, Geometry, HasChart, InnerProduct, Signature,
    SupportQuantities,
};
use crate::geometry::point::Point;
use crate::geometry::tetrad::Tetrad;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::{IntegrationError, Step};
use crate::rendering::light::temperature::TemperatureComputer;
use nalgebra::{Matrix4, Vector4};

/// Most walls a single step may cross: three where a step passes near a vertex of a polyhedron
/// with three faces at each vertex (cube, dodecahedron), more only where steps are as long as
/// the domain is wide; integration fails beyond this.
pub const MAX_WALLS: usize = 6;

/// The faces of the fundamental domain a step left through, in order, before its end was
/// mapped back into the domain by their pairings. Empty for steps that stayed inside and in
/// spaces that are not quotients.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct Walls {
    faces: [u8; MAX_WALLS],
    len: u8,
}

impl Walls {
    pub const NONE: Walls = Walls {
        faces: [0; MAX_WALLS],
        len: 0,
    };

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn len(&self) -> usize {
        self.len as usize
    }

    pub fn faces(&self) -> impl DoubleEndedIterator<Item = usize> + '_ {
        self.faces[..self.len as usize].iter().map(|&f| f as usize)
    }

    fn push(&mut self, face: usize) -> bool {
        if (self.len as usize) < MAX_WALLS {
            self.faces[self.len as usize] = face as u8;
            self.len += 1;
            true
        } else {
            false
        }
    }
}

/// A face of the fundamental domain with the isometry that glues it to its paired face.
#[derive(Clone, Debug)]
pub struct Face {
    /// Points X of the model inside the domain have `normal . X <= 0`. For flat space normalised
    /// so that `normal . X` is the distance from the face's plane.
    pub normal: Vector4<f64>,
    /// Maps a ray leaving through this face back into the domain through the paired face.
    pub pairing: Matrix4<f64>,
    /// The face this one is glued to; its pairing is the inverse of this one's.
    pub paired_face: usize,
}

/// A convex polyhedron of the cover with its faces glued in pairs.
#[derive(Clone, Debug)]
pub struct FundamentalDomain {
    faces: Vec<Face>,
}

impl FundamentalDomain {
    /// Checks that the gluing is consistent: faces paired both ways, pairings inverse to each
    /// other.
    pub fn new(faces: Vec<Face>) -> Result<Self, String> {
        if faces.len() > u8::MAX as usize {
            return Err(format!("{} faces are too many", faces.len()));
        }
        for (index, face) in faces.iter().enumerate() {
            let paired = faces.get(face.paired_face).ok_or_else(|| {
                format!(
                    "face {index} is paired with face {}, which does not exist",
                    face.paired_face
                )
            })?;
            if paired.paired_face != index {
                return Err(format!(
                    "face {index} is paired with face {}, which is paired with face {}",
                    face.paired_face, paired.paired_face
                ));
            }
            let product = paired.pairing * face.pairing;
            if (product - Matrix4::identity()).abs().max() > 1e-9 {
                return Err(format!(
                    "the pairings of faces {index} and {} are not inverse to each other",
                    face.paired_face
                ));
            }
        }
        Ok(FundamentalDomain { faces })
    }

    pub fn faces(&self) -> &[Face] {
        &self.faces
    }

    /// How deep `x` lies inside the domain: the smallest `-normal . x` over the faces, negative
    /// outside. In flat space the distance to the nearest face's plane.
    pub fn depth(&self, x: &Vector4<f64>) -> f64 {
        self.faces
            .iter()
            .map(|face| -face.normal.dot(x))
            .fold(f64::INFINITY, f64::min)
    }

    /// The walls the chord from `from`, inside the domain, to `to` leaves through, in order, until
    /// its end lies inside the copy of the domain it reached: walk along the chord, and at each
    /// exit carry both ends over by the pairing of the face it leaves through.
    ///
    /// The chord orders the crossings as the geodesic does: in flat space it is the geodesic; on
    /// S^3 and H^3 the faces are hyperplanes through the origin of the model, and the arc of a
    /// short geodesic is a positive combination of its ends, so a face's linear function changes
    /// sign once along both, in the same order.
    pub fn walls_crossed(
        &self,
        from: &Vector4<f64>,
        to: &Vector4<f64>,
    ) -> Result<Walls, RaytracerError> {
        let (mut a, mut b) = (*from, *to);
        let mut walls = Walls::NONE;
        let mut along = 0.0;
        loop {
            // The chord leaves the current copy through the face whose half-space it leaves
            // first, past the point where it entered the copy.
            let mut exit: Option<(usize, f64)> = None;
            for (index, face) in self.faces.iter().enumerate() {
                let (at_a, at_b) = (face.normal.dot(&a), face.normal.dot(&b));
                if at_b <= 0.0 {
                    continue;
                }
                let crossing = if at_a < at_b {
                    (at_a / (at_a - at_b)).max(along)
                } else {
                    along
                };
                if exit.is_none_or(|(_, first)| crossing < first) {
                    exit = Some((index, crossing));
                }
            }
            let Some((face, crossing)) = exit else {
                return Ok(walls);
            };
            if !walls.push(face) {
                return Err(RaytracerError::IntegrationError(
                    IntegrationError::TooManyWalls,
                ));
            }
            along = crossing;
            let pairing = &self.faces[face].pairing;
            a = pairing * a;
            b = pairing * b;
        }
    }

    /// The isometry that carries a point across `walls`: the product of their pairings.
    pub fn across(&self, walls: &Walls) -> Matrix4<f64> {
        walls.faces().fold(Matrix4::identity(), |product, face| {
            self.faces[face].pairing * product
        })
    }
}

/// A geometry that can serve as the cover of a quotient: its points embed into a model where
/// isometries act as matrices (see the module documentation).
pub trait CoverSpace: Geometry {
    fn embed(&self, position: &Point<Self::Chart>) -> Vector4<f64>;
    /// The point `isometry` maps `position` to, in the same chart.
    fn move_point(
        &self,
        isometry: &Matrix4<f64>,
        position: &Point<Self::Chart>,
    ) -> Point<Self::Chart>;
    /// The push-forward of `vector` by `isometry`, at the moved point, in the same chart. Leaves
    /// the time component alone: the isometries act on space only.
    fn move_vector(
        &self,
        isometry: &Matrix4<f64>,
        vector: &FourVector<Self::Chart>,
    ) -> FourVector<Self::Chart>;
}

/// What the integrator and the objects need of a quotient space, through `Geometry::quotient`.
pub trait Quotient<C: GeometryChart>: Sync {
    fn domain(&self) -> &FundamentalDomain;
    fn embed(&self, position: &Point<C>) -> Vector4<f64>;
    /// The step moved by `isometry`, position and momentum alike.
    fn move_step(&self, isometry: &Matrix4<f64>, step: &Step<C>) -> Step<C>;

    /// `step`, reached from `from` inside the domain, back in the domain if it ended outside,
    /// with the walls it crossed.
    fn wrap(&self, from: &Point<C>, step: &Step<C>) -> Result<Step<C>, RaytracerError> {
        let domain = self.domain();
        let walls = domain.walls_crossed(&self.embed(from), &self.embed(&step.x))?;
        if walls.is_empty() {
            return Ok(step.clone());
        }
        let mut wrapped = self.move_step(&domain.across(&walls), step);
        wrapped.walls = walls;
        Ok(wrapped)
    }

    /// The step from `start` to `end`, which crossed `end.walls`, in each copy of the domain it
    /// passes through: first in the copy `start` is in, ending outside it, then in each copy
    /// beyond the next wall, last in the copy `end` is in. Every part of the step lies in one
    /// of these copies, so objects inside the domain hit by the step are hit by one of these
    /// pairs. Both ends must be in the same chart; each copy is carried into the chart of the
    /// atlas best suited at its end, since an isometry can take a point close to the point at
    /// infinity of the chart it is in.
    fn copies(&self, start: &Step<C>, end: &Step<C>) -> Vec<(Step<C>, Step<C>)> {
        let domain = self.domain();
        let faces: Vec<usize> = end.walls.faces().collect();
        // Copy j: the start moved across the first j walls, the end back across the others.
        let mut starts = vec![start.clone()];
        let mut forward = Matrix4::identity();
        for &face in &faces {
            forward = domain.faces()[face].pairing * forward;
            starts.push(self.move_step(&forward, start));
        }
        let mut ends = vec![end.clone()];
        let mut back = Matrix4::identity();
        for &face in faces.iter().rev() {
            back = domain.faces()[domain.faces()[face].paired_face].pairing * back;
            ends.push(self.move_step(&back, end));
        }
        ends.reverse();
        starts
            .into_iter()
            .zip(ends)
            .map(|(start, end)| {
                let chart = end.x.chart.best_chart(&end.x);
                let (mut start, mut end) = (start.in_chart(chart), end.in_chart(chart));
                start.walls = Walls::NONE;
                end.walls = Walls::NONE;
                (start, end)
            })
            .collect()
    }
}

/// The quotient of `cover` by the group the face pairings of `domain` generate.
pub struct QuotientSpace<G: CoverSpace> {
    pub cover: G,
    pub domain: FundamentalDomain,
    /// Rays stop at the end of the first step that takes them this far, as measured by static
    /// observers; that step is still intersected.
    pub max_distance: f64,
}

impl<G: CoverSpace> QuotientSpace<G> {
    /// Fails unless `position` lies in the fundamental domain: a camera outside it would see the
    /// objects of the copy it is in, but its rays would start outside the domain.
    pub fn check_inside(
        &self,
        what: &str,
        position: &Point<G::Chart>,
    ) -> Result<(), RaytracerError> {
        let depth = self.domain.depth(&self.cover.embed(position));
        if depth >= 0.0 {
            Ok(())
        } else {
            Err(RaytracerError::InvalidConfiguration(format!(
                "The {what} {:?} lies outside the fundamental domain (by {:.3e}).",
                position.vector, -depth
            )))
        }
    }
}

impl<G: CoverSpace> Quotient<G::Chart> for QuotientSpace<G> {
    fn domain(&self) -> &FundamentalDomain {
        &self.domain
    }

    fn embed(&self, position: &Point<G::Chart>) -> Vector4<f64> {
        self.cover.embed(position)
    }

    fn move_step(&self, isometry: &Matrix4<f64>, step: &Step<G::Chart>) -> Step<G::Chart> {
        Step {
            x: self.cover.move_point(isometry, &step.x),
            p: self.cover.move_vector(isometry, &step.p),
            t: step.t,
            step: step.step,
            walls: step.walls,
        }
    }
}

impl<G: CoverSpace> HasChart for QuotientSpace<G> {
    type Chart = G::Chart;
}

impl<G: CoverSpace> InnerProduct for QuotientSpace<G> {
    fn inner_product(
        &self,
        position: &Point<G::Chart>,
        v: &FourVector<G::Chart>,
        w: &FourVector<G::Chart>,
    ) -> f64 {
        self.cover.inner_product(position, v, w)
    }
}

impl<G: CoverSpace> Signature for QuotientSpace<G> {
    fn signature(&self) -> [f64; 4] {
        self.cover.signature()
    }
}

impl<G: CoverSpace> SupportQuantities for QuotientSpace<G> {
    fn get_stationary_velocity_at(&self, position: &Point<G::Chart>) -> FourVector<G::Chart> {
        self.cover.get_stationary_velocity_at(position)
    }

    fn get_zamo_velocity_at(&self, position: &Point<G::Chart>) -> FourVector<G::Chart> {
        self.cover.get_zamo_velocity_at(position)
    }

    fn get_circular_orbit_velocity_at(
        &self,
        position: &Point<G::Chart>,
    ) -> Result<FourVector<G::Chart>, RaytracerError> {
        self.cover.get_circular_orbit_velocity_at(position)
    }

    fn axial_killing_vector(&self, position: &Point<G::Chart>) -> FourVector<G::Chart> {
        self.cover.axial_killing_vector(position)
    }

    fn circular_orbit_killing_coefficients(
        &self,
        position: &Point<G::Chart>,
    ) -> Result<OrbitKillingDecomposition, RaytracerError> {
        self.cover.circular_orbit_killing_coefficients(position)
    }

    fn get_temperature_computer(
        &self,
        temperature: f64,
        inner_radius: f64,
        outer_radius: f64,
    ) -> Result<Box<dyn TemperatureComputer>, RaytracerError> {
        self.cover
            .get_temperature_computer(temperature, inner_radius, outer_radius)
    }
}

impl<G: CoverSpace> Geometry for QuotientSpace<G> {
    fn get_tetrad_at(&self, position: &Point<G::Chart>) -> Tetrad<G::Chart> {
        self.cover.get_tetrad_at(position)
    }

    fn lorentz_transformation(
        &self,
        position: &Point<G::Chart>,
        velocity: &FourVector<G::Chart>,
    ) -> Matrix4<f64> {
        self.cover.lorentz_transformation(position, velocity)
    }

    fn inside_horizon(&self, position: &Point<G::Chart>) -> bool {
        self.cover.inside_horizon(position)
    }

    /// Stop after `max_distance`, or wherever the cover stops. The cover is static with
    /// g_tt = 1 (and the isometries leave t alone), so |t| is the distance travelled from the
    /// camera at t = 0.
    fn closed_orbit(
        &self,
        position: &Point<G::Chart>,
        step_index: usize,
        max_steps: usize,
    ) -> bool {
        position[0].abs() >= self.max_distance
            || self.cover.closed_orbit(position, step_index, max_steps)
    }

    fn get_geodesic_solver(
        &self,
        momentum: &FourVector<G::Chart>,
    ) -> Box<dyn GeodesicSolver<Chart = G::Chart>> {
        self.cover.get_geodesic_solver(momentum)
    }

    fn get_radial_coordinate(&self, position: &Point<G::Chart>) -> f64 {
        self.cover.get_radial_coordinate(position)
    }

    fn integration_chart(&self, position: &Point<G::Chart>) -> G::Chart {
        self.cover.integration_chart(position)
    }

    fn step_parameter_scale(&self, position: &Point<G::Chart>) -> f64 {
        self.cover.step_parameter_scale(position)
    }

    fn singular_disc_radius(&self) -> Option<f64> {
        self.cover.singular_disc_radius()
    }

    fn unit_three_sphere_embedding(&self, position: &Point<G::Chart>) -> Option<Vector4<f64>> {
        self.cover.unit_three_sphere_embedding(position)
    }

    fn quotient(&self) -> Option<&dyn Quotient<G::Chart>> {
        Some(self)
    }

    /// Only the energy: the pairings are isometries of space, but not symmetries about a common
    /// axis, so the cover's angular momenta jump at the walls.
    fn get_constants_of_motion(
        &self,
        position: &Point<G::Chart>,
        momentum: &FourVector<G::Chart>,
    ) -> ConstantsOfMotion {
        let mut constants = ConstantsOfMotion::default();
        for &(name, value) in self
            .cover
            .get_constants_of_motion(position, momentum)
            .as_slice()
        {
            if name == "E" {
                constants.push(name, value);
            }
        }
        constants
    }
}

/// Helpers for comparing a quotient space with the explicit tiling of its cover.
#[cfg(test)]
pub(crate) mod testing {
    use super::*;
    use crate::geometry::atlases::Atlas;
    use crate::rendering::light::radiance::Radiance;
    use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};
    use crate::scene_objects::objects::Objects;

    /// The image g T of an object T of a quotient's domain in its cover, for the tiling: a ray
    /// meets it where the ray moved by g^-1 meets T.
    ///
    /// Objects of a curved cover cannot simply be copied: triangles flat in a conformal chart
    /// (stereographic, Poincare ball) are not carried onto triangles flat in a chart by the
    /// cover's isometries, which are Moebius maps of the charts, so copies built from moved
    /// vertices would differ from the images by the triangles' flatness deviation.
    pub(crate) struct Image<G: CoverSpace + Clone> {
        pub inner: Box<dyn Hittable<G::Chart>>,
        pub cover: G,
        pub to_copy: Matrix4<f64>,
        pub from_copy: Matrix4<f64>,
        /// The image lies within `reach` of `centre`, a point of the model, as `distance`
        /// measures; segments farther than their own length are skipped.
        pub centre: Vector4<f64>,
        pub reach: f64,
        pub distance: fn(&Vector4<f64>, &Vector4<f64>) -> f64,
    }

    impl<G: CoverSpace + Clone> Image<G> {
        fn pulled_back(
            &self,
            segment: &Segment<G::Chart>,
            geometry: &dyn Geometry<Chart = G::Chart>,
        ) -> Option<Segment<G::Chart>> {
            let (a, b) = (
                self.cover.embed(&segment.start.x),
                self.cover.embed(&segment.end.x),
            );
            let near = (self.distance)(&a, &self.centre).min((self.distance)(&b, &self.centre));
            if near > self.reach + (self.distance)(&a, &b) {
                return None;
            }
            let moved = |step: &Step<G::Chart>| Step {
                x: self.cover.move_point(&self.from_copy, &step.x),
                p: self.cover.move_vector(&self.from_copy, &step.p),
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

    impl<G: CoverSpace + Clone> Hittable<G::Chart> for Image<G> {
        fn intersects(
            &self,
            segment: &Segment<G::Chart>,
            geometry: &dyn Geometry<Chart = G::Chart>,
        ) -> Option<Intersection<G::Chart>> {
            self.intersects_after(segment, geometry, f64::NEG_INFINITY)
        }

        fn intersects_after(
            &self,
            segment: &Segment<G::Chart>,
            geometry: &dyn Geometry<Chart = G::Chart>,
            after: f64,
        ) -> Option<Intersection<G::Chart>> {
            let pulled = self.pulled_back(segment, geometry)?;
            let hit = self.inner.intersects_after(&pulled, geometry, after)?;
            Some(Intersection {
                intersection_point: self
                    .cover
                    .move_point(&self.to_copy, &hit.intersection_point),
                ..hit
            })
        }

        fn color_at_uv(
            &self,
            data: &ColorComputationData<G::Chart>,
            geometry: &dyn Geometry<Chart = G::Chart>,
        ) -> Result<Radiance, RaytracerError> {
            self.inner.color_at_uv(data, geometry)
        }

        fn energy_of_emitter(
            &self,
            geometry: &dyn Geometry<Chart = G::Chart>,
            step: &Step<G::Chart>,
        ) -> Result<f64, RaytracerError> {
            self.inner.energy_of_emitter(geometry, step)
        }

        fn temperature_of_emitter(
            &self,
            point: &Point<G::Chart>,
            geometry: &dyn Geometry<Chart = G::Chart>,
        ) -> Result<f64, RaytracerError> {
            self.inner.temperature_of_emitter(point, geometry)
        }
    }

    /// The first object hit along `steps` within `max_distance` and the distance to it, the
    /// time coordinate there (rays forwards in time, g_tt = 1).
    pub(crate) fn first_hit<G: Geometry>(
        objects: &Objects<G>,
        steps: &[Step<G::Chart>],
        max_distance: f64,
    ) -> Option<(usize, f64)> {
        steps.windows(2).find_map(|pair| {
            let segments = objects.segments(&pair[0], &pair[1]);
            let (index, copy, hit) = objects.nearest_hit(&segments, f64::NEG_INFINITY)?;
            let segment = segments.get(copy);
            let t = segment.start.x[0] + hit.s * (segment.end.x[0] - segment.start.x[0]);
            (t <= max_distance).then_some((index, t))
        })
    }

    /// The group elements whose copies of the domain have their centre within `reach` of
    /// `centre` (both points of the model, with the model's `distance`): found by walking across
    /// the faces of the tiling from the domain itself, its centre `origin`. The group acts
    /// freely, so copies are told apart by their centres, which lie at least the domain's
    /// inradius apart.
    pub(crate) fn tiling(
        domain: &FundamentalDomain,
        origin: &Vector4<f64>,
        reach: f64,
        distance: fn(&Vector4<f64>, &Vector4<f64>) -> f64,
    ) -> Vec<Matrix4<f64>> {
        let key = |centre: &Vector4<f64>| {
            let scale = 1e-6 * centre.norm().max(1.0);
            centre.map(|c| (c / scale).round() as i64)
        };
        let mut seen = std::collections::HashSet::new();
        seen.insert(key(origin));
        let mut copies = vec![Matrix4::identity()];
        let mut next = 0;
        while next < copies.len() {
            let copy = copies[next];
            next += 1;
            for face in domain.faces() {
                let neighbour: Matrix4<f64> = copy * domain.faces()[face.paired_face].pairing;
                let centre: Vector4<f64> = neighbour * origin;
                if distance(&centre, origin) < reach && seen.insert(key(&centre)) {
                    copies.push(neighbour);
                }
            }
        }
        copies
    }
}
