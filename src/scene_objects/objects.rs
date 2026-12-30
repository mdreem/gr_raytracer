use crate::geometry::atlases::Atlas;
use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::geometry::quotient::Walls;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::light::redshift::{RayFrequencyData, RedshiftComputer};
use crate::rendering::texture::TemperatureData;
use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};

/// Build the integration `Step` at the exact object intersection: the position
/// is the already-solved intersection point (exact, not interpolated), and the
/// momentum is linearly interpolated between `y_start` (t = 0) and `y_end`
/// (t = 1). `Objects::hits` replaces that momentum by the more accurate
/// `Segment::momentum_at` where the segment has a length; this linear one is
/// the fallback. Using the exact intersection point for position
/// avoids the mismatch that comes from interpolating curvilinear coordinates
/// (r, theta, phi) along what is really a straight line in Cartesian space.
///
/// `Hittable::intersects` implementations report their point in whatever chart
/// of the atlas they are defined in, which need not be the chart of the
/// segment that `energy_of_emitter`'s inner products and velocity fields
/// assume. The point must have been transitioned into `y_start`/`y_end`'s
/// chart before it is used as the step's position.
fn step_at_intersection<C: CartesianConvertible>(
    y_start: &Step<C>,
    y_end: &Step<C>,
    intersection_point: Point<C>,
    t: f64,
) -> Step<C> {
    // Ensure all the chart enums align.
    debug_assert_eq!(y_start.x.chart, y_end.x.chart);
    debug_assert_eq!(y_start.p.at.chart, y_end.p.at.chart);
    debug_assert_eq!(y_start.x.chart, intersection_point.chart);
    let s = 1.0 - t;
    Step {
        t: s * y_start.t + t * y_end.t,
        step: y_start.step,
        walls: Walls::NONE,
        x: intersection_point,
        p: FourVector::new(
            s * y_start.p[0] + t * y_end.p[0],
            s * y_start.p[1] + t * y_end.p[1],
            s * y_start.p[2] + t * y_end.p[2],
            s * y_start.p[3] + t * y_end.p[3],
            intersection_point,
        ),
    }
}

/// Hits closer than this along a segment, in segment parameter, are one hit.
const SAME_HIT: f64 = 1e-9;
/// Bound on the hits looked for within one segment.
const MAX_HITS_PER_SEGMENT: usize = 16;

/// The copies of a segment that `Objects::segments` returns, in order: without a heap allocation
/// for the common segment that crossed no walls.
pub(crate) struct SegmentCopies<C: GeometryChart> {
    first: Segment<C>,
    more: Vec<Segment<C>>,
}

impl<C: GeometryChart> SegmentCopies<C> {
    pub(crate) fn iter(&self) -> impl Iterator<Item = &Segment<C>> {
        std::iter::once(&self.first).chain(&self.more)
    }

    pub(crate) fn get(&self, copy: usize) -> &Segment<C> {
        if copy == 0 {
            &self.first
        } else {
            &self.more[copy - 1]
        }
    }
}

pub struct Objects<'a, G: Geometry> {
    geometry: &'a G,
    objects: Vec<Box<dyn Hittable<G::Chart>>>,
    /// Radius of a ball around the origin of the Cartesian view that holds all objects,
    /// infinite if one of them has no such bound.
    bounding_radius: f64,
}

impl<'a, G: Geometry> Objects<'a, G> {
    pub fn new(geometry: &'a G) -> Self {
        Self {
            geometry,
            objects: Vec::new(),
            bounding_radius: 0.0,
        }
    }

    pub fn add_object(&mut self, hittable: Box<dyn Hittable<G::Chart>>) {
        let radius = hittable
            .bounding_radius(self.geometry)
            .unwrap_or(f64::INFINITY);
        self.bounding_radius = self.bounding_radius.max(radius);
        self.objects.push(hittable);
    }

    /// Whether the segment from `y_start` to `y_end` certainly stays outside the ball that holds
    /// all objects. Most steps of a ray are out there, and this bound costs far less than one
    /// object's intersection test.
    ///
    /// Objects follow the ray along the cubic Hermite curve or the chord between the ends in the
    /// Cartesian view. Both lie in the hull of the curve's Bézier control points, so within
    /// |chord| + (|m0| + |m1|) / 3 of the start, with m the end velocities times the step.
    fn misses_all_objects(&self, y_start: &Step<G::Chart>, y_end: &Step<G::Chart>) -> bool {
        if !self.bounding_radius.is_finite()
            || y_start.x.chart != y_end.x.chart
            || self.geometry.quotient().is_some()
        {
            return false;
        }
        let chart = y_start.x.chart;
        // At most the distance from the origin of the view, in every chart with a length bound.
        let radius = |step: &Step<G::Chart>| step.x.radial_distance_spatial_part_squared().sqrt();
        let (r_start, r_end) = (radius(y_start), radius(y_end));
        if r_start <= self.bounding_radius {
            return false;
        }
        let chord = G::Chart::view_length_bound(
            chart,
            r_start.min(r_end),
            r_start.max(r_end),
            &(y_end.x.vector - y_start.x.vector).fixed_rows::<3>(1).into(),
        );
        let h = (y_end.t - y_start.t).abs();
        let tangent = |step: &Step<G::Chart>, r: f64| {
            h * self.geometry.step_parameter_scale(&step.x).abs()
                * G::Chart::view_length_bound(chart, r, r, &step.p.get_spatial_vector())
        };
        let reach = chord + (tangent(y_start, r_start) + tangent(y_end, r_end)) / 3.0;
        // The margin covers rounding. A NaN compares false: such segments are tested.
        r_start - reach > self.bounding_radius * (1.0 + 1e-9)
    }

    /// The colour of the nearest hit along the segment from `y_start` to `y_end`, if any.
    #[cfg(test)]
    pub fn intersects(
        &self,
        y_start: &Step<G::Chart>,
        y_end: &Step<G::Chart>,
        frequency: &RayFrequencyData,
        remaining_steps: &[Step<G::Chart>],
    ) -> Result<Option<Radiance>, RaytracerError> {
        Ok(self
            .hits(y_start, y_end, frequency, remaining_steps, 1)?
            .pop()
            .map(|(color, _)| color))
    }

    /// The colours of all hits along the segment from `y_start` to `y_end`, nearest first, each
    /// with the number of walls of a quotient space's fundamental domain the segment crossed
    /// before it (the copy of the domain it is in, see `Quotient::copies`).
    ///
    /// The step size can be rather large, so several surfaces may lie within one segment: after
    /// each hit the objects are searched again beyond it, until a hit is opaque. Hits less than
    /// `SAME_HIT` apart along the segment count once, such as those of a ray through the edge
    /// two triangles of a mesh share.
    pub fn intersections(
        &self,
        y_start: &Step<G::Chart>,
        y_end: &Step<G::Chart>,
        frequency: &RayFrequencyData,
        remaining_steps: &[Step<G::Chart>],
    ) -> Result<Vec<(Radiance, usize)>, RaytracerError> {
        self.hits(
            y_start,
            y_end,
            frequency,
            remaining_steps,
            MAX_HITS_PER_SEGMENT,
        )
    }

    /// The segment from `y_start` to `y_end` in the chart of the end, once for each copy of the
    /// fundamental domain it passes through if it crossed walls of a quotient space.
    pub(crate) fn segments(
        &self,
        y_start: &Step<G::Chart>,
        y_end: &Step<G::Chart>,
    ) -> SegmentCopies<G::Chart> {
        // Right after a chart switch the two ends of a segment are in different charts. Express
        // the start in the end's chart, so that objects interpolate within one chart.
        let aligned_start;
        let y_start = if y_start.x.chart != y_end.x.chart {
            aligned_start = y_start.in_chart(y_end.x.chart);
            &aligned_start
        } else {
            y_start
        };
        match self.geometry.quotient() {
            Some(quotient) if !y_end.walls.is_empty() => {
                let mut copies = quotient
                    .copies(y_start, y_end)
                    .into_iter()
                    .map(|(start, end)| Segment::new(&start, &end, self.geometry));
                SegmentCopies {
                    first: copies.next().expect("a step is in at least one copy"),
                    more: copies.collect(),
                }
            }
            _ => SegmentCopies {
                first: Segment::new(y_start, y_end, self.geometry),
                more: Vec::new(),
            },
        }
    }

    /// The nearest hit beyond segment parameter `after` over all objects and all `segments`,
    /// which are copies of one step: the object's index, the copy's index and the hit. The
    /// object hit nearest wins; the first one given on ties.
    pub(crate) fn nearest_hit(
        &self,
        segments: &SegmentCopies<G::Chart>,
        after: f64,
    ) -> Option<(usize, usize, Intersection<G::Chart>)> {
        let mut nearest: Option<(usize, usize, Intersection<G::Chart>)> = None;
        for (copy, segment) in segments.iter().enumerate() {
            for (index, hittable) in self.objects.iter().enumerate() {
                if let Some(intersection) = hittable.intersects_after(segment, self.geometry, after)
                    && nearest
                        .as_ref()
                        .is_none_or(|(_, _, nearest)| intersection.s < nearest.s)
                {
                    nearest = Some((index, copy, intersection));
                }
            }
        }
        nearest
    }

    /// The colours of the first `max_hits` hits along the segment, nearest first, with the
    /// index of the copy of the segment each is in.
    fn hits(
        &self,
        y_start: &Step<G::Chart>,
        y_end: &Step<G::Chart>,
        frequency: &RayFrequencyData,
        remaining_steps: &[Step<G::Chart>],
        max_hits: usize,
    ) -> Result<Vec<(Radiance, usize)>, RaytracerError> {
        if self.misses_all_objects(y_start, y_end) {
            return Ok(Vec::new());
        }
        let redshift_computer = RedshiftComputer::new(self.geometry);
        let segments = self.segments(y_start, y_end);
        let mut colors = Vec::new();
        let mut after = f64::NEG_INFINITY;
        while colors.len() < max_hits {
            let Some((index, copy, intersection_data)) = self.nearest_hit(&segments, after) else {
                break;
            };
            let hittable = &self.objects[index];
            let segment = segments.get(copy);
            after = intersection_data.s + SAME_HIT;

            // Exact atlas transition, not via the Cartesian view.
            let hit_point = intersection_data.intersection_point;
            let intersection_point = hit_point
                .chart
                .transition_point(&hit_point, segment.chart());
            let mut intersection_step = step_at_intersection(
                &segment.start,
                &segment.end,
                intersection_point,
                intersection_data.s,
            );
            if let Some(momentum) =
                segment.momentum_at(intersection_data.s, &intersection_point, self.geometry)
            {
                intersection_step.p = momentum;
            }
            let emitter_energy = match hittable.energy_of_emitter_from_constants(
                self.geometry,
                &intersection_point,
                frequency,
            )? {
                Some(energy) => energy,
                None => hittable.energy_of_emitter(self.geometry, &intersection_step)?,
            };
            let redshift = redshift_computer
                .compute_redshift_from_energies(emitter_energy, frequency.observer_energy);
            let temperature =
                hittable.temperature_of_emitter(&intersection_point, self.geometry)?;

            let color_computation_data = ColorComputationData {
                uv: intersection_data.uv,
                temperature_data: TemperatureData {
                    redshift,
                    temperature,
                },
                frequency: *frequency,
                remaining_steps,
            };
            let color = hittable.color_at_uv(&color_computation_data, self.geometry)?;
            colors.push((color, copy));
            if color.opacity() >= 1.0 {
                break;
            }
        }
        Ok(colors)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::coordinates::cartesian::CartesianChart;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::point::Point;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::rendering::light::color::Color;
    use crate::rendering::texture::CheckerMapper;
    use crate::scene_objects::sphere::Sphere;
    use approx::assert_abs_diff_eq;
    use std::sync::Arc;

    /// Flat-space stand-in for the per-ray conserved quantities: an emitter
    /// at rest sees g = observer_energy / p_t = 1.
    fn unit_frequency() -> RayFrequencyData {
        RayFrequencyData {
            observer_energy: 1.0,
            p_t: 1.0,
            p_phi: 0.0,
        }
    }

    fn create_sphere_at(
        x: f64,
        y: f64,
        z: f64,
        radius: f64,
        color: u8,
    ) -> Box<dyn Hittable<CartesianChart>> {
        Box::new(Sphere::new(
            radius,
            Arc::new(CheckerMapper::new(
                3.0,
                5.0,
                5.0,
                Color::new(color, color, color, 255),
                Color::new(color, color, color, 255),
            )),
            Point::new_cartesian(0.0, x, y, z),
            0.0,
        ))
    }
    #[test]
    fn test_add_and_intersect_two_sphere() {
        let geometry = EuclideanSpace::new();
        let mut objects = Objects::new(&geometry);
        let closer_sphere = create_sphere_at(0.0, 0.0, 0.0, 1.0, 100);
        let farther_sphere = create_sphere_at(0.0, 0.0, 1.0, 1.0, 200);

        objects.add_object(farther_sphere);
        objects.add_object(closer_sphere);

        let step_start = Step {
            t: 0.0,
            step: 0,
            walls: Walls::NONE,
            x: Point::new_cartesian(0.0, 0.0, 0.0, -3.0),
            p: FourVector::new(
                1.0,
                0.0,
                0.0,
                0.0,
                Point::new_cartesian(0.0, 0.0, 0.0, -3.0),
            ),
        };
        let step_end = Step {
            t: 100.0,
            step: 1000,
            walls: Walls::NONE,
            x: Point::new_cartesian(0.0, 0.0, 0.0, 3.0),
            p: FourVector::new(1.0, 0.0, 0.0, 0.0, Point::new_cartesian(0.0, 0.0, 0.0, 3.0)),
        };

        let result = objects
            .intersects(&step_start, &step_end, &unit_frequency(), &[])
            .unwrap();
        assert!(result.is_some());
    }

    #[test]
    fn test_add_and_intersect_spheres_inside_each_other() {
        let step_start = Step {
            t: 0.0,
            step: 0,
            walls: Walls::NONE,
            x: Point::new_cartesian(0.0, 0.0, 0.0, -3.0),
            p: FourVector::new(
                1.0,
                0.0,
                0.0,
                0.0,
                Point::new_cartesian(0.0, 0.0, 0.0, -3.0),
            ),
        };
        let step_end = Step {
            t: 100.0,
            step: 1000,
            walls: Walls::NONE,
            x: Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
            p: FourVector::new(1.0, 0.0, 0.0, 0.0, Point::new_cartesian(0.0, 0.0, 0.0, 0.0)),
        };

        let geometry = EuclideanSpace::new();
        let mut objects_setup_1 = Objects::new(&geometry);
        let closer_sphere = create_sphere_at(0.0, 0.0, 0.0, 2.0, 100);
        let farther_sphere = create_sphere_at(0.0, 0.0, 1.0, 1.0, 200);

        objects_setup_1.add_object(farther_sphere);
        objects_setup_1.add_object(closer_sphere);

        let result_1 = objects_setup_1
            .intersects(&step_start, &step_end, &unit_frequency(), &[])
            .unwrap();
        assert!(result_1.is_some());
        assert_abs_diff_eq!(result_1.unwrap().x, 0.121, epsilon = 1e-2);

        let mut objects_setup_2 = Objects::new(&geometry);
        let closer_sphere = create_sphere_at(0.0, 0.0, 0.0, 2.0, 100);
        let farther_sphere = create_sphere_at(0.0, 0.0, 1.0, 1.0, 200);
        objects_setup_2.add_object(closer_sphere);
        objects_setup_2.add_object(farther_sphere);

        let result_2 = objects_setup_2
            .intersects(&step_start, &step_end, &unit_frequency(), &[])
            .unwrap();
        assert!(result_2.is_some());
        assert_abs_diff_eq!(result_2.unwrap().x, 0.121, epsilon = 1e-2);
    }

    #[test]
    fn test_intersect_disc_with_schwarzschild_native_spherical_steps() {
        // Regression test: Schwarzschild's native coordinate system is
        // Spherical, but Disc::intersects always tags its returned
        // intersection point Cartesian. An inclined (non-equatorial) ray
        // that crosses the disc plane must not panic or silently misread
        // the mismatched coordinate tags when building the emitter step.
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::rendering::light::temperature::ConstantTemperatureComputer;
        use crate::scene_objects::disc::Disc;

        let geometry = Schwarzschild::new(2.0, 1e-4);
        let mut objects = Objects::new(&geometry);
        objects.add_object(Box::new(Disc::new(
            4.0,
            10.0,
            Arc::new(CheckerMapper::new(
                3.0,
                5.0,
                5.0,
                Color::new(100, 100, 100, 255),
                Color::new(200, 200, 200, 255),
            )),
            Box::new(ConstantTemperatureComputer::new(5000.0)),
            1.0,
        )));

        // r = 6 (inside the disc annulus), phi = 0, theta straddling the
        // equatorial plane pi/2 where the disc lives.
        let step_start = Step {
            t: 0.0,
            step: 0,
            walls: Walls::NONE,
            x: Point::new_spherical(0.0, 6.0, std::f64::consts::FRAC_PI_2 - 0.3, 0.0),
            p: FourVector::new(
                1.0,
                0.0,
                0.1,
                0.0,
                Point::new_spherical(0.0, 6.0, std::f64::consts::FRAC_PI_2 - 0.3, 0.0),
            ),
        };
        let step_end = Step {
            t: 1.0,
            step: 1,
            walls: Walls::NONE,
            x: Point::new_spherical(0.0, 6.0, std::f64::consts::FRAC_PI_2 + 0.3, 0.0),
            p: FourVector::new(
                1.0,
                0.0,
                0.1,
                0.0,
                Point::new_spherical(0.0, 6.0, std::f64::consts::FRAC_PI_2 + 0.3, 0.0),
            ),
        };

        let result = objects
            .intersects(&step_start, &step_end, &unit_frequency(), &[])
            .unwrap();
        assert!(result.is_some());

        // The same segment right after a chart switch: the end in the rotated chart.
        use crate::geometry::atlases::spherical::SphericalChart;
        use crate::geometry::coordinates::spherical::RotatedSpherical;
        let rotated = SphericalChart::Rotated(RotatedSpherical { rotation: 90.0 });
        let step_end_rotated = step_end.in_chart(rotated);
        assert_ne!(step_start.x.chart, step_end_rotated.x.chart);
        let switched = objects
            .intersects(&step_start, &step_end_rotated, &unit_frequency(), &[])
            .unwrap();
        let (expected, switched) = (result.unwrap(), switched.unwrap());
        assert_abs_diff_eq!(switched.x, expected.x, epsilon = 1e-9);
        assert_abs_diff_eq!(switched.y, expected.y, epsilon = 1e-9);
        assert_abs_diff_eq!(switched.z, expected.z, epsilon = 1e-9);
    }

    /// Hit of one object, as (point in the segment's chart, u, v, s).
    type Hit = Option<([f64; 4], f64, f64, f64)>;

    fn hit_in_segment_chart<C: crate::geometry::coordinates::chart::GeometryChart>(
        hittable: &dyn Hittable<C>,
        start: &Step<C>,
        end: &Step<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Hit {
        let intersection = hittable.intersects(&Segment::new(start, end, geometry), geometry)?;
        let point = intersection.intersection_point;
        let point = point.chart.transition_point(&point, start.x.chart);
        Some((
            point.vector.into(),
            intersection.uv.u,
            intersection.uv.v,
            intersection.s,
        ))
    }

    /// Within one step, hits behind a partly transparent one are composited too, nearest
    /// first, up to the first opaque one; `intersects` keeps reporting only the nearest.
    #[test]
    fn hits_behind_transparent_ones_within_a_step_are_found() {
        use crate::scene_objects::triangles::{Triangle, TriangleMesh};
        let geometry = EuclideanSpace::new();
        let panels = |zs: &[f64], alpha: u8| -> Box<dyn Hittable<CartesianChart>> {
            let triangles = zs
                .iter()
                .map(|&z| {
                    Triangle::new([
                        Point::new_cartesian(0.0, -1.0, -1.0, z),
                        Point::new_cartesian(0.0, 2.0, -1.0, z),
                        Point::new_cartesian(0.0, -1.0, 2.0, z),
                    ])
                    .unwrap()
                })
                .collect();
            let color = Color::new(200, 100, 50, alpha);
            let texture = Arc::new(CheckerMapper::new(0.0, 1.0, 1.0, color, color));
            Box::new(TriangleMesh::new(triangles, texture, 0.0).unwrap())
        };
        let mut objects = Objects::new(&geometry);
        // Given out of order, two of them in one mesh: the hits come nearest first all the same.
        objects.add_object(panels(&[7.0], 255));
        objects.add_object(panels(&[5.0, 3.0], 128));
        objects.add_object(panels(&[8.0], 255));
        let (start, end) = chord(
            &geometry,
            CartesianChart::Cartesian,
            [0.1, 0.2, 0.0],
            [0.1, 0.2, 10.0],
        );
        let hits = objects
            .intersections(&start, &end, &unit_frequency(), &[])
            .unwrap();
        assert!(hits.iter().all(|&(_, walls)| walls == 0));
        let opacities: Vec<f64> = hits.iter().map(|(hit, _)| hit.opacity()).collect();
        assert_eq!(opacities.len(), 3, "{opacities:?}");
        assert_abs_diff_eq!(opacities[0], 128.0 / 255.0, epsilon = 1e-12);
        assert_abs_diff_eq!(opacities[1], 128.0 / 255.0, epsilon = 1e-12);
        assert_eq!(opacities[2], 1.0);
        let nearest = objects
            .intersects(&start, &end, &unit_frequency(), &[])
            .unwrap()
            .unwrap();
        assert_eq!(nearest, hits[0].0);
    }

    /// A step between two points of the Cartesian view, expressed in `chart` and straight in its
    /// coordinates: both ends' velocities by the step parameter are the coordinate difference,
    /// so the segment's Hermite curve in the chart is that straight line.
    fn chord<C: crate::geometry::coordinates::chart::GeometryChart>(
        geometry: &dyn Geometry<Chart = C>,
        chart: C,
        from: [f64; 3],
        to: [f64; 3],
    ) -> (Step<C>, Step<C>) {
        let start =
            C::point_from_cartesian(chart, &Point::new_cartesian(0.0, from[0], from[1], from[2]));
        let end = C::point_from_cartesian(chart, &Point::new_cartesian(0.0, to[0], to[1], to[2]));
        let d = end.vector - start.vector;
        let step = |x: Point<C>, t: f64, step: usize| {
            let scale = geometry.step_parameter_scale(&x);
            Step {
                x,
                p: FourVector::new(1.0, d[1] / scale, d[2] / scale, d[3] / scale, x),
                t,
                step,
                walls: Walls::NONE,
            }
        };
        (step(start, 0.0, 0), step(end, 1.0, 1))
    }

    fn regression_objects<C: crate::geometry::coordinates::chart::GeometryChart>()
    -> Vec<Box<dyn Hittable<C>>> {
        use crate::rendering::light::temperature::ConstantTemperatureComputer;
        use crate::scene_objects::disc::Disc;
        let checker = || {
            Arc::new(CheckerMapper::new(
                3.0,
                7.0,
                5.0,
                Color::new(200, 50, 50, 255),
                Color::new(50, 50, 200, 255),
            ))
        };
        vec![
            Box::new(Sphere::new(
                1.5,
                checker(),
                Point::new_cartesian(0.0, 0.0, 0.0, 8.0),
                3000.0,
            )),
            Box::new(Disc::new(
                4.0,
                10.0,
                checker(),
                Box::new(ConstantTemperatureComputer::new(4000.0)),
                1.0,
            )),
        ]
    }

    /// Two chords through the sphere, two through the disc, in the Cartesian view.
    const REGRESSION_CHORDS: [([f64; 3], [f64; 3]); 4] = [
        ([0.5, 0.3, 11.0], [0.6, 0.35, 6.0]),
        ([-0.4, 0.9, 5.0], [0.2, -0.3, 9.5]),
        ([6.0, 1.0, 0.4], [6.1, 1.2, -0.3]),
        ([-3.0, -5.0, -0.2], [-3.3, -4.6, 0.5]),
    ];

    fn describe_hits<G: Geometry>(name: &str, geometry: &G, chart: G::Chart) -> Vec<String> {
        let mut lines = Vec::new();
        for (i, (from, to)) in REGRESSION_CHORDS.iter().enumerate() {
            let (start, end) = chord(geometry, chart, *from, *to);
            let mut objects = Objects::new(geometry);
            for (j, hittable) in regression_objects().into_iter().enumerate() {
                let hit = hit_in_segment_chart(hittable.as_ref(), &start, &end, geometry);
                lines.push(format!("{name} chord {i} object {j}: {hit:?}"));
                objects.add_object(hittable);
            }
            // The conserved components of the momentum the step starts with, as a traced ray
            // would carry them.
            let e_t = FourVector::new(1.0, 0.0, 0.0, 0.0, start.x);
            let frequency = RayFrequencyData {
                observer_energy: geometry.signature()[0],
                p_t: geometry.inner_product(&start.x, &e_t, &start.p),
                p_phi: geometry.inner_product(
                    &start.x,
                    &geometry.axial_killing_vector(&start.x),
                    &start.p,
                ),
            };
            let radiance = objects
                .intersects(&start, &end, &frequency, &[])
                .map(|r| r.map(|r| [r.x, r.y, r.z, r.transmittance]));
            lines.push(format!("{name} chord {i} radiance: {radiance:?}"));
        }
        lines
    }

    /// Hits of spheres and discs, and the colour `Objects` composes from them, recorded before
    /// `Hittable::intersects` took a segment and returned the hit point in the geometry's atlas
    /// instead of the Cartesian view. The interface change must not alter images. They matched
    /// bit for bit on the machine that recorded them; other platforms' libm (sin, atan2, ...) can
    /// differ in the last bits, so the numbers are compared to a relative 1e-12.
    ///
    /// The disc's rows in the curvilinear charts, and the radiances that depend on the momentum,
    /// were recorded again when the disc started to follow the segment's Hermite curve and to
    /// take its redshift from the ray's conserved quantities, and the chords here got momenta
    /// consistent with their ends. The disc's hits in the Cartesian charts (euclidean, kerr),
    /// where that curve is the chord, and every hit of the sphere stayed as first recorded.
    /// The radiances of the disc hits inside the ISCO (chord 3 in the Schwarzschild rows)
    /// were recorded once more when the gas there started to plunge instead of circling.
    #[test]
    fn sphere_and_disc_hits_are_unchanged_by_the_segment_interface() {
        use crate::geometry::atlases::spherical::SphericalChart;
        use crate::geometry::coordinates::spherical::RotatedSpherical;
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::geometry::spacetimes::kerr_bl::KerrBL;
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        let rotated = |rotation| SphericalChart::Rotated(RotatedSpherical { rotation });

        let schwarzschild = Schwarzschild::new(2.0, 1e-4);
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let kerr_bl = KerrBL::new(1.0, 0.5, 1e-4);
        let actual = [
            describe_hits(
                "euclidean",
                &EuclideanSpace::new(),
                CartesianChart::Cartesian,
            ),
            describe_hits("schwarzschild", &schwarzschild, rotated(0.0)),
            describe_hits("schwarzschild-rotated", &schwarzschild, rotated(90.0)),
            describe_hits("kerr", &kerr, kerr.kerr_schild_chart()),
            describe_hits("kerr-bl", &kerr_bl, kerr_bl.boyer_lindquist_chart()),
        ]
        .concat();

        let expected = [
            "euclidean chord 0 object 0: Some(([0.0, 0.5326783359125683, 0.31633916795628414, 9.366083204371588], 0.41470942871491023, 0.135525905980047, 0.32678335912568257))",
            "euclidean chord 0 object 1: None",
            "euclidean chord 0 radiance: Ok(Some([0.25538724874935814, 0.1479483216599326, 0.04527956545427967, 0.0]))",
            "euclidean chord 1 object 0: Some(([0.0, -0.18799914639160775, 0.47599829278321554, 6.590006402062942], 0.19013355903045792, 0.889171331454425, 0.35333475601398706))",
            "euclidean chord 1 object 1: None",
            "euclidean chord 1 radiance: Ok(Some([0.12877815280731883, 0.07128080836358026, 0.5532954873079715, 0.0]))",
            "euclidean chord 2 object 0: None",
            "euclidean chord 2 object 1: Some(([0.0, 6.057142857142857, 1.1142857142857143, 0.0], 0.6769296841489723, 0.5325483852915562, 0.5714285714285716))",
            "euclidean chord 2 radiance: Ok(Some([0.25538724874935814, 0.1479483216599326, 0.04527956545427967, 0.0]))",
            "euclidean chord 3 object 0: None",
            "euclidean chord 3 object 1: Some(([0.0, -3.085714285714286, -4.885714285714285, 0.0], 0.4208548066531368, 0.37468677720079996, 0.28571428571428586))",
            "euclidean chord 3 radiance: Ok(Some([0.12877815280731883, 0.07128080836358026, 0.5532954873079715, 0.0]))",
            "schwarzschild chord 0 object 0: Some(([0.0, 9.386550552250036, 0.06604983212344599, 0.5358964643394295], 0.41470942871491023, 0.1355259059800457, 0.3267833591256822))",
            "schwarzschild chord 0 object 1: None",
            "schwarzschild chord 0 radiance: Ok(Some([0.36584382838054463, 0.21193689451451922, 0.06486326022274737, 0.0]))",
            "schwarzschild chord 1 object 0: Some(([0.0, 6.609848896382357, 0.07750434829172664, 1.9469482690878588], 0.1901335590304577, 0.8891713314544245, 0.3533347560139872))",
            "schwarzschild chord 1 object 1: None",
            "schwarzschild chord 1 radiance: Ok(Some([0.22110545290482683, 0.12238547512195613, 0.9499798424230322, 0.0]))",
            "schwarzschild chord 2 object 0: None",
            "schwarzschild chord 2 object 1: Some(([0.0, 6.169843193608275, 1.5707963267948966, 0.18192348503353725], 0.6778362819137318, 0.5327143008465499, 0.5765977233137587))",
            "schwarzschild chord 2 radiance: Ok(Some([0.4317802263901803, 0.25013449235700524, 0.07655363029453913, 0.0]))",
            "schwarzschild chord 3 object 0: None",
            "schwarzschild chord 3 object 1: Some(([0.0, 5.792046404440656, 1.5707963267948966, -2.1341564401490394], 0.42024944486027055, 0.37374055136635975, 0.2801718070314133))",
            "schwarzschild chord 3 radiance: Ok(Some([0.0698934650600231, 0.038687173097321795, 0.3002973560887289, 0.0]))",
            "schwarzschild-rotated chord 0 object 0: Some(([0.0, 9.386550552250034, 1.5370886214215247, -1.513984411802671], 0.41470942871491023, 0.135525905980047, 0.32678335912568257))",
            "schwarzschild-rotated chord 0 object 1: None",
            "schwarzschild-rotated chord 0 radiance: Ok(Some([0.36584382838054486, 0.21193689451451936, 0.06486326022274741, 0.0]))",
            "schwarzschild-rotated chord 1 object 0: Some(([0.0, 6.609848896382357, 1.4987204473011018, -1.5993165070925006], 0.19013355903045792, 0.889171331454425, 0.35333475601398695))",
            "schwarzschild-rotated chord 1 object 1: None",
            "schwarzschild-rotated chord 1 radiance: Ok(Some([0.22110545290482683, 0.12238547512195613, 0.9499798424230322, 0.0]))",
            "schwarzschild-rotated chord 2 object 0: None",
            "schwarzschild-rotated chord 2 object 1: Some(([0.0, 6.169676994958622, 1.389194662085804, 1.1243770872641267e-17], 0.6778331786957926, 0.5326545664627729, 0.5753046270320147))",
            "schwarzschild-rotated chord 2 radiance: Ok(Some([0.42631179557984444, 0.2469665771049142, 0.07558409022540354, 0.0]))",
            "schwarzschild-rotated chord 3 object 0: None",
            "schwarzschild-rotated chord 3 object 1: Some(([0.0, 5.489578384922177, 2.641231042150452, -3.141592653589793], 0.44044878488444195, 0.39108585934780515, 0.4651479134873053))",
            "schwarzschild-rotated chord 3 radiance: Ok(Some([0.1341165320310864, 0.07769501381928214, 0.023778549322023796, 0.0]))",
            "kerr chord 0 object 0: Some(([0.0, 0.5326783359125683, 0.31633916795628414, 9.366083204371588], 0.41470942871491023, 0.135525905980047, 0.32678335912568257))",
            "kerr chord 0 object 1: None",
            "kerr chord 0 radiance: Ok(Some([0.07488818250317172, 0.0433834538245905, 0.013277500650521136, 0.0]))",
            "kerr chord 1 object 0: Some(([0.0, -0.18799914639160775, 0.47599829278321554, 6.590006402062942], 0.19013355903045792, 0.889171331454425, 0.35333475601398706))",
            "kerr chord 1 object 1: None",
            "kerr chord 1 radiance: Ok(Some([14.702510348608904, 8.138079323057239, 63.16935326876137, 0.0]))",
            "kerr chord 2 object 0: None",
            "kerr chord 2 object 1: Some(([0.0, 6.057142857142857, 1.1142857142857143, 0.0], 0.6752634957251628, 0.5322418694966101, 0.5714285714285716))",
            "kerr chord 2 radiance: Ok(Some([0.3637883036021612, 0.21074610898164128, 0.06449882045842284, 0.0]))",
            "kerr chord 3 object 0: None",
            "kerr chord 3 object 1: Some(([0.0, -3.085714285714286, -4.885714285714285, 0.0], 0.42181921139485745, 0.37621375137519103, 0.28571428571428586))",
            "kerr chord 3 radiance: Ok(Some([0.08495658389681265, 0.047024855101268116, 0.3650160641575535, 0.0]))",
            "kerr-bl chord 0 object 0: Some(([-2.1282672827239164, 9.386492703774477, 0.06595659457305639, 0.5389438958996196], 0.41470942871491023, 0.1355259059800465, 0.3267833591256824))",
            "kerr-bl chord 0 object 1: None",
            "kerr-bl chord 0 radiance: Ok(Some([0.3022490238340878, 0.1750958045814284, 0.05358804922801421, 0.0]))",
            "kerr-bl chord 1 object 0: Some(([-1.7280469972329378, 6.6097361659209675, 0.07728442275590021, 1.9532826755009687], 0.19013355903045714, 0.8891713314544233, 0.35333475601398756))",
            "kerr-bl chord 1 object 1: None",
            "kerr-bl chord 1 radiance: Ok(Some([0.16447761391025553, 0.09104104245677264, 0.7066782645647265, 0.0]))",
            "kerr-bl chord 2 object 0: None",
            "kerr-bl chord 2 object 1: Some(([-1.643086160195682, 6.149616893480861, 1.5707963267948966, 0.18930122270027683], 0.6761784560652078, 0.5324099845083115, 0.576630245118889))",
            "kerr-bl chord 2 radiance: Ok(Some([0.2913563108202143, 0.16878554979534272, 0.05165679653508739, 0.0]))",
            "kerr-bl chord 3 object 0: None",
            "kerr-bl chord 3 object 1: Some(([-1.5672562781021622, 5.770493756493285, 1.5707963267948966, -2.1257134878123964], 0.4212094654694871, 0.3752585011238036, 0.28013516764845836))",
            "kerr-bl chord 3 radiance: Ok(Some([0.1437297674539591, 0.07955677097928797, 0.6175351174906749, 0.0]))",
        ];
        assert_eq!(actual.len(), expected.len());
        for (actual, expected) in actual.iter().zip(expected) {
            assert_matches_to_rounding(actual, expected);
        }
    }

    /// Split a Debug line into its text and its numbers.
    fn text_and_numbers(line: &str) -> (String, Vec<f64>) {
        let mut text = String::new();
        let mut numbers = Vec::new();
        let mut token = String::new();
        let flush = |token: &mut String, text: &mut String, numbers: &mut Vec<f64>| {
            match token.parse::<f64>() {
                Ok(n) if token.chars().any(|c| c.is_ascii_digit()) => {
                    numbers.push(n);
                    text.push('#');
                }
                _ => text.push_str(token),
            }
            token.clear();
        };
        for c in line.chars() {
            if c.is_ascii_digit() || matches!(c, '.' | '-' | 'e' | '+') {
                token.push(c);
            } else {
                flush(&mut token, &mut text, &mut numbers);
                text.push(c);
            }
        }
        flush(&mut token, &mut text, &mut numbers);
        (text, numbers)
    }

    /// Same structure, and every number equal to a relative 1e-12 (absolute near zero).
    fn assert_matches_to_rounding(actual: &str, expected: &str) {
        let (actual_text, actual_numbers) = text_and_numbers(actual);
        let (expected_text, expected_numbers) = text_and_numbers(expected);
        assert_eq!(actual_text, expected_text, "{actual}\nvs {expected}");
        for (a, e) in actual_numbers.iter().zip(&expected_numbers) {
            assert!(
                (a - e).abs() <= 1e-12 * a.abs().max(e.abs()).max(1.0),
                "{a} vs {e} in\n{actual}\nvs {expected}"
            );
        }
    }

    #[test]
    fn rounding_comparison_still_catches_real_changes() {
        let line = "kerr chord 2 object 1: Some(([0.0, 6.057142857142857, 1.1], 0.5, None))";
        assert_matches_to_rounding(line, line);
        assert_matches_to_rounding(
            line,
            "kerr chord 2 object 1: Some(([0.0, 6.057142857142858, 1.1], 0.5, None))",
        );
        for changed in [
            "kerr chord 2 object 1: Some(([0.0, 6.0571428571, 1.1], 0.5, None))",
            "kerr chord 2 object 1: None",
            "kerr chord 2 object 0: Some(([0.0, 6.057142857142857, 1.1], 0.5, None))",
        ] {
            assert!(
                std::panic::catch_unwind(|| assert_matches_to_rounding(line, changed)).is_err(),
                "{changed}"
            );
        }
    }

    /// Segments skipped for being far from all objects really are: along traced rays, the Hermite
    /// curve and the chord of every skipped segment stay outside the ball. And most are skipped.
    #[test]
    fn skipped_segments_stay_outside_the_bounding_ball() {
        use crate::geometry::spacetimes::euclidean_spherical::EuclideanSpaceSpherical;
        use crate::geometry::spacetimes::{kerr::Kerr, kerr_bl::KerrBL, schwarzschild::Schwarzschild};
        use crate::rendering::camera::Camera;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use std::f64::consts::PI;

        fn check<G: Geometry>(geometry: &G, chart: G::Chart) {
            // The Cartesian ball of a disc with metric outer radius 6.
            let radius = geometry.view_radius_bound(6.0).unwrap();
            let mut objects = Objects::new(geometry);
            objects.bounding_radius = radius;
            let position =
                G::Chart::point_from_cartesian(chart, &Point::new_cartesian(0.0, -12.0, 0.0, 3.0));
            let velocity = geometry.get_stationary_velocity_at(&position);
            let camera = Camera::new(position, velocity, PI, 9, 9, 0.0, -PI, 0.0, geometry).unwrap();
            let configuration = IntegrationConfiguration::new(20_000, 1000.0, 0.01, 1e-9);
            let integrator = Integrator::new(geometry, configuration);
            let (mut skipped, mut outside) = (0, 0);
            for (row, column) in (0..9).flat_map(|row| (0..9).map(move |column| (row, column))) {
                let (path, _) = integrator.integrate(&camera.get_ray_for(row, column)).unwrap();
                for ends in path.steps.windows(2) {
                    let (start, end) = (&ends[0], &ends[1]);
                    let norm = |step: &Step<G::Chart>| {
                        step.x.get_spatial_vector_cartesian().norm()
                    };
                    outside += usize::from(norm(start) > radius && norm(end) > radius);
                    if !objects.misses_all_objects(start, end) {
                        continue;
                    }
                    skipped += 1;
                    let segments = objects.segments(start, end);
                    let [c0, c1, c2, c3] = segments.get(0).hermite_coefficients_cartesian();
                    let last = c0 + c1 + c2 + c3;
                    for s in (0..=8).map(|i| i as f64 / 8.0) {
                        let curve = c0 + (c1 + (c2 + c3 * s) * s) * s;
                        let chord = c0 + (last - c0) * s;
                        assert!(curve.norm() > radius && chord.norm() > radius, "{start:?}");
                    }
                }
            }
            assert!(skipped * 10 > outside * 8, "only {skipped} of {outside} skipped");
        }

        check(&EuclideanSpace::new(), CartesianChart::Cartesian);
        let spherical = Point::new_spherical(0.0, 1.0, 1.0, 1.0).chart;
        check(&EuclideanSpaceSpherical::new(), spherical);
        check(&Schwarzschild::new(1.0, 1e-4), spherical);
        for a in [-0.499, 0.3, 0.7] {
            let kerr = Kerr::new(1.0, a, 1e-4);
            check(&kerr, kerr.kerr_schild_chart());
            let kerr_bl = KerrBL::new(1.0, a, 1e-4);
            check(&kerr_bl, kerr_bl.boyer_lindquist_chart());
        }
    }
}
