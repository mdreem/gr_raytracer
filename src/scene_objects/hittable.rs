use crate::geometry::coordinates::chart::{Chart, GeometryChart};
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::geometry::spherical_coordinates_helper::azimuth_near;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::hermite::hermite_coefficients;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::light::redshift::RayFrequencyData;
use crate::rendering::texture::{TemperatureData, UVCoordinates};
use nalgebra::{Vector3, Vector4};

pub struct Intersection<C: Chart> {
    pub uv: UVCoordinates,
    /// The hit point, in any chart of the geometry's atlas: objects report it in the chart they
    /// are defined in, `Objects` transitions it into the chart of the segment.
    pub intersection_point: Point<C>,
    /// Segment parameter of the hit in [0, 1], from the segment's start to its end. Orders the
    /// hits of different objects along the ray.
    pub s: f64,
}

/// One integration step of a ray, from `start` to `end`, both in the same chart. Objects
/// intersect the curve between the two steps and report hits by the segment parameter
/// s in [0, 1].
///
/// The curve is the cubic Hermite segment through both ends' positions and velocities, fourth
/// order in the step size in any chart; the straight chord is only second order, and in curved
/// coordinates (r, theta, phi) visibly off for long steps. The velocities are derivatives by the
/// solver's parameter `Step::t`, which is the affine parameter for most geometries and Mino time
/// for KerrBL: there they are the momentum scaled by `Geometry::step_parameter_scale`, the same
/// derivatives the integrator's dense output interpolates with.
#[derive(Clone)]
pub struct Segment<C: GeometryChart> {
    pub start: Step<C>,
    pub end: Step<C>,
    velocity_start: FourVector<C>,
    velocity_end: FourVector<C>,
}

impl<C: GeometryChart> Segment<C> {
    pub fn new(start: &Step<C>, end: &Step<C>, geometry: &dyn Geometry<Chart = C>) -> Self {
        debug_assert_eq!(start.x.chart, end.x.chart);
        Segment {
            start: start.clone(),
            end: end.clone(),
            velocity_start: geometry.step_parameter_scale(&start.x) * start.p,
            velocity_end: geometry.step_parameter_scale(&end.x) * end.p,
        }
    }

    pub fn chart(&self) -> C {
        self.start.x.chart
    }

    /// The same segment with both ends, momenta and velocities transitioned into `chart` through
    /// the atlas. The Hermite curve built there from the transitioned ends is a different cubic
    /// than the one in the original chart, but approximates the same geodesic to the same order.
    pub fn in_chart(&self, chart: C) -> Segment<C> {
        let transition = |v: &FourVector<C>| v.at.chart.transition_four_vector(v, chart);
        Segment {
            start: self.start.in_chart(chart),
            end: self.end.in_chart(chart),
            velocity_start: transition(&self.velocity_start),
            velocity_end: transition(&self.velocity_end),
        }
    }

    /// Shift the azimuth of both ends by multiples of 2 pi: the start to within pi of
    /// `reference`, the end to within pi of the start. Only for charts with an azimuth; assumes
    /// the segment sweeps less than pi in azimuth, which holds away from the chart's poles.
    pub fn with_azimuth_near(&self, reference: f64) -> Segment<C> {
        let Some(index) = self.chart().azimuth_index() else {
            return self.clone();
        };
        let mut segment = self.clone();
        let phi_start = azimuth_near(self.start.x[index], reference);
        let phi_end = azimuth_near(self.end.x[index], phi_start);
        for (step, velocity, phi) in [
            (&mut segment.start, &mut segment.velocity_start, phi_start),
            (&mut segment.end, &mut segment.velocity_end, phi_end),
        ] {
            step.x.vector[index] = phi;
            step.p.at = step.x;
            velocity.at = step.x;
        }
        segment
    }

    /// Coefficients c0..c3 of the Hermite curve q(s) = c0 + c1 s + c2 s^2 + c3 s^3, s in [0, 1],
    /// in the coordinates of the segment's chart.
    pub fn hermite_coefficients(&self) -> [Vector4<f64>; 4] {
        let h = self.end.t - self.start.t;
        let (q0, q1) = (self.start.x.vector, self.end.x.vector);
        let (m0, m1) = (h * self.velocity_start.vector, h * self.velocity_end.vector);
        hermite_coefficients(q0, q1, m0, m1)
    }

    /// The momentum at segment parameter `s`, where the ray is at `point` (in the segment's
    /// chart): the derivative of the Hermite curve, turned back from a velocity by the step
    /// parameter into a momentum. Third order in the step size, where interpolating the two
    /// ends' momenta linearly is second order, which near a horizon cost up to a percent of a
    /// redshift. `None` for a segment of no length or one whose ends do not fit one ray; the
    /// caller then falls back to the linear interpolation.
    pub fn momentum_at(
        &self,
        s: f64,
        point: &Point<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Option<FourVector<C>> {
        let h = self.end.t - self.start.t;
        let scale = geometry.step_parameter_scale(point);
        if h == 0.0 || !h.is_finite() || scale == 0.0 || !scale.is_finite() {
            return None;
        }
        // An azimuth that wraps between the ends would put a jump of 2 pi into the curve.
        let unwrapped = match self.chart().azimuth_index() {
            Some(index) => self.with_azimuth_near(self.start.x[index]),
            None => self.clone(),
        };
        let [_, c1, c2, c3] = unwrapped.hermite_coefficients();
        // The curve is only as good as its ends: along a ray the step between them is the mean
        // of the two end velocities up to third order. Where it is far from that (a coordinate
        // that jumps between the ends, or ends that do not belong to one ray), the derivative
        // of the curve means nothing.
        let step = c1 + c2 + c3;
        let mean_velocity = c1 + c2 + c3 * 1.5;
        if (step - mean_velocity).norm() > 1e-2 * (step.norm() + mean_velocity.norm()) {
            return None;
        }
        let velocity = (c1 + c2 * (2.0 * s) + c3 * (3.0 * s * s)) / (h * scale);
        velocity.iter().all(|c| c.is_finite()).then(|| {
            FourVector::new(velocity[0], velocity[1], velocity[2], velocity[3], *point)
        })
    }

    /// Coefficients of the Hermite curve of the spatial position in the Cartesian view, for
    /// objects defined there. Fourth order in the step size like the curve in the chart's own
    /// coordinates, where the straight chord between the ends is second order.
    pub fn hermite_coefficients_cartesian(&self) -> [Vector3<f64>; 4] {
        let h = self.end.t - self.start.t;
        let velocity = |v: &FourVector<C>| h * v.to_cartesian().get_spatial_vector();
        hermite_coefficients(
            self.start.x.get_spatial_vector_cartesian(),
            self.end.x.get_spatial_vector_cartesian(),
            velocity(&self.velocity_start),
            velocity(&self.velocity_end),
        )
    }
}

pub struct ColorComputationData<'a, C: Chart + CartesianConvertible> {
    pub uv: UVCoordinates,
    pub temperature_data: TemperatureData,
    /// Conserved per-ray frequency data; volumetric emitters use it to derive
    /// a per-sample redshift instead of the single per-intersection value in
    /// `temperature_data.redshift`.
    pub frequency: RayFrequencyData,
    pub remaining_steps: &'a [Step<C>],
}

pub trait Hittable<C: GeometryChart>: Sync {
    fn intersects(
        &self,
        segment: &Segment<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>>;
    /// The nearest hit beyond the segment parameter `after`, for looking behind a partly
    /// transparent hit within the same segment. By default only the nearest hit, if beyond.
    fn intersects_after(
        &self,
        segment: &Segment<C>,
        geometry: &dyn Geometry<Chart = C>,
        after: f64,
    ) -> Option<Intersection<C>> {
        self.intersects(segment, geometry)
            .filter(|intersection| intersection.s > after)
    }
    /// The radius of a ball around the origin of the Cartesian view that holds the whole object.
    /// `None` (the default) if it has none, or its hits are not looked for along a curve in the
    /// Cartesian view: `Objects` then tests every segment.
    fn bounding_radius(&self, _geometry: &dyn Geometry<Chart = C>) -> Option<f64> {
        None
    }
    /// Integrated light and background transmittance. Surface implementations
    /// convert straight texture colors here; volumes return their marched light.
    fn color_at_uv(
        &self,
        color_computation_data: &ColorComputationData<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Result<Radiance, RaytracerError>;
    fn energy_of_emitter(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        step: &Step<C>,
    ) -> Result<f64, RaytracerError>;
    /// The emitter's energy from the ray's conserved quantities instead of the momentum at the
    /// hit, for emitters that move along the geometry's Killing directions, such as gas on
    /// circular orbits: g(u, p) = u^t p_t + u^phi p_phi, exact wherever the ray is. `None` (the
    /// default) falls back to `energy_of_emitter` with the momentum interpolated to the hit.
    fn energy_of_emitter_from_constants(
        &self,
        _geometry: &dyn Geometry<Chart = C>,
        _point: &Point<C>,
        _frequency: &RayFrequencyData,
    ) -> Result<Option<f64>, RaytracerError> {
        Ok(None)
    }
    fn temperature_of_emitter(
        &self,
        point: &Point<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Result<f64, RaytracerError>;
}
