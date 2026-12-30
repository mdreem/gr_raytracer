use crate::geometry::coordinates::chart::{Chart, GeometryChart};
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
#[cfg(test)]
use crate::geometry::geometry::GeodesicSolver;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::geometry::quotient::Walls;
use crate::rendering::error::RaytracerError;
#[cfg(test)]
use crate::rendering::integration::dense_output::DenseRaySegment;
use crate::rendering::integration::dense_output::HermiteDenseOutput;
use crate::rendering::integration::integrator::StopReason::{
    CelestialSphereReached, CoordinateIsNan, HorizonReached,
};
use crate::rendering::integration::runge_kutta::{dense_output, rkf45_accepted};
use crate::rendering::integration::state::{EquationOfMotionState, get_position};
use crate::rendering::ray::{IntegratedRay, Ray};
use log::debug;
use nalgebra::Const;
#[cfg(test)]
use std::rc::Rc;

#[derive(Debug, Clone)]
pub struct Step<C: CartesianConvertible> {
    pub x: Point<C>,
    pub p: FourVector<C>,
    pub t: f64,
    pub step: usize,
    /// In a quotient space, the walls of the fundamental domain the ray crossed since the
    /// previous step; this step has been mapped back into the domain across them, the previous
    /// one has not (see `Quotient::copies`).
    pub walls: Walls,
}

impl<C: GeometryChart> Step<C> {
    /// The same step expressed in `chart`.
    pub fn in_chart(&self, chart: C) -> Step<C> {
        Step {
            x: self.x.chart.transition_point(&self.x, chart),
            p: self.p.at.chart.transition_four_vector(&self.p, chart),
            t: self.t,
            step: self.step,
            walls: self.walls,
        }
    }
}

#[derive(Debug, PartialEq, Clone, Copy)]
pub enum StopReason {
    HorizonReached,
    CelestialSphereReached,
    CoordinateIsNan,
    ClosedOrbitDetected,
}

/// Steps reserved up front for a ray's path.
const INITIAL_STEP_CAPACITY: usize = 4096;

pub struct Integrator<'a, G: Geometry> {
    integration_configuration: IntegrationConfiguration,
    geometry: &'a G,
}

impl<'a, G: Geometry> Integrator<'a, G> {
    pub fn new(
        geometry: &'a G,
        integration_configuration: IntegrationConfiguration,
    ) -> Integrator<'a, G> {
        Integrator {
            integration_configuration,
            geometry,
        }
    }

    /// The same integrator with a different error tolerance and step budget,
    /// e.g. a tighter reference for checking that a render is converged (a
    /// tighter tolerance takes more steps per ray).
    pub fn with_accuracy(&self, epsilon: f64, max_steps: usize) -> Integrator<'a, G> {
        Integrator {
            integration_configuration: IntegrationConfiguration {
                epsilon,
                max_steps,
                ..self.integration_configuration.clone()
            },
            geometry: self.geometry,
        }
    }

    pub fn max_steps(&self) -> usize {
        self.integration_configuration.max_steps
    }

    pub fn epsilon(&self) -> f64 {
        self.integration_configuration.epsilon
    }
}

#[derive(Debug, Clone)]
pub struct IntegrationConfiguration {
    max_steps: usize,
    max_radius_sq: f64,
    step_size: f64,
    epsilon: f64,
    allow_large_steps: bool,
}

impl IntegrationConfiguration {
    pub fn new(
        max_steps: usize,
        max_radius: f64,
        step_size: f64,
        epsilon: f64,
    ) -> IntegrationConfiguration {
        IntegrationConfiguration {
            max_steps,
            max_radius_sq: max_radius * max_radius,
            allow_large_steps: true,
            step_size,
            epsilon,
        }
    }
}

#[derive(Debug, thiserror::Error)]
pub enum IntegrationError {
    #[error("Non-finite trial state or error at minimum step size")]
    NonFiniteStep,
    #[error("Max steps reached")]
    MaxStepsReached,
    #[error("No steps produced")]
    NoStepsProduced,
    #[error("A step crossed more walls of the fundamental domain than a step should")]
    TooManyWalls,
}

/// Optional recording of the same accepted output segments for dense tests.
trait Stepper<C: Chart> {
    fn solver_created(&mut self, _momentum: &FourVector<C>) {}
    /// Whether `record` wants the curve of every step, which costs one more ODE evaluation.
    const RECORDS: bool = false;
    fn record(&mut self, _output: HermiteDenseOutput<Const<8>>, _step: usize) {}
}
struct Plain;
impl<C: Chart> Stepper<C> for Plain {}

/// A ray, the Hermite curves of its steps and why it stopped.
#[cfg(test)]
type DenseIntegration<C> = (
    IntegratedRay<C>,
    Vec<DenseRaySegment<C>>,
    Option<StopReason>,
);

/// Keeps a cubic Hermite curve for every accepted step, with a solver to decode its states:
/// built from the same momentum as the integrator's, so the same solver.
#[cfg(test)]
struct DenseOutput<'g, G: Geometry> {
    geometry: &'g G,
    solver: Option<Rc<dyn GeodesicSolver<Chart = G::Chart>>>,
    segments: Vec<DenseRaySegment<G::Chart>>,
}

#[cfg(test)]
impl<G: Geometry> Stepper<G::Chart> for DenseOutput<'_, G> {
    const RECORDS: bool = true;

    fn solver_created(&mut self, momentum: &FourVector<G::Chart>) {
        self.solver = Some(Rc::from(self.geometry.get_geodesic_solver(momentum)));
    }

    fn record(&mut self, output: HermiteDenseOutput<Const<8>>, step: usize) {
        let decoder = Rc::clone(self.solver.as_ref().expect("solver_created comes first"));
        self.segments
            .push(DenseRaySegment::new(output, decoder, step));
    }
}

impl<G: Geometry> Integrator<'_, G> {
    /// Limit parameter steps using Cartesian travel speed, including the
    /// affine/Mino conversion. Output remains no coarser than legacy steps
    /// and one spatial unit. Inbound steps cannot jump into the strong field.
    fn step_limits(
        &self,
        position: &Point<G::Chart>,
        momentum: &FourVector<G::Chart>,
    ) -> (f64, f64) {
        if !self.integration_configuration.allow_large_steps {
            return (1.0, 1.0);
        }
        let Some(scale) = self.geometry.weak_field_step_scale() else {
            return (1.0, 1.0);
        };
        if self.geometry.quotient().is_some() {
            return (1.0, 1.0);
        }
        let r = self.geometry.get_radial_coordinate(position);
        // Before the speed, which takes a conversion and is not needed near the hole.
        if !r.is_finite() || r <= 100.0 * scale {
            return (1.0, 1.0);
        }
        let speed = momentum.to_cartesian().get_spatial_vector().norm()
            * self.geometry.step_parameter_scale(position).abs();
        if !speed.is_finite() || speed <= 0.0 {
            return (1.0, 1.0);
        }
        let output = (1.0 / speed).min(1.0).max(1e-12);
        let distance = if scale == 0.0 {
            64.0
        } else {
            (0.01 * (r - 100.0 * scale)).min(64.0)
        };
        let maximum = (distance / speed).min(64.0).max(output);
        (maximum, output)
    }

    pub fn integrate(
        &self,
        ray: &Ray<G::Chart>,
    ) -> Result<(IntegratedRay<G::Chart>, Option<StopReason>), RaytracerError> {
        self.integrate_with(ray, &mut Plain)
    }

    /// Integrate while keeping a cubic Hermite curve for every accepted step: segment `i`
    /// covers `steps[i]` to `steps[i + 1]` and decodes its states in the chart it was
    /// integrated in. A reference for tests of what happens between steps.
    #[cfg(test)]
    pub fn integrate_with_dense_output(
        &self,
        ray: &Ray<G::Chart>,
    ) -> Result<DenseIntegration<G::Chart>, RaytracerError> {
        let mut dense = DenseOutput {
            geometry: self.geometry,
            solver: None,
            segments: Vec::new(),
        };
        let (ray, stop) = self.integrate_with(ray, &mut dense)?;
        debug_assert_eq!(dense.segments.len(), ray.steps.len().saturating_sub(1));
        Ok((ray, dense.segments, stop))
    }

    fn integrate_with<S: Stepper<G::Chart>>(
        &self,
        ray: &Ray<G::Chart>,
        stepper: &mut S,
    ) -> Result<(IntegratedRay<G::Chart>, Option<StopReason>), RaytracerError> {
        let mut t = 0.0;
        let mut geodesic_solver = self.geometry.get_geodesic_solver(&ray.momentum);
        stepper.solver_created(&ray.momentum);
        // Assume ray has been created in the "best" chart.
        let mut y = geodesic_solver.create_initial_state(&ray.momentum);

        let initial_chart = ray.position.chart;
        // Grow as needed rather than reserving max_steps: most rays stop far
        // short of it, and a large budget (the accuracy check's reference uses
        // 100x) would otherwise reserve gigabytes per ray.
        let mut result: Vec<Step<G::Chart>> = Vec::with_capacity(
            self.integration_configuration
                .max_steps
                .min(INITIAL_STEP_CAPACITY),
        );
        let x = Point::new(y[0], y[1], y[2], y[3], initial_chart);
        let p = geodesic_solver.momentum_from_state(&y);
        let started_inside_horizon = self.geometry.inside_horizon(&x);
        result.push(Step {
            x,
            p,
            t,
            step: 0,
            walls: Walls::NONE,
        });

        #[cfg(debug_assertions)]
        let initial_constants = self.geometry.get_constants_of_motion(&x, &p);

        #[cfg(debug_assertions)]
        let mut max_k_dot_k_drift = 0.0f64;
        #[cfg(debug_assertions)]
        let mut max_constant_drifts = vec![0.0f64; initial_constants.as_slice().len()];

        let mut h = self.integration_configuration.step_size;
        let mut previous_chart = initial_chart;
        for i in 1..self.integration_configuration.max_steps {
            let last = result.last().expect("initial step exists");
            let (max_step, output_step) = self.step_limits(&last.x, &last.p);
            let (accepted, derivative_start) = rkf45_accepted(
                &y,
                t,
                h,
                self.integration_configuration.epsilon,
                &*geodesic_solver,
                max_step,
                output_step,
            )?;
            h = accepted.h_next;
            let pieces = (accepted.h_taken / output_step).ceil().max(1.0) as usize;
            // Most steps are kept whole and need no curve.
            let output = (pieces > 1 || S::RECORDS)
                .then(|| dense_output(&y, t, &accepted, &derivative_start, &*geodesic_solver));
            for piece in 0..pieces {
                let last_y = y;
                let step_index = result.len();
                if let Some(output) = &output {
                    let subsegment = output.interval(
                        piece as f64 / pieces as f64,
                        (piece + 1) as f64 / pieces as f64,
                    );
                    y = *subsegment.end_state();
                    t = subsegment.start_time() + subsegment.step_size();
                    stepper.record(subsegment, step_index - 1);
                } else {
                    y = accepted.state;
                    t += accepted.h_taken;
                }
                let mut step = Step {
                    x: Point::new(y[0], y[1], y[2], y[3], previous_chart),
                    p: geodesic_solver.momentum_from_state(&y),
                    t,
                    step: step_index,
                    walls: Walls::NONE,
                };
                // In a quotient space, carry a step that left the fundamental domain back in. A
                // non-finite step is left for `should_stop`.
                if let Some(quotient) = self.geometry.quotient()
                    && step.x.vector.iter().all(|c| c.is_finite())
                {
                    let previous = &result.last().expect("the initial step is pushed above").x;
                    step = quotient.wrap(previous, &step)?;
                }
                let new_chart = self.geometry.integration_chart(&step.x);
                if previous_chart != new_chart {
                    step = step.in_chart(new_chart);
                }
                let restart = previous_chart != new_chart || !step.walls.is_empty();
                if restart {
                    geodesic_solver = self.geometry.get_geodesic_solver(&step.p);
                    stepper.solver_created(&step.p);
                    y = geodesic_solver.create_initial_state(&step.p);
                }
                previous_chart = new_chart;
                result.push(step);

                #[cfg(debug_assertions)]
                {
                    let (x, p) = {
                        let step = result.last().expect("just pushed");
                        (step.x, step.p)
                    };
                    let k_dot_k = self.geometry.inner_product(&x, &p, &p);
                    // For a photon, k.k should always be exactly 0.0
                    let k_drift = k_dot_k.abs();
                    if k_drift > max_k_dot_k_drift {
                        max_k_dot_k_drift = k_drift;
                    }

                    let current_constants = self.geometry.get_constants_of_motion(&x, &p);

                    for (idx, ((_, initial_val), (_, current_val))) in initial_constants
                        .as_slice()
                        .iter()
                        .zip(current_constants.as_slice().iter())
                        .enumerate()
                    {
                        // Relative drift, falling back to absolute if initial value is 0
                        let drift = if initial_val.abs() > 1e-12 {
                            (current_val - initial_val).abs() / initial_val.abs()
                        } else {
                            (current_val - initial_val).abs()
                        };
                        if drift > max_constant_drifts[idx] {
                            max_constant_drifts[idx] = drift;
                        }
                    }
                }

                // TODO: Careful here once chart transitions are implemented/
                let cur_momentum = &result.last().expect("just pushed").p;
                match self.should_stop(
                    &last_y,
                    &y,
                    cur_momentum,
                    started_inside_horizon,
                    i,
                    new_chart,
                ) {
                    None => {}
                    Some(r) => {
                        self.report_drifts(
                            #[cfg(debug_assertions)]
                            max_k_dot_k_drift,
                            #[cfg(debug_assertions)]
                            &initial_constants,
                            #[cfg(debug_assertions)]
                            &max_constant_drifts,
                        );
                        return Ok((IntegratedRay::new(result), Some(r)));
                    }
                }
                if restart {
                    break;
                }
            }
        }

        self.report_drifts(
            #[cfg(debug_assertions)]
            max_k_dot_k_drift,
            #[cfg(debug_assertions)]
            &initial_constants,
            #[cfg(debug_assertions)]
            &max_constant_drifts,
        );

        Ok((IntegratedRay::new(result), None))
    }

    fn report_drifts(
        &self,
        #[cfg(debug_assertions)] max_k_dot_k_drift: f64,
        #[cfg(debug_assertions)] initial_constants: &crate::geometry::geometry::ConstantsOfMotion,
        #[cfg(debug_assertions)] max_constant_drifts: &[f64],
    ) {
        #[cfg(debug_assertions)]
        {
            let tolerance = 1e-4;
            if max_k_dot_k_drift > tolerance {
                log::warn!(
                    "Large invariant drift detected! k.k drift: {:.3e}",
                    max_k_dot_k_drift
                );
            }
            for (idx, (name, _)) in initial_constants.as_slice().iter().enumerate() {
                if max_constant_drifts[idx] > tolerance {
                    log::warn!(
                        "Large invariant drift detected! {} drift: {:.3e}",
                        name,
                        max_constant_drifts[idx]
                    );
                }
            }
        }
    }

    fn should_stop(
        &self,
        _last_y: &EquationOfMotionState,
        cur_y: &EquationOfMotionState,
        cur_momentum: &FourVector<G::Chart>,
        started_inside_horizon: bool,
        step_index: usize,
        chart: G::Chart,
    ) -> Option<StopReason> {
        // Position must be finite to evaluate anything below; if it isn't,
        // there's no reliable state to check horizon/escape against.
        if !cur_y.iter().take(4).all(|v| v.is_finite()) {
            debug!("last_y: {:?}", _last_y);
            debug!(
                "spherical last_y: {:?}",
                get_position(_last_y, chart).get_as_spherical()
            );
            return Some(CoordinateIsNan);
        }

        if self.geometry.ray_reached_horizon(
            &Point::new(cur_y[0], cur_y[1], cur_y[2], cur_y[3], chart),
            cur_momentum,
            started_inside_horizon,
        ) {
            return Some(HorizonReached);
        }

        if self.geometry.closed_orbit(
            &Point::new(cur_y[0], cur_y[1], cur_y[2], cur_y[3], chart),
            step_index,
            self.integration_configuration.max_steps,
        ) {
            return Some(StopReason::ClosedOrbitDetected);
        }

        // iterate until the celestial plane distance has been reached.
        if get_position(cur_y, chart).radial_distance_spatial_part_squared()
            > self.integration_configuration.max_radius_sq
        {
            return Some(CelestialSphereReached);
        }

        // Momentum can blow up at coordinate singularities (e.g. the BL polar
        // axis) even when the position stays finite for one more step. Check
        // this only after the position-based conditions above, so a ray that
        // has already escaped past max_radius or crossed the horizon isn't
        // misclassified as a failure just because its momentum diverged
        // afterward (e.g. from grazing the polar axis far from the origin).
        if !cur_y.iter().skip(4).all(|v| v.is_finite()) {
            debug!("last_y: {:?}", _last_y);
            debug!(
                "spherical last_y: {:?}",
                get_position(_last_y, chart).get_as_spherical()
            );
            return Some(CoordinateIsNan);
        }

        None
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn gr21_weak_field_paths_match_tight_small_step_references() {
        use crate::geometry::atlases::Atlas;
        use crate::geometry::spacetimes::{kerr::Kerr, kerr_bl::KerrBL};
        fn compare<G: Geometry>(geometry: &G, position: Point<G::Chart>) {
            for direction in [-1.0, 1.0] {
                let frame = geometry.get_tetrad_at(&position);
                let spatial = frame.z.vector * (direction * 0.96) + frame.x.vector * 0.28;
                let v = -frame.t.vector + spatial;
                let ray = Ray::new(
                    0,
                    0,
                    position,
                    FourVector::new(v[0], v[1], v[2], v[3], position),
                );
                let config = IntegrationConfiguration::new(
                    30_000,
                    700.0,
                    0.01,
                    crate::cli::cli::DEFAULT_EPSILON,
                );
                let (path, stop) = Integrator::new(geometry, config.clone())
                    .integrate(&ray)
                    .unwrap();
                let mut reference_config = config;
                reference_config.allow_large_steps = false;
                reference_config.epsilon = 1e-13;
                let (reference, segments, reference_stop) =
                    Integrator::new(geometry, reference_config)
                        .integrate_with_dense_output(&ray)
                        .unwrap();
                assert_eq!(stop, reference_stop);
                assert_eq!(stop, Some(StopReason::CelestialSphereReached));
                let end = reference.steps.last().unwrap().t;
                let mut index = 0;
                for sample in path.steps.iter().step_by(7).filter(|s| s.t < end) {
                    while index + 1 < segments.len() && reference.steps[index + 1].t < sample.t {
                        index += 1;
                    }
                    let dense = segments[index].output();
                    let fraction =
                        ((sample.t - dense.start_time()) / dense.step_size()).clamp(0.0, 1.0);
                    let expected = segments[index].sample(fraction).unwrap();
                    let position_error =
                        (sample.x.to_cartesian().vector - expected.x.to_cartesian().vector).norm();
                    let momentum_error =
                        (sample.p.to_cartesian().vector - expected.p.to_cartesian().vector).norm();
                    assert!(
                        position_error < 2e-5,
                        "position error {position_error}, t={}",
                        sample.t
                    );
                    assert!(momentum_error < 2e-7, "momentum error {momentum_error}");
                }
            }
        }
        let schwarzschild = Schwarzschild::new(1.0, 1e-4);
        compare(&schwarzschild, Point::new_spherical(0.0, 600.0, 1.2, 0.3));
        let bl = KerrBL::new(1.0, 0.499, 1e-4);
        let position = Point::new_boyer_lindquist(0.499, 1.0, 0.0, 600.0, 1.2, 0.3);
        compare(&bl, position);
        let ks = Kerr::new(1.0, 0.499, 1e-4);
        let position = position
            .chart
            .transition_point(&position, ks.kerr_schild_chart());
        compare(&ks, position);
    }

    #[test]
    fn gr21_flat_escape_uses_fewer_solves_without_long_intersection_segments() {
        use crate::geometry::spacetimes::euclidean::EuclideanSpace;
        let geometry = EuclideanSpace::new();
        let position = Point::new_cartesian(0.0, 2.0, 0.0, 0.0);
        let ray = Ray::new(
            0,
            0,
            position,
            FourVector::new(-1.0, 1.0, 0.0, 0.0, position),
        );
        let config = IntegrationConfiguration::new(512, 15_000.0, 0.01, 1e-9);
        let (path, stop) = Integrator::new(&geometry, config.clone())
            .integrate(&ray)
            .unwrap();
        assert_eq!(stop, Some(StopReason::CelestialSphereReached));
        for pair in path.steps.windows(2) {
            assert!(pair[1].t - pair[0].t <= 1.0 + 1e-10);
            assert!((pair[1].x[1] - pair[0].x[1]).abs() <= 1.0 + 1e-10);
            assert!((pair[1].x[1] - (2.0 + pair[1].t)).abs() < 1e-8);
        }
        // A distant grazing sphere lies inside a large accepted ODE step.
        // Intersection consumers still receive the short, accurate output path.
        use crate::scene_objects::{
            hittable::{Hittable, Segment},
            sphere::Sphere,
        };
        let sphere = Sphere::new(
            1.0,
            std::sync::Arc::new(crate::rendering::texture::BlackBodyMapper::new(0.0)),
            Point::new_cartesian(0.0, 10_000.0, 0.999, 0.0),
            5000.0,
        );
        let hit = path
            .steps
            .windows(2)
            .find_map(|pair| {
                sphere.intersects(&Segment::new(&pair[0], &pair[1], &geometry), &geometry)
            })
            .expect("grazing sphere must not be skipped");
        let expected = 10_000.0 - (1.0 - 0.999_f64.powi(2)).sqrt();
        assert!((hit.intersection_point[1] - expected).abs() < 1e-8);

        let mut conservative = config;
        conservative.allow_large_steps = false;
        let (_, stop) = Integrator::new(&geometry, conservative)
            .integrate(&ray)
            .unwrap();
        assert_eq!(stop, None); // legacy cap cannot cover 15,000 units in 512 solves
    }

    #[test]
    fn gr21_weak_field_policy_accounts_for_mino_time_and_strong_field() {
        use crate::geometry::spacetimes::kerr_bl::KerrBL;
        let geometry = KerrBL::new(2.0, 0.998, 1e-5);
        let config = IntegrationConfiguration::new(1000, 15_000.0, 0.01, 1e-9);
        let integrator = Integrator::new(&geometry, config);
        for (r, large) in [(10.0, false), (1000.0, true)] {
            let position =
                Point::new_boyer_lindquist(0.998, 2.0, 0.0, r, std::f64::consts::FRAC_PI_2, 0.0);
            let momentum = FourVector::new(-1.0, 1.0, 0.0, 0.0, position);
            let (cap, output) = integrator.step_limits(&position, &momentum);
            if large {
                assert!(cap > output && cap < 1e-4);
                assert!(output < 1e-5);
                assert!(cap * geometry.step_parameter_scale(&position) <= 10.0);
            } else {
                assert_eq!((cap, output), (1.0, 1.0));
            }
        }
    }

    use super::*;
    use crate::geometry::spacetimes::schwarzschild::Schwarzschild;

    #[test]
    fn test_should_stop_prefers_celestial_sphere_over_nonfinite_momentum() {
        // A ray whose position has already escaped past max_radius but whose
        // momentum has since diverged (e.g. from grazing a coordinate
        // singularity far from the origin) must be classified as having
        // reached the celestial sphere, not as a NaN failure.
        let geometry = Schwarzschild::new(2.0, 1e-5);
        let integration_configuration = IntegrationConfiguration::new(100, 100.0, 0.01, 1e-5);
        let integrator = Integrator::new(&geometry, integration_configuration);

        let last_y =
            EquationOfMotionState::from_column_slice(&[0.0, 200.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0]);
        let cur_y = EquationOfMotionState::from_column_slice(&[
            0.0,
            200.0, // position: well past max_radius = 100
            1.0,
            0.0,
            1.0,
            1.0,
            0.0,
            f64::INFINITY, // momentum component diverged
        ]);

        let chart = Point::new_spherical(0.0, 0.0, 0.0, 0.0).chart;
        let cur_p = FourVector::new(
            1.0,
            1.0,
            0.0,
            f64::INFINITY,
            Point::new(0.0, 200.0, 1.0, 0.0, chart),
        );

        assert_eq!(
            integrator.should_stop(&last_y, &cur_y, &cur_p, false, 1, chart),
            Some(StopReason::CelestialSphereReached)
        );
    }

    #[test]
    fn test_should_stop_detects_nonfinite_momentum_when_not_escaped() {
        // If the ray hasn't escaped/crossed the horizon, non-finite momentum
        // must still be caught.
        let geometry = Schwarzschild::new(2.0, 1e-5);
        let integration_configuration = IntegrationConfiguration::new(100, 100.0, 0.01, 1e-5);
        let integrator = Integrator::new(&geometry, integration_configuration);

        let last_y =
            EquationOfMotionState::from_column_slice(&[0.0, 10.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0]);
        let cur_y = EquationOfMotionState::from_column_slice(&[
            0.0,
            10.0, // position: well within max_radius = 100
            1.0,
            0.0,
            1.0,
            1.0,
            0.0,
            f64::NAN,
        ]);

        let chart = Point::new_spherical(0.0, 0.0, 0.0, 0.0).chart;
        let cur_p = FourVector::new(
            1.0,
            1.0,
            0.0,
            f64::NAN,
            Point::new(0.0, 10.0, 1.0, 0.0, chart),
        );

        assert_eq!(
            integrator.should_stop(&last_y, &cur_y, &cur_p, false, 1, chart),
            Some(StopReason::CoordinateIsNan)
        );
    }

    #[test]
    fn dense_output_preserves_flat_ray_steps_and_samples_the_segment() {
        use crate::geometry::spacetimes::euclidean::EuclideanSpace;
        let geometry = EuclideanSpace::new();
        let position = Point::new_cartesian(0.0, 2.0, -1.0, 0.5);
        let momentum = FourVector::new(-1.0, 0.6, 0.8, 0.0, position);
        let ray = Ray::new(0, 0, position, momentum);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(8, 100.0, 0.2, 1e-10),
        );
        let (ordinary, ordinary_stop) = integrator.integrate(&ray).unwrap();
        let (dense, segments, dense_stop) = integrator.integrate_with_dense_output(&ray).unwrap();
        assert_eq!(ordinary_stop, dense_stop);
        assert_eq!(ordinary.len(), dense.len());
        assert_eq!(segments.len(), dense.len() - 1);
        for (a, b) in ordinary.steps.iter().zip(&dense.steps) {
            assert_eq!(a.x, b.x);
            assert_eq!(a.p, b.p);
            assert_eq!(a.t, b.t);
            assert_eq!(a.step, b.step);
        }
        for (i, segment) in segments.iter().enumerate() {
            for fraction in [0.0, 0.3, 0.5, 1.0] {
                let sample = segment.sample(fraction).unwrap();
                let expected = position.vector + sample.t * momentum.vector;
                assert!((sample.x.vector - expected).norm() < 1e-12);
                assert!((sample.p.vector - momentum.vector).norm() < 1e-12);
                assert_eq!(sample.p.at, sample.x);
                assert_eq!(sample.step, i);
            }
        }
    }

    #[test]
    fn dense_output_survives_atlas_switches_and_matches_a_great_circle() {
        use crate::geometry::atlases::stereographic::StereographicChart;
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        use nalgebra::Vector4;
        let geometry = HyperSphere { radius: 2.0 };
        let north = StereographicChart::WithNorthPole;
        let south = StereographicChart::WithSouthPole;
        let u: f64 = 1.99;
        let position = Point::new(0.0, u, 0.0, 0.0, north);
        let momentum = FourVector::new(-1.0, (1.0 + u * u) / 4.0, 0.0, 0.0, position);
        let ray = Ray::new(0, 0, position, momentum);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(64, 100.0, 0.05, 1e-10),
        );
        let (dense, segments, _) = integrator.integrate_with_dense_output(&ray).unwrap();
        let initial = Vector4::new(
            (1.0 - u * u) / (1.0 + u * u),
            2.0 * u / (1.0 + u * u),
            0.0,
            0.0,
        );
        let tangent = Vector4::new(-initial[1], initial[0], 0.0, 0.0);
        let mut switches = 0;
        for (i, segment) in segments.iter().enumerate() {
            let a = &dense.steps[i];
            let b = &dense.steps[i + 1];
            if a.x.chart != b.x.chart {
                switches += 1;
            }
            let end = segment.sample_in_chart(1.0, b.x.chart).unwrap();
            assert!((end.x.vector - b.x.vector).norm() < 1e-12);
            assert!((end.p.vector - b.p.vector).norm() < 1e-12);
            let sample = segment.sample_in_chart(0.37, north).unwrap();
            let x = sample.x[1];
            let embedding = Vector4::new(
                (1.0 - x * x) / (1.0 + x * x),
                2.0 * x / (1.0 + x * x),
                0.0,
                0.0,
            );
            let expected = initial * (sample.t / geometry.radius).cos()
                + tangent * (sample.t / geometry.radius).sin();
            assert!((embedding - expected).norm() < 2e-7);
            let there = segment.sample_in_chart(0.37, south).unwrap();
            let back = there.in_chart(north);
            assert!((back.x.vector - sample.x.vector).norm() < 1e-12);
            assert!((back.p.vector - sample.p.vector).norm() < 1e-12);
        }
        assert!(
            switches > 0,
            "the test must exercise an actual chart switch"
        );
    }

    #[test]
    fn dense_output_decodes_mino_time_state_into_affine_momentum() {
        use crate::geometry::spacetimes::kerr_bl::KerrBL;
        let geometry = KerrBL::new(2.0, 0.0, 1e-5);
        let position =
            Point::new_boyer_lindquist(0.0, 2.0, 0.0, 10.0, std::f64::consts::FRAC_PI_2, 0.0);
        // Outgoing radial null ray with conserved E = 1 in the a = 0 limit.
        // dr/d(Mino) = r^2, hence r(t) = 10 / (1 - 10 t), while p^r = 1.
        let momentum = FourVector::new(1.25, 1.0, 0.0, 0.0, position);
        let ray = Ray::new(0, 0, position, momentum);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(8, 100.0, 0.001, 1e-10),
        );
        let (_, segments, _) = integrator.integrate_with_dense_output(&ray).unwrap();
        assert!(!segments.is_empty());
        for segment in &segments {
            for fraction in [0.0, 0.37, 1.0] {
                let sample = segment.sample(fraction).unwrap();
                let expected_r = 10.0 / (1.0 - 10.0 * sample.t);
                assert!((sample.x[1] - expected_r).abs() < 1e-7);
                assert!((sample.p[1] - 1.0).abs() < 1e-7);
                assert!((sample.p[0] - 1.0 / (1.0 - 2.0 / sample.x[1])).abs() < 1e-12);
                assert_eq!(sample.p.at, sample.x);
            }
            for fraction in [0.0, 1.0] {
                let sample = segment.sample(fraction).unwrap();
                let derivative = segment.output().derivative(fraction).unwrap();
                let scale = geometry.step_parameter_scale(&sample.x);
                for mu in 0..4 {
                    assert!((derivative[mu] - scale * sample.p[mu]).abs() < 1e-10);
                }
            }
        }
    }
}
