//! Cubic Hermite interpolation within an accepted integration step.
//!
//! This interpolates the solver's state in its original chart and parameter.
//! It is a fourth-order local interpolant for smooth, accurately known endpoint
//! data, not the RK method's fifth-order continuous extension. The RK endpoint
//! error estimate does not bound the error inside this interpolant.

#[cfg(test)]
use crate::geometry::coordinates::chart::GeometryChart;
#[cfg(test)]
use crate::geometry::coordinates::conversion::CartesianConvertible;
#[cfg(test)]
use crate::geometry::geometry::GeodesicSolver;
#[cfg(test)]
use crate::geometry::quotient::Walls;
use crate::rendering::integration::hermite::hermite_coefficients;
#[cfg(test)]
use crate::rendering::integration::integrator::Step;
#[cfg(test)]
use crate::rendering::integration::state::get_position;
#[cfg(test)]
use nalgebra::Const;
use nalgebra::allocator::Allocator;
use nalgebra::{DefaultAllocator, Dim, OVector};
#[cfg(test)]
use std::rc::Rc;

/// Endpoint states and ODE derivatives for a single accepted step.
///
/// Fractions run from zero to one. Derivatives are with respect to the
/// solver's integration parameter, which need not be the affine parameter.
#[derive(Debug, Clone)]
pub struct HermiteDenseOutput<D: Dim>
where
    DefaultAllocator: Allocator<D>,
{
    start_time: f64,
    step_size: f64,
    start: OVector<f64, D>,
    end: OVector<f64, D>,
    derivative_start: OVector<f64, D>,
    derivative_end: OVector<f64, D>,
}

impl<D: Dim> HermiteDenseOutput<D>
where
    DefaultAllocator: Allocator<D>,
{
    pub(crate) fn new(
        start_time: f64,
        step_size: f64,
        start: OVector<f64, D>,
        end: OVector<f64, D>,
        derivative_start: OVector<f64, D>,
        derivative_end: OVector<f64, D>,
    ) -> Self {
        Self {
            start_time,
            step_size,
            start,
            end,
            derivative_start,
            derivative_end,
        }
    }

    /// Restrict the same cubic to an interval, preserving exact endpoints.
    pub(crate) fn interval(&self, start: f64, end: f64) -> Self {
        Self::new(
            self.start_time + start * self.step_size,
            (end - start) * self.step_size,
            self.evaluate(start).unwrap(),
            self.evaluate(end).unwrap(),
            self.derivative(start).unwrap(),
            self.derivative(end).unwrap(),
        )
    }

    pub fn start_time(&self) -> f64 {
        self.start_time
    }

    pub fn step_size(&self) -> f64 {
        self.step_size
    }

    pub fn end_state(&self) -> &OVector<f64, D> {
        &self.end
    }

    /// Evaluate the state without advancing the ODE. No extrapolation is allowed.
    pub fn evaluate(&self, fraction: f64) -> Option<OVector<f64, D>> {
        if !(0.0..=1.0).contains(&fraction) {
            return None;
        }
        // Preserve the accepted endpoints exactly, including terminal states
        // with nonfinite components whose derivatives cannot be evaluated.
        if fraction == 0.0 {
            return Some(self.start.clone());
        }
        if fraction == 1.0 {
            return Some(self.end.clone());
        }
        let [c0, c1, c2, c3] = self.coefficients();
        let s = fraction;
        Some(c0 + (c1 + (c2 + c3 * s) * s) * s)
    }

    /// Coefficients of the cubic in the fraction (see `hermite_coefficients`): the endpoint
    /// derivatives scaled by the step to derivatives by the fraction.
    fn coefficients(&self) -> [OVector<f64, D>; 4] {
        hermite_coefficients(
            self.start.clone(),
            self.end.clone(),
            &self.derivative_start * self.step_size,
            &self.derivative_end * self.step_size,
        )
    }

    /// Derivative of the interpolant with respect to the integration parameter.
    /// This is not necessarily the ODE evaluated at the interpolated state.
    pub fn derivative(&self, fraction: f64) -> Option<OVector<f64, D>> {
        if !(0.0..=1.0).contains(&fraction) {
            return None;
        }
        if fraction == 0.0 {
            return Some(self.derivative_start.clone());
        }
        if fraction == 1.0 {
            return Some(self.derivative_end.clone());
        }
        let s = fraction;
        Some(
            (&self.end - &self.start) * ((-6.0 * s * s + 6.0 * s) / self.step_size)
                + &self.derivative_start * (3.0 * s * s - 4.0 * s + 1.0)
                + &self.derivative_end * (3.0 * s * s - 2.0 * s),
        )
    }
}

/// Dense output for one ray segment, retaining the solver that produced it.
///
/// Solver state is not always `(position, momentum)`: Kerr BL stores Mino-time
/// radial and polar velocities. Keep the original solver to decode it correctly,
/// even after the integrator switches to a different chart and solver.
#[cfg(test)]
pub struct DenseRaySegment<C: CartesianConvertible> {
    output: HermiteDenseOutput<Const<8>>,
    solver: Rc<dyn GeodesicSolver<Chart = C>>,
    step: usize,
}

#[cfg(test)]
impl<C: CartesianConvertible> DenseRaySegment<C> {
    pub(crate) fn new(
        output: HermiteDenseOutput<Const<8>>,
        solver: Rc<dyn GeodesicSolver<Chart = C>>,
        step: usize,
    ) -> Self {
        Self {
            output,
            solver,
            step,
        }
    }

    pub fn output(&self) -> &HermiteDenseOutput<Const<8>> {
        &self.output
    }

    /// Return position and physical momentum in the segment's integration chart.
    pub fn sample(&self, fraction: f64) -> Option<Step<C>> {
        let state = self.output.evaluate(fraction)?;
        let x = get_position(&state, self.solver.chart());
        Some(Step {
            x,
            p: self.solver.momentum_from_state(&state),
            t: self.output.start_time + fraction * self.output.step_size,
            step: self.step,
            walls: Walls::NONE,
        })
    }
}

#[cfg(test)]
impl<C: GeometryChart> DenseRaySegment<C> {
    /// Evaluate first, then perform an exact atlas transition. Interpolating
    /// already-transformed endpoints would generally describe a different curve.
    /// The requested chart must be valid at the sampled event.
    pub fn sample_in_chart(&self, fraction: f64, chart: C) -> Option<Step<C>> {
        Some(self.sample(fraction)?.in_chart(chart))
    }
}

#[cfg(test)]
mod tests {
    use super::HermiteDenseOutput;
    use nalgebra::Vector1;

    #[test]
    fn derivative_does_not_cancel_large_coordinate_offsets() {
        let output = HermiteDenseOutput::new(
            0.0,
            1.0,
            Vector1::new(1e12),
            Vector1::new(1e12 + 0.5),
            Vector1::new(0.5),
            Vector1::new(0.5),
        );
        for fraction in [0.13, 0.37, 0.5, 0.83] {
            assert!((output.derivative(fraction).unwrap()[0] - 0.5).abs() < 1e-12);
        }
    }
}
