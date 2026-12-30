use crate::rendering::error::RaytracerError;
use crate::rendering::integration::dense_output::HermiteDenseOutput;
use crate::rendering::integration::integrator::IntegrationError;
use nalgebra::OVector;
use nalgebra::allocator::Allocator;
use nalgebra::{DefaultAllocator, Dim};

pub trait OdeFunction<D: Dim>
where
    DefaultAllocator: Allocator<D>,
{
    fn apply(&self, t: f64, y: &OVector<f64, D>) -> OVector<f64, D>;
}

// See https://en.wikipedia.org/wiki/Runge%E2%80%93Kutta%E2%80%93Fehlberg_method

const A1: f64 = 0.0;
const A2: f64 = 2.0 / 9.0;
const A3: f64 = 1.0 / 3.0;
const A4: f64 = 3.0 / 4.0;
const A5: f64 = 1.0;
const A6: f64 = 5.0 / 6.0;

const B_2_1: f64 = 2.0 / 9.0;
const B_3_1: f64 = 1.0 / 12.0;
const B_4_1: f64 = 69.0 / 128.0;
const B_5_1: f64 = -17.0 / 12.0;
const B_6_1: f64 = 65.0 / 432.0;

const B_3_2: f64 = 1.0 / 4.0;
const B_4_2: f64 = -243.0 / 128.0;
const B_5_2: f64 = 27.0 / 4.0;
const B_6_2: f64 = -5.0 / 16.0;

const B_4_3: f64 = 135.0 / 64.0;
const B_5_3: f64 = -27.0 / 5.0;
const B_6_3: f64 = 13.0 / 16.0;

const B_5_4: f64 = 16.0 / 15.0;
const B_6_4: f64 = 4.0 / 27.0;

const B_6_5: f64 = 5.0 / 144.0;

const CH_1: f64 = 47.0 / 450.0;
const CH_2: f64 = 0.0;
const CH_3: f64 = 12.0 / 25.0;
const CH_4: f64 = 32.0 / 225.0;
const CH_5: f64 = 1.0 / 30.0;
const CH_6: f64 = 6.0 / 25.0;

const CT_1: f64 = 1.0 / 150.0;
const CT_2: f64 = 0.0;
const CT_3: f64 = -3.0 / 100.0;
const CT_4: f64 = 16.0 / 75.0;
const CT_5: f64 = 1.0 / 20.0;
const CT_6: f64 = -6.0 / 25.0;

const BETA: f64 = 0.9;
const CONVERGENCY_ORDER: f64 = 5.0;
const ERROR_RATIO_SMALL_ERROR: f64 = 1e-5;
const MAX_RETRY_STEP: i32 = 100;
/// Conservative default for callers without a geometry-specific policy.
#[cfg(test)]
const H_MAX: f64 = 1.0;
/// Lower bound on a single step. If the controller demands a smaller step,
/// we accept a finite solution at hand rather than spinning to
/// MAX_RETRY_STEP and aborting the entire ray.
const H_MIN: f64 = 1e-12;
/// Multiplicative cap when growing h between successful steps. Prevents
/// runaway expansion when the error drops to zero on a particularly easy
/// region of the trajectory.
const H_GROWTH_CAP: f64 = 4.0;
/// `epsilon / error` from which the controller's proposal exceeds `H_GROWTH_CAP`:
/// (`H_GROWTH_CAP` / `BETA`)^5 = 1734.2, rounded up.
const EASY_STEP_RATIO: f64 = 1735.0;

fn rkf45_step<D: Dim>(
    y: &OVector<f64, D>,
    t: f64,
    h: f64,
    f: &dyn OdeFunction<D>,
) -> (OVector<f64, D>, OVector<f64, D>, OVector<f64, D>)
where
    DefaultAllocator: Allocator<D>,
{
    let derivative_start = f.apply(t + A1 * h, y);
    let k1 = h * &derivative_start;
    let k2 = h * f.apply(t + A2 * h, &(y + B_2_1 * k1.clone()));
    let k3 = h * f.apply(t + A3 * h, &(y + B_3_1 * k1.clone() + B_3_2 * k2.clone()));
    let k4 = h * f.apply(
        t + A4 * h,
        &(y + B_4_1 * k1.clone() + B_4_2 * k2.clone() + B_4_3 * k3.clone()),
    );
    let k5 = h * f.apply(
        t + A5 * h,
        &(y + B_5_1 * k1.clone() + B_5_2 * k2.clone() + B_5_3 * k3.clone() + B_5_4 * k4.clone()),
    );
    let k6 = h * f.apply(
        t + A6 * h,
        &(y + B_6_1 * k1.clone()
            + B_6_2 * k2.clone()
            + B_6_3 * k3.clone()
            + B_6_4 * k4.clone()
            + B_6_5 * k5.clone()),
    );

    let y_new = y
        + CH_1 * k1.clone()
        + CH_2 * k2.clone()
        + CH_3 * k3.clone()
        + CH_4 * k4.clone()
        + CH_5 * k5.clone()
        + CH_6 * k6.clone();
    let truncation_error = CT_1 * k1 + CT_2 * k2 + CT_3 * k3 + CT_4 * k4 + CT_5 * k5 + CT_6 * k6;
    (y_new, truncation_error, derivative_start)
}

/// One accepted adaptive step.
///
/// Keeping `h_taken` and `h_next` apart matters: the controller's proposed
/// next step can differ from the step just taken, so advancing `t` by the
/// proposal would desynchronise the recorded parameterisation from the state.
#[derive(Debug)]
pub struct AcceptedStep<D: Dim>
where
    DefaultAllocator: Allocator<D>,
{
    /// The state advanced by `h_taken`.
    pub state: OVector<f64, D>,
    /// The step size actually used to produce `state`: advance the integration
    /// parameter by this, `t += h_taken`.
    pub h_taken: f64,
    /// The step size suggested for the following call.
    pub h_next: f64,
}

/// Advance the ODE by one adaptive RKF45 step.
#[cfg(test)]
pub fn rkf45<D: Dim>(
    y: &OVector<f64, D>,
    t: f64,
    h: f64,
    epsilon: f64,
    f: &dyn OdeFunction<D>,
) -> Result<AcceptedStep<D>, RaytracerError>
where
    DefaultAllocator: Allocator<D>,
{
    rkf45_accepted(y, t, h, epsilon, f, H_MAX, H_MAX).map(|(step, _)| step)
}

/// Advance one accepted RKF45 step and retain a cubic Hermite interpolant (for tests).
///
/// Returns `(dense_output, h_next)`. The output's step size is the step actually
/// accepted, including adaptive retries. Reuses the first RK derivative and
/// evaluates the ODE once more at the accepted endpoint. Interior accuracy is
/// cubic Hermite accuracy, not a certified RK error bound.
#[cfg(test)]
pub fn rkf45_with_dense_output<D: Dim>(
    y: &OVector<f64, D>,
    t: f64,
    h: f64,
    epsilon: f64,
    f: &dyn OdeFunction<D>,
) -> Result<(HermiteDenseOutput<D>, f64), RaytracerError>
where
    DefaultAllocator: Allocator<D>,
{
    let (step, derivative_start) = rkf45_accepted(y, t, h, epsilon, f, H_MAX, H_MAX)?;
    Ok((dense_output(y, t, &step, &derivative_start, f), step.h_next))
}

/// Component-wise RMS with atol = rtol = epsilon. The returned norm is
/// compared with epsilon; dividing by 1 + max(|old|, |new|) avoids overflow
/// from multiplying large state values by a tolerance. hypot avoids squaring
/// overflow and retains small errors. Non-finite errors are never masked.
fn scaled_error<D: Dim>(
    error: &OVector<f64, D>,
    old: &OVector<f64, D>,
    new: &OVector<f64, D>,
) -> f64
where
    DefaultAllocator: Allocator<D>,
{
    let mut norm = 0.0_f64;
    for ((e, a), b) in error.iter().zip(old.iter()).zip(new.iter()) {
        if !e.is_finite() || !a.is_finite() || !b.is_finite() {
            return f64::INFINITY;
        }
        norm = norm.hypot(e / (1.0 + a.abs().max(b.abs())));
    }
    norm / (error.len() as f64).sqrt()
}

/// The cubic Hermite interpolant of an accepted step from `y` at `t`. Evaluates the ODE once
/// more, at the step's end.
pub(crate) fn dense_output<D: Dim>(
    y: &OVector<f64, D>,
    t: f64,
    step: &AcceptedStep<D>,
    derivative_start: &OVector<f64, D>,
    f: &dyn OdeFunction<D>,
) -> HermiteDenseOutput<D>
where
    DefaultAllocator: Allocator<D>,
{
    HermiteDenseOutput::new(
        t,
        step.h_taken,
        y.clone(),
        step.state.clone(),
        derivative_start.clone(),
        f.apply(t + step.h_taken, &step.state),
    )
}

/// A step of at most `max_step` and the derivative at its start. The interior of a step longer
/// than `output_step` is checked independently; consumers must subdivide it at `output_step` or
/// finer, with `dense_output`.
pub(crate) fn rkf45_accepted<D: Dim>(
    y: &OVector<f64, D>,
    t: f64,
    h: f64,
    epsilon: f64,
    f: &dyn OdeFunction<D>,
    max_step: f64,
    output_step: f64,
) -> Result<(AcceptedStep<D>, OVector<f64, D>), RaytracerError>
where
    DefaultAllocator: Allocator<D>,
{
    let mut h_cur = h.clamp(H_MIN, max_step);
    for _i in 0..MAX_RETRY_STEP {
        let (y_new, error, derivative_start) = rkf45_step(y, t, h_cur, f);
        let mut truncation_error = scaled_error(&error, y, &y_new);

        // NaN comparisons do not reject a trial; check finiteness explicitly
        // before the error controller or the finite-error H_MIN fallback.
        if !truncation_error.is_finite()
            || !y_new.iter().all(|v| v.is_finite())
            || !derivative_start.iter().all(|v| v.is_finite())
        {
            if h_cur <= H_MIN {
                return Err(RaytracerError::IntegrationError(
                    IntegrationError::NonFiniteStep,
                ));
            }
            h_cur = (h_cur / 2.0).max(H_MIN);
            continue;
        }

        if h_cur > output_step {
            let end_derivative = f.apply(t + h_cur, &y_new);
            let dense = HermiteDenseOutput::new(
                t,
                h_cur,
                y.clone(),
                y_new.clone(),
                derivative_start.clone(),
                end_derivative,
            );
            // Midpoint-only checks miss antisymmetric interpolation errors.
            // Independently evaluate quarter, half and three-quarter states.
            for fraction in [0.25, 0.5, 0.75] {
                let (reference, reference_error, _) = rkf45_step(y, t, h_cur * fraction, f);
                let interpolated = dense.evaluate(fraction).expect("fraction is in [0,1]");
                truncation_error =
                    truncation_error.max(8.0 * scaled_error(&reference_error, y, &reference));
                truncation_error = truncation_error
                    .max(8.0 * scaled_error(&(interpolated - &reference), y, &reference));
            }
            if !truncation_error.is_finite() {
                h_cur = (h_cur / 2.0).max(H_MIN);
                continue;
            }
        }

        // Compute the proposed next step. Guard against truncation_error == 0
        // (which would otherwise make h_new = +inf) and clamp the proposal so
        // the controller cannot grow the step without bound on easy regions.
        // The fifth root is only needed where it decides: an error this far below the tolerance
        // grows the step by the cap anyway.
        let h_proposed = if truncation_error * EASY_STEP_RATIO > epsilon {
            BETA * h_cur * (epsilon / truncation_error).powf(1.0 / CONVERGENCY_ORDER)
        } else {
            h_cur * H_GROWTH_CAP
        };
        let h_proposed = h_proposed.min(h_cur * H_GROWTH_CAP).clamp(H_MIN, max_step);

        if truncation_error > epsilon {
            // Halve the step size and retry — but if we have already hit the
            // minimum step, accept what we have rather than aborting the ray.
            if h_cur <= H_MIN {
                let step = AcceptedStep {
                    state: y_new,
                    h_taken: h_cur,
                    h_next: h_cur,
                };
                return Ok((step, derivative_start));
            }
            h_cur = (h_proposed / 2.0).clamp(H_MIN, max_step);
        } else {
            // step is accepted
            let h_next = if truncation_error / epsilon < ERROR_RATIO_SMALL_ERROR {
                (h_cur * H_GROWTH_CAP).clamp(H_MIN, max_step)
            } else {
                h_proposed
            };
            let step = AcceptedStep {
                state: y_new,
                h_taken: h_cur,
                h_next,
            };
            return Ok((step, derivative_start));
        }
    }
    Err(RaytracerError::IntegrationError(
        IntegrationError::MaxStepsReached,
    ))
}

#[cfg(test)]
mod tests {
    #[test]
    fn gr21_scaled_rms_preserves_small_components_and_zero_scale() {
        use nalgebra::Vector2;
        let old = Vector2::new(1e12, 0.0);
        let new = old;
        let error = Vector2::new(1000.0, 1e-5);
        let norm = super::scaled_error(&error, &old, &new);
        assert!(norm > 7e-6 && norm < 8e-6);
        assert_eq!(super::scaled_error(&Vector2::zeros(), &old, &new), 0.0);
        assert!(super::scaled_error(&Vector2::new(f64::NAN, 0.0), &old, &new).is_infinite());
        let enormous = Vector2::repeat(1e300);
        assert!(super::scaled_error(&enormous, &enormous, &enormous).is_finite());
    }

    /// Skipping the fifth root for easy steps must not change the step size.
    #[test]
    fn easy_step_ratio_is_past_the_growth_cap() {
        let growth = super::BETA * super::EASY_STEP_RATIO.powf(1.0 / super::CONVERGENCY_ORDER);
        assert!(growth > super::H_GROWTH_CAP && growth < super::H_GROWTH_CAP * 1.001);
    }

    #[test]
    fn gr21_quarter_checks_reject_hidden_dense_output_error() {
        use nalgebra::{Const, Vector1};
        struct Polynomial;
        impl super::OdeFunction<Const<1>> for Polynomial {
            fn apply(&self, t: f64, _: &Vector1<f64>) -> Vector1<f64> {
                // y=t^2(1-t)^2(t-1/2); endpoints/derivatives and midpoint
                // vanish, while quarter points do not.
                Vector1::new(5.0 * t.powi(4) - 10.0 * t.powi(3) + 6.0 * t * t - t)
            }
        }
        let start = Vector1::zeros();
        let (step, derivative_start) =
            super::rkf45_accepted(&start, 0.0, 1.0, 1e-9, &Polynomial, 1.0, 0.01).unwrap();
        let dense = super::dense_output(&start, 0.0, &step, &derivative_start, &Polynomial);
        assert!(dense.step_size() < 1.0);
        for fraction in [0.25, 0.5, 0.75] {
            let t = fraction * dense.step_size();
            let expected = t * t * (1.0 - t).powi(2) * (t - 0.5);
            assert!((dense.evaluate(fraction).unwrap()[0] - expected).abs() < 1e-9);
        }
    }

    #[test]
    fn gr21_relative_control_tracks_mixed_scale_exponential() {
        use nalgebra::{Const, Vector2};
        struct Growth;
        impl super::OdeFunction<Const<2>> for Growth {
            fn apply(&self, _: f64, y: &Vector2<f64>) -> Vector2<f64> {
                *y
            }
        }
        let mut y = Vector2::new(1e8, 1.0);
        let mut t = 0.0;
        let mut h: f64 = 0.1;
        for _ in 0..1000 {
            if t >= 1.0 {
                break;
            }
            let step = super::rkf45(&y, t, h.min(1.0 - t), 1e-10, &Growth).unwrap();
            t += step.h_taken;
            h = step.h_next;
            y = step.state;
        }
        assert!(t >= 1.0);
        assert!((y[0] / 1e8 - std::f64::consts::E).abs() < 1e-8);
        assert!((y[1] - std::f64::consts::E).abs() < 1e-8);
    }

    use crate::rendering::integration::runge_kutta::{
        AcceptedStep, OdeFunction, rkf45, rkf45_with_dense_output,
    };
    use approx::assert_abs_diff_eq;
    use nalgebra::{Const, OVector, Vector2};
    use std::cell::Cell;

    struct NonFiniteBeyond {
        boundary: f64,
        value: f64,
    }

    impl OdeFunction<Const<2>> for NonFiniteBeyond {
        fn apply(&self, t: f64, _: &Vector2<f64>) -> Vector2<f64> {
            Vector2::repeat(if t > self.boundary { self.value } else { 1.0 })
        }
    }

    #[test]
    fn nonfinite_trials_shrink_until_finite() {
        for value in [f64::NAN, f64::INFINITY] {
            let ode = NonFiniteBeyond {
                boundary: 0.3,
                value,
            };
            let step = rkf45(&Vector2::zeros(), 0.0, 1.0, 1e-9, &ode).unwrap();
            assert_eq!(step.h_taken, 0.25);
            assert_abs_diff_eq!(step.state, Vector2::repeat(0.25), epsilon = 1e-14);
            assert!(step.h_next.is_finite());
        }
    }

    #[test]
    fn nonfinite_trials_fail_at_minimum_step() {
        for value in [f64::NAN, f64::INFINITY] {
            for h in [1.0, super::H_MIN] {
                let ode = NonFiniteBeyond {
                    boundary: -1.0,
                    value,
                };
                let result = rkf45(&Vector2::zeros(), 0.0, h, 1e-9, &ode);
                assert!(matches!(
                    result,
                    Err(crate::rendering::error::RaytracerError::IntegrationError(
                        crate::rendering::integration::integrator::IntegrationError::NonFiniteStep
                    ))
                ));
            }
        }
    }

    struct SimpleEquation {}

    // d^2 y/dt^2 = a
    // -> dy_1/dt = y_2
    // -> dy_2/dt = a
    // initial conditions: y_1(0) = 1.0, y_2(0) = 2.0
    impl OdeFunction<Const<2>> for SimpleEquation {
        fn apply(&self, _: f64, y: &OVector<f64, Const<2>>) -> OVector<f64, Const<2>> {
            let a = 2.0;
            Vector2::new(y[1], a)
        }
    }

    fn solution_simple_equation(t: f64) -> OVector<f64, Const<2>> {
        let a = 2.0;
        let x1_0 = 1.0;
        let x2_0 = 2.0;

        let x1 = 0.5 * a * t * t + x2_0 * t + x1_0;
        let x2 = a * t + x2_0;

        Vector2::new(x1, x2)
    }

    #[test]
    fn rk4_works() {
        let mut y = Vector2::new(1.0, 2.0);
        let simple_equation = SimpleEquation {};

        let step_size = 0.0000001;
        let mut t = 0.0;
        let mut h = step_size;
        while t <= 25.0 {
            let step = rkf45(&y, t, h, 1e-10, &simple_equation).unwrap();
            y = step.state;
            t += step.h_taken;
            h = step.h_next;
        }
        // `t` now advances by the step actually taken, so the state stays in
        // sync with the integration parameter and we can assert against solution(t).
        assert_abs_diff_eq!(y, solution_simple_equation(t), epsilon = 1e-5);

        while t <= 50.0 {
            let step = rkf45(&y, t, h, 1e-10, &simple_equation).unwrap();
            y = step.state;
            t += step.h_taken;
            h = step.h_next;
        }
        assert_abs_diff_eq!(y, solution_simple_equation(t), epsilon = 1e-5);
    }

    struct Polynomial;

    impl OdeFunction<Const<2>> for Polynomial {
        fn apply(&self, t: f64, _: &Vector2<f64>) -> Vector2<f64> {
            Vector2::new(3.0 * t * t, 2.0 * t)
        }
    }

    #[test]
    fn dense_output_reproduces_cubics_and_parameter_derivatives() {
        // Non-autonomous RHS tests that endpoint derivatives use t + h_taken.
        let t: f64 = 2.0;
        let initial = Vector2::new(t.powi(3), t.powi(2));
        let (output, _) = rkf45_with_dense_output(&initial, t, 0.4, 1e-10, &Polynomial).unwrap();
        assert_eq!(output.start_time(), t);
        assert_eq!(output.step_size(), 0.4);
        for s in [0.0, 0.13, 0.5, 0.83, 1.0] {
            let time = t + s * output.step_size();
            assert_abs_diff_eq!(
                output.evaluate(s).unwrap(),
                Vector2::new(time.powi(3), time.powi(2)),
                epsilon = 1e-12
            );
            assert_abs_diff_eq!(
                output.derivative(s).unwrap(),
                Vector2::new(3.0 * time * time, 2.0 * time),
                epsilon = 1e-12
            );
        }
        for s in [-0.01, 1.01, f64::NAN, f64::INFINITY] {
            assert!(output.evaluate(s).is_none());
            assert!(output.derivative(s).is_none());
        }
    }

    struct Exponential {
        calls: Cell<usize>,
    }

    impl OdeFunction<Const<2>> for Exponential {
        fn apply(&self, _: f64, y: &Vector2<f64>) -> Vector2<f64> {
            self.calls.set(self.calls.get() + 1);
            *y
        }
    }

    #[test]
    fn dense_output_uses_the_accepted_step_and_one_extra_rhs_evaluation() {
        let equation = Exponential {
            calls: Cell::new(0),
        };
        let initial = Vector2::new(1.0, 2.0);
        let AcceptedStep {
            state: end,
            h_taken,
            h_next,
        } = rkf45(&initial, 0.7, 1.0, 1e-12, &equation).unwrap();
        let ordinary_calls = equation.calls.replace(0);
        assert!(
            h_taken < 1.0,
            "the requested step must be rejected in this test"
        );
        let (output, dense_h_next) =
            rkf45_with_dense_output(&initial, 0.7, 1.0, 1e-12, &equation).unwrap();
        assert_eq!(output.step_size(), h_taken);
        assert_eq!(dense_h_next, h_next);
        assert_eq!(output.evaluate(0.0).unwrap(), initial);
        assert_eq!(output.evaluate(1.0).unwrap(), end);
        assert_eq!(output.derivative(0.0).unwrap(), initial);
        assert_eq!(output.derivative(1.0).unwrap(), end);
        assert_eq!(equation.calls.get(), ordinary_calls + 1);
        output.evaluate(0.5).unwrap();
        output.derivative(0.5).unwrap();
        assert_eq!(
            equation.calls.get(),
            ordinary_calls + 1,
            "sampling must not reevaluate the ODE"
        );
    }

    #[test]
    fn dense_output_midpoint_error_converges_at_fourth_order() {
        let equation = Exponential {
            calls: Cell::new(0),
        };
        let error = |h: f64| {
            let (output, _) =
                rkf45_with_dense_output(&Vector2::new(1.0, 1.0), 0.0, h, 1.0, &equation).unwrap();
            assert_eq!(output.step_size(), h);
            (output.evaluate(0.5).unwrap()[0] - (h / 2.0).exp()).abs()
        };
        let ratio = error(0.2) / error(0.1);
        assert!(
            ratio > 14.0 && ratio < 20.0,
            "fourth-order error ratio: {ratio}"
        );
    }
}
