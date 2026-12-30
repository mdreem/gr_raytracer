use crate::geometry::circular_orbit;
use crate::rendering::error::RaytracerError;
use log::{error, info};
use std::f64::consts::PI;

/// Trait for computing the temperature at a given radius.
pub trait TemperatureComputer: Sync {
    fn compute_temperature(&self, radius: f64) -> Result<f64, RaytracerError>;
    /// The smallest radius the profile is defined at, if it has an inner edge.
    fn innermost_radius(&self) -> Option<f64> {
        None
    }
}

/// A temperature computer that returns a constant temperature.
pub struct ConstantTemperatureComputer {
    temperature: f64,
}

impl ConstantTemperatureComputer {
    pub fn new(temperature: f64) -> Self {
        Self { temperature }
    }
}

impl TemperatureComputer for ConstantTemperatureComputer {
    fn compute_temperature(&self, _radius: f64) -> Result<f64, RaytracerError> {
        Ok(self.temperature)
    }
}

/// A temperature computer for a thin accretion disk around a Kerr black hole.
pub struct KerrTemperatureComputer {
    a: f64,
    radius: f64,
    /// Where the profile starts, with no torque and so no flux: the innermost stable circular
    /// orbit (ISCO). Past extremal spin it is the disc's inner edge if that is farther out, see
    /// `new`.
    inner_edge: f64,
    /// Mass accretion rate in internal units.
    m_dot: f64,
    radial_temperature_profile: Vec<(f64, f64)>,
}

const NUM_LUT_STEPS: usize = 1000;
const NUM_INTEGRATION_STEPS: i32 = 1000;
const NUM_STEPS_FIND_MAXIMUM: usize = 128;

impl KerrTemperatureComputer {
    /// Past extremal spin (|a| > M, a naked singularity) the prograde ISCO lies at 2/3 M to 1 M
    /// or a little farther out, where a disc that reached it would shine so much more than
    /// everywhere else that, scaled to its peak, the rest is dark. There the disc is truncated at
    /// `inner_radius`, with no torque on that edge, if it is outside the ISCO. Otherwise
    /// `inner_radius` does not matter: the profile is that of a disc down to the ISCO.
    pub fn new(
        temperature: f64,
        inner_radius: f64,
        outer_radius: f64,
        a: f64,
        radius: f64,
    ) -> Result<Self, RaytracerError> {
        // At exactly a = M the ISCO is also the photon orbit, where the energy and the angular
        // momentum of an orbiting particle are 0/0. The flux has a limit there: take it from a
        // spin that is only just smaller.
        let extremal = 0.5 * radius;
        let a = if (a.abs() - extremal).abs() < 1e-9 * extremal {
            a.signum() * extremal * (1.0 - 1e-9)
        } else {
            a
        };
        let r_isco = circular_orbit::r_isco(radius, a);
        let inner_edge = if a.abs() > extremal {
            r_isco.max(inner_radius)
        } else {
            r_isco
        };
        let effective_outer_radius = if outer_radius <= inner_edge {
            let adjusted = inner_edge + 1e-6_f64.max(inner_edge.abs() * 1e-9);
            info!(
                "outer_radius ({}) <= inner_edge ({}); clamping to {} for stable LUT construction.",
                outer_radius, inner_edge, adjusted
            );
            adjusted
        } else {
            outer_radius
        };
        info!(
            "Temperature profile starts at {} (ISCO: {}) for a: {} and radius: {}",
            inner_edge, r_isco, a, radius
        );
        let r0 = radius;

        let mut tmp_computer = Self {
            a,
            radius,
            inner_edge,
            m_dot: 1.0,
            radial_temperature_profile: Vec::new(),
        };

        let (max_r, max_f) = tmp_computer.find_peak_flux(effective_outer_radius)?;
        info!("Max f: {} at radius: {}", max_f, max_r);

        let integral = tmp_computer.compute_integral(max_r, inner_edge)?;
        let pre_factor = tmp_computer.compute_prefactor(max_r)?;
        let coefficient = -1.0 / (PI * r0 * r0);

        // target: f = sigma_sb * T^4 = integral * pre_factor * coefficient * m_dot
        let sigma_sb = SIGMA_SB;
        let f = sigma_sb * temperature.powf(4.0);
        let m_dot = f / (coefficient * pre_factor * integral);
        info!(
            "Computed m_dot: {} for target temperature: {}",
            m_dot, temperature
        );

        tmp_computer.m_dot = m_dot;

        // Build radial temperature profile
        let mut profile = Vec::with_capacity(NUM_LUT_STEPS);
        // Even steps in s = sqrt(r - inner_edge), not in r: the temperature leaves the ISCO like
        // sqrt(r - inner_edge), where its slope by r is infinite and a table even in r, read
        // linearly, was off by 1e-3 of the flux. In s it starts linearly, and the samples lie
        // densest where the profile is steepest.
        let profile_step =
            (effective_outer_radius - inner_edge).sqrt() / (NUM_LUT_STEPS - 1) as f64;
        for i in 0..NUM_LUT_STEPS {
            let s = i as f64 * profile_step;
            let r = if i == NUM_LUT_STEPS - 1 {
                effective_outer_radius
            } else {
                inner_edge + s * s
            };
            let f_val = tmp_computer.compute_f(r)?;
            let temp = (f_val / sigma_sb).max(0.0).powf(0.25);
            profile.push((r, temp));
        }
        tmp_computer.radial_temperature_profile = profile;

        Ok(tmp_computer)
    }

    /// Bracket the inner flux peak on a logarithmic offset grid, then refine
    /// it locally. Keep sampled endpoints: a narrow disc can peak at r_out.
    fn find_peak_flux(&self, outer_radius: f64) -> Result<(f64, f64), RaytracerError> {
        let span = outer_radius - self.inner_edge;
        let offset_scale = self.inner_edge * 1e-6;
        let log_span = (span / offset_scale).ln_1p();
        let mut radii = [0.0; NUM_STEPS_FIND_MAXIMUM];
        let mut best_index = 0;
        let mut best = (self.inner_edge, 0.0);
        for (i, r) in radii.iter_mut().enumerate() {
            *r = if i == NUM_STEPS_FIND_MAXIMUM - 1 {
                outer_radius
            } else {
                self.inner_edge
                    + offset_scale
                        * (log_span * i as f64 / (NUM_STEPS_FIND_MAXIMUM - 1) as f64).exp_m1()
            };
            let flux = self.compute_f(*r)?;
            if flux > best.1 {
                best = (*r, flux);
                best_index = i;
            }
        }

        let mut left = radii[best_index.saturating_sub(1)];
        let mut right = radii[(best_index + 1).min(NUM_STEPS_FIND_MAXIMUM - 1)];
        let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
        let mut c = right - ratio * (right - left);
        let mut d = left + ratio * (right - left);
        let mut fc = self.compute_f(c)?;
        let mut fd = self.compute_f(d)?;
        // Bounded work; beyond this precision finite-difference noise in the
        // flux is more significant than the uncertainty in the peak radius.
        for _ in 0..48 {
            for candidate in [(c, fc), (d, fd)] {
                if candidate.1 > best.1 {
                    best = candidate;
                }
            }
            if right - left <= 1e-10 * self.inner_edge {
                break;
            }
            if fc > fd {
                right = d;
                d = c;
                fd = fc;
                c = right - ratio * (right - left);
                fc = self.compute_f(c)?;
            } else {
                left = c;
                c = d;
                fc = fd;
                d = left + ratio * (right - left);
                fd = self.compute_f(d)?;
            }
        }
        Ok(best)
    }

    fn conserved_energy(&self, r: f64) -> Result<f64, RaytracerError> {
        circular_orbit::conserved_energy(self.radius, self.a, r)
    }

    fn conserved_angular_momentum(&self, r: f64) -> Result<f64, RaytracerError> {
        circular_orbit::conserved_angular_momentum(self.radius, self.a, r)
    }

    fn angular_velocity(&self, r: f64) -> f64 {
        circular_orbit::angular_velocity(self.radius, self.a, r)
    }

    fn d_l_dr(&self, r: f64) -> Result<f64, RaytracerError> {
        let h = 1e-6 * r.max(1.0);

        if r - h < self.inner_edge {
            // One-sided near the ISCO, to avoid going below it; second order like the
            // central difference used elsewhere.
            Ok((-3.0 * self.conserved_angular_momentum(r)?
                + 4.0 * self.conserved_angular_momentum(r + h)?
                - self.conserved_angular_momentum(r + 2.0 * h)?)
                / (2.0 * h))
        } else {
            Ok((self.conserved_angular_momentum(r + h)?
                - self.conserved_angular_momentum(r - h)?)
                / (2.0 * h))
        }
    }

    /// dOmega/dr of Omega = sqrt(M) / (r^(3/2) + a sqrt(M)), in closed form:
    /// -(3/2) sqrt(r) Omega^2 / sqrt(M). A central difference with h = 1e-10 stood here; at
    /// that step, rounding leaves it only about six digits.
    fn d_omega_dr(&self, r: f64) -> f64 {
        let omega = self.angular_velocity(r);
        -1.5 * r.sqrt() * omega * omega / (0.5 * self.radius).sqrt()
    }

    fn compute_f(&self, r: f64) -> Result<f64, RaytracerError> {
        let inner_edge = self.inner_edge;
        let r0 = self.radius;

        let integral = self.compute_integral(r, inner_edge)?;
        let pre_factor = self.compute_prefactor(r)?;
        let coefficient = -self.m_dot / (PI * r0 * r0);

        Ok(coefficient * pre_factor * integral)
    }

    fn compute_prefactor(&self, r: f64) -> Result<f64, RaytracerError> {
        let e = self.conserved_energy(r)?;
        let l = self.conserved_angular_momentum(r)?;
        let omega = self.angular_velocity(r);
        let root_of_det_minus_g = r;

        let denominator = root_of_det_minus_g * (e - omega * l).powi(2);
        if denominator.abs() < 1e-20 {
            error!(
                "Denominator too small in pre_factor computation at r = {}: {}",
                r, denominator
            );
            return Err(RaytracerError::DenominatorCloseToZero);
        }
        let pre_factor = self.d_omega_dr(r) / denominator;
        Ok(pre_factor)
    }

    fn compute_integral(&self, r: f64, inner_edge: f64) -> Result<f64, RaytracerError> {
        let dr = (r - inner_edge) / NUM_INTEGRATION_STEPS as f64;
        let mut integral = 0.0;
        for i in 0..NUM_INTEGRATION_STEPS {
            let r_prime = inner_edge + (i as f64 + 0.5) * dr;
            let e_prime = self.conserved_energy(r_prime)?;
            let l_prime = self.conserved_angular_momentum(r_prime)?;
            let omega_prime = self.angular_velocity(r_prime);

            integral += (e_prime - omega_prime * l_prime) * self.d_l_dr(r_prime)? * dr;
        }
        Ok(integral)
    }
}

const SIGMA_SB: f64 = 1.0; // Set to 1.0 as this will get calibrated later on anyway.

impl TemperatureComputer for KerrTemperatureComputer {
    fn innermost_radius(&self) -> Option<f64> {
        Some(self.inner_edge)
    }

    fn compute_temperature(&self, radius: f64) -> Result<f64, RaytracerError> {
        if !radius.is_finite() {
            error!("Radius {} is not finite", radius);
            return Err(RaytracerError::NonFiniteRadius);
        }

        if radius < self.inner_edge {
            error!(
                concat!(
                    "Radius {} is below the profile's inner edge {}. Disc boundaries and the ",
                    "temperature profile both use the Boyer-Lindquist-type ",
                    "radial coordinate; for Disc config, use ",
                    "an inner_radius of at least that (a={})."
                ),
                radius, self.inner_edge, self.a
            );
            return Err(RaytracerError::BelowRISCO);
        }

        // Use radial temperature profile for fast lookup with linear interpolation in s.
        let (first_r, first_t) = *self
            .radial_temperature_profile
            .first()
            .ok_or(RaytracerError::BelowRISCO)?;
        let (last_r, last_t) = *self
            .radial_temperature_profile
            .last()
            .ok_or(RaytracerError::BelowRISCO)?;

        if radius <= first_r {
            return Ok(first_t);
        }
        if radius >= last_r {
            return Ok(last_t);
        }

        let idx = match self
            .radial_temperature_profile
            .binary_search_by(|(r, _)| r.total_cmp(&radius))
        {
            Ok(i) => i,
            Err(0) => 0,
            Err(i) => i - 1,
        };

        let (r0, t0) = self.radial_temperature_profile[idx];
        let (r1, t1) = self.radial_temperature_profile[idx + 1];

        // Linear interpolation in s = sqrt(r - inner_edge), the variable the table is even in.
        let s = |r: f64| (r - self.inner_edge).max(0.0).sqrt();
        let t = (s(radius) - s(r0)) / (s(r1) - s(r0));
        let temperature = t0 + t * (t1 - t0);

        Ok(temperature)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Far-field check of the Novikov-Thorne profile at a = 0: the flux must
    /// approach F ~ (1 - sqrt(r_isco/r)) / r^3, i.e. the Shakura-Sunyaev
    /// T ~ r^(-3/4) law times the inner-boundary correction. This pins the
    /// sqrt(-g) = r factor in compute_prefactor: with the former r^2 the
    /// temperature falls as r^(-1) and the ratio below comes out a factor
    /// 2^(1/4) (~19%) too large.
    #[test]
    fn test_far_field_temperature_slope_matches_shakura_sunyaev() {
        let computer = KerrTemperatureComputer::new(2000.0, 0.0, 400.0, 0.0, 1.0).unwrap();
        let r_isco = 3.0;
        let t = |r: f64| computer.compute_temperature(r).unwrap();
        let expected = |r: f64| ((1.0 - (r_isco / r).sqrt()) / r.powi(3)).powf(0.25);

        let ratio = t(100.0) / t(200.0);
        let expected_ratio = expected(100.0) / expected(200.0);
        assert!(
            (ratio / expected_ratio - 1.0).abs() < 0.01,
            "T(100)/T(200) = {} but Shakura-Sunyaev far field expects {}",
            ratio,
            expected_ratio
        );
    }

    #[test]
    fn gr4_peak_temperature_matches_requested_temperature() {
        // radius = 2M; a = 0.998M exercises the narrow inner peak.
        for (a, outer) in [(0.998, 40.0), (0.998, 400.0), (0.0, 40.0), (-0.998, 40.0)] {
            let target: f64 = 10_000.0;
            let computer = KerrTemperatureComputer::new(target, 0.0, outer, a, 2.0).unwrap();
            // Independent uniform scan of the inner region, fine enough to resolve
            // the peak without using the production peak-search grid.
            let end = outer.min(computer.inner_edge + 20.0);
            let peak = (0..=2000)
                .map(|i| {
                    let r = computer.inner_edge + (end - computer.inner_edge) * i as f64 / 2000.0;
                    (computer.compute_f(r).unwrap() / SIGMA_SB).powf(0.25)
                })
                .fold(0.0_f64, f64::max);
            assert!(
                (peak / target - 1.0).abs() < 0.001,
                "a={a}, outer={outer}: peak={peak}, target={target}"
            );
            if outer == 40.0 {
                let lut_peak = computer
                    .radial_temperature_profile
                    .iter()
                    .map(|(_, t)| *t)
                    .fold(0.0_f64, f64::max);
                assert!(
                    (lut_peak / target - 1.0).abs() < 0.005,
                    "a={a}: LUT peak={lut_peak}"
                );
            }
        }
    }

    #[test]
    fn gr4_narrow_and_clamped_discs_keep_boundary_peak() {
        let r_isco = circular_orbit::r_isco(2.0, 0.0);
        for outer in [r_isco + 0.01, r_isco, r_isco - 1.0] {
            let computer = KerrTemperatureComputer::new(2000.0, 0.0, outer, 0.0, 2.0).unwrap();
            let &(end, _) = computer.radial_temperature_profile.last().unwrap();
            let peak = computer.compute_temperature(end).unwrap();
            assert!(
                peak.is_finite() && (peak / 2000.0 - 1.0).abs() < 0.001,
                "outer={outer}: boundary temperature={peak}"
            );
        }
    }

    /// The retrograde disc's temperature profile must start at the
    /// retrograde ISCO, not the prograde one.
    #[test]
    fn test_retrograde_profile_starts_at_retrograde_isco() {
        let computer = KerrTemperatureComputer::new(2000.0, 0.0, 15.0, -0.499, 1.0).unwrap();
        // Prograde ISCO for |a| = 0.499 is ~0.62; retrograde ~4.5. A radius
        // between the two must be rejected as below the ISCO.
        assert!(computer.compute_temperature(2.0).is_err());
        assert!(computer.compute_temperature(5.0).is_ok());
    }

    #[test]
    fn d_omega_dr_matches_a_difference_quotient() {
        for a in [0.0, 0.3, -0.45] {
            let computer = KerrTemperatureComputer::new(1.0, 0.0, 40.0, a, 1.0).unwrap();
            for r in [3.5, 6.0, 12.0, 30.0] {
                let h = 1e-5 * r;
                let numeric = (computer.angular_velocity(r + h) - computer.angular_velocity(r - h))
                    / (2.0 * h);
                let exact = computer.d_omega_dr(r);
                assert!(
                    (exact - numeric).abs() < 1e-8 * exact.abs(),
                    "a = {a}, r = {r}: {exact} vs {numeric}"
                );
            }
        }
    }

    /// Without spin the flux is the closed form of Page and Thorne that Luminet (1979) plots:
    /// F(x) proportional to [sqrt(x) - sqrt(6) + (sqrt(3)/2) ln(((sqrt(x) + sqrt(3)) (sqrt(6) -
    /// sqrt(3))) / ((sqrt(x) - sqrt(3)) (sqrt(6) + sqrt(3))))] / ((x - 3) x^(5/2)), x = r / M,
    /// with its maximum at x = 9.55.
    #[test]
    fn schwarzschild_flux_follows_the_page_thorne_closed_form() {
        let closed_form = |x: f64| {
            let (s3, s6, sx) = (3f64.sqrt(), 6f64.sqrt(), x.sqrt());
            (sx - s6 + 0.5 * s3 * (((sx + s3) * (s6 - s3)) / ((sx - s3) * (s6 + s3))).ln())
                / ((x - 3.0) * x.powf(2.5))
        };
        let peak = (0..40_000)
            .map(|i| closed_form(9.0 + 1e-4 * i as f64))
            .fold(0.0, f64::max);
        // r_s = 2, so r is in units of M; the peak temperature is 1, so T^4 is F / F_max.
        let computer = KerrTemperatureComputer::new(1.0, 0.0, 60.0, 0.0, 2.0).unwrap();
        for r in [6.5, 7.0, 8.0, 9.55, 12.0, 20.0, 40.0] {
            let flux = computer.compute_temperature(r).unwrap().powi(4);
            let expected = closed_form(r) / peak;
            assert!(
                (flux - expected).abs() < 5e-5 * expected,
                "r = {r}: {flux} vs {expected}"
            );
        }
    }

    /// At a = M (0.5 here) the profile joins on to the spins just below, and past it the disc's
    /// inner edge takes the place of an ISCO farther in. It is dark at its edge and peaks at the
    /// requested temperature.
    #[test]
    fn profile_goes_on_through_extremal_spin() {
        for (a, inner, edge) in [
            (-0.7, 1.0, circular_orbit::r_isco(1.0, -0.7)),
            (-0.5, 1.0, 4.5),
            (0.5, 3.5, 0.5),
            (0.500001, 3.5, 3.5),
            (0.55, 3.5, 3.5),
            (0.55, 0.1, circular_orbit::r_isco(1.0, 0.55)),
        ] {
            let computer = KerrTemperatureComputer::new(6000.0, inner, 12.0, a, 1.0).unwrap();
            let start = computer.innermost_radius().unwrap();
            assert!((start - edge).abs() < 2e-3, "a = {a}: starts at {start}");
            assert_eq!(computer.compute_temperature(start).unwrap(), 0.0, "a = {a}");
            assert!(computer.compute_temperature(start * 0.99).is_err());
            let peak = (1..4000)
                .map(|i| start + (12.0 - start) * (i as f64 / 4000.0).powi(3))
                .map(|r| computer.compute_temperature(r).unwrap())
                .fold(0.0, f64::max);
            assert!((peak - 6000.0).abs() < 60.0, "a = {a}: peak {peak}");
        }
        // At a = M, against the flux integral evaluated with 30 digits.
        let computer = KerrTemperatureComputer::new(6000.0, 0.5, 12.0, 0.5, 1.0).unwrap();
        for (r, expected) in [(1.5, 3006.61), (3.0, 1896.20), (8.0, 969.99)] {
            let t = computer.compute_temperature(r).unwrap();
            assert!((t / expected - 1.0).abs() < 1e-3, "r = {r}: {t} vs {expected}");
        }
    }
}
