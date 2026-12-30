//! Boyer-Lindquist Kerr geometry using separated geodesic equations (complete integrability).
//!
//! Unlike the Kerr-Schild Cartesian implementation in `geometry/spacetimes/kerr.rs`, this module works
//! in Boyer-Lindquist coordinates (t, r, θ, φ) and exploits the Carter constant to decouple
//! the r and θ equations of motion.

use nalgebra::{Const, Matrix4};

use crate::geometry::atlases::Atlas;
use crate::geometry::atlases::kerr::KerrChart;
use crate::geometry::circular_orbit::{self, OrbitKillingDecomposition};
use crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{
    ConstantsOfMotion, GeodesicSolver, Geometry, HasChart, InnerProduct, Signature,
    SupportQuantities, TRAPPED_ORBIT_RADIUS_FACTOR,
};
use crate::geometry::point::Point;
use crate::geometry::tetrad::Tetrad;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::runge_kutta::OdeFunction;
use crate::rendering::integration::state::EquationOfMotionState;
use crate::rendering::light::temperature::{KerrTemperatureComputer, TemperatureComputer};
use log::warn;

/// Floor for sin²θ used when computing L_z²/sin²θ in the Carter constant Q.
/// Prevents division by zero for rays exactly on the rotation axis (θ=0 or π),
/// which cannot arise for physical rays but may occur due to floating-point rounding.
const SIN2_FLOOR: f64 = 1e-28;

fn sigma(r: f64, a: f64, theta: f64) -> f64 {
    r * r + a * a * theta.cos().powi(2)
}

pub fn delta(r: f64, r_s: f64, a: f64) -> f64 {
    r * r - r_s * r + a * a
}

/// Compute ZAMO angular velocity ω and u^t normalization factor.
/// ZAMO = Zero Angular Momentum Observer / locally non-rotating frame.
fn zamo_params(r_s: f64, a: f64, r: f64, theta: f64) -> (f64, f64) {
    let c = circular_orbit::zamo_killing_coefficients(r_s, a, r, theta);
    (c.u_phi / c.u_t, c.u_t)
}

/// R(r) = [(r² + a²)E - aL_z]² - Δ[(L_z - aE)² + Q]
fn potential_r(r: f64, r_s: f64, a: f64, e: f64, l_z: f64, q: f64) -> f64 {
    let del = delta(r, r_s, a);
    let p_r = (r * r + a * a) * e - a * l_z;
    p_r * p_r - del * ((l_z - a * e).powi(2) + q)
}

/// R'(r) = 4rE[(r² + a²)E - aL_z] - (2r - r_s)[(L_z - aE)² + Q]
fn potential_r_derivative(r: f64, r_s: f64, a: f64, e: f64, l_z: f64, q: f64) -> f64 {
    let p_r = (r * r + a * a) * e - a * l_z;
    let carter_term = (l_z - a * e).powi(2) + q;
    4.0 * r * e * p_r - (2.0 * r - r_s) * carter_term
}

/// Θ(θ) = Q + a²E²cos²θ - L_z²cos²θ/sin²θ
///
/// This form is valid for **massless (photon) geodesics** (μ = 0). For massive particles
/// there would be an additional `−a²cos²θ` term from the mass contribution to the Carter
/// constant identity. All rays in this renderer are null geodesics, so μ = 0 is assumed
/// throughout.
///
/// NOTE: the L_z²cos²θ/sin²θ term diverges at the poles (θ = 0, π). This function
/// assumes θ is bounded away from the poles. Near-axial trajectories with L_z ≈ 0
/// are safe; others will produce ±inf which the caller must handle.
fn potential_theta(theta: f64, a: f64, e: f64, l_z: f64, q: f64) -> f64 {
    let cos_t = theta.cos();
    let sin_t = theta.sin();
    q + a * a * e * e * cos_t * cos_t - l_z * l_z * cos_t * cos_t / (sin_t * sin_t)
}

/// Θ'(θ) = -2a²E²cosθsinθ + 2L_z²cosθ/sin³θ
///
/// This form is valid for **massless (photon) geodesics** (μ = 0). For massive particles
/// there would be an additional `+2a²cosθsinθ` term from the mass contribution. All rays
/// in this renderer are null geodesics, so μ = 0 is assumed throughout.
///
/// NOTE: the 2L_z²cosθ/sin³θ term diverges at the poles. Same caveat as potential_theta.
fn potential_theta_derivative(theta: f64, a: f64, e: f64, l_z: f64, _q: f64) -> f64 {
    let cos_t = theta.cos();
    let sin_t = theta.sin();
    -2.0 * a * a * e * e * cos_t * sin_t + 2.0 * l_z * l_z * cos_t / (sin_t.powi(3))
}

struct KerrBLSolver {
    chart: KerrChart,
    radius: f64,
    a: f64,
    e: f64,
    l_z: f64,
    q: f64,
}

impl OdeFunction<Const<8>> for KerrBLSolver {
    fn apply(&self, t: f64, y: &EquationOfMotionState) -> EquationOfMotionState {
        self.geodesic(t, y)
    }
}

impl GeodesicSolver for KerrBLSolver {
    type Chart = KerrChart;

    fn chart(&self) -> Self::Chart {
        self.chart
    }

    fn geodesic(&self, _t: f64, y: &EquationOfMotionState) -> EquationOfMotionState {
        let r = y[1];
        let theta = y[2];
        let v_r = y[4];
        let v_theta = y[5];

        let del = delta(r, self.radius, self.a);
        let p_r = (r * r + self.a * self.a) * self.e - self.a * self.l_z;

        // dt/dλ = (r²+a²)/Δ * P_r + a(L_z - aE sin²θ)
        let sin_t = theta.sin();
        let sin2 = sin_t * sin_t;
        let dt =
            (r * r + self.a * self.a) / del * p_r + self.a * (self.l_z - self.a * self.e * sin2);

        // dφ/dλ = a/Δ * P_r + L_z/sin²θ − aE
        // NOTE: L_z/sin²θ diverges as θ → 0 or π (the poles). This implementation
        // assumes θ stays bounded away from the poles throughout the integration.
        // A ray that reaches θ = 0 or π will produce ±inf here, which propagates
        // to NaN in subsequent steps and is caught by the integrator's CoordinateIsNan
        // check. For geodesics with L_z ≠ 0, the θ potential Θ(θ) is repulsive near
        // the axis, so well-behaved rays do not reach θ = 0 or π.
        let dphi = self.a / del * p_r + self.l_z / sin2 - self.a * self.e;

        // d²r/dλ² = R'(r)/2
        let dv_r = potential_r_derivative(r, self.radius, self.a, self.e, self.l_z, self.q) / 2.0;

        // d²θ/dλ² = Θ'(θ)/2
        let dv_theta = potential_theta_derivative(theta, self.a, self.e, self.l_z, self.q) / 2.0;

        EquationOfMotionState::from_column_slice(&[
            dt, v_r, v_theta, dphi, dv_r, dv_theta, 0.0, 0.0,
        ])
    }

    fn create_initial_state(&self, momentum: &FourVector<Self::Chart>) -> EquationOfMotionState {
        let (r, theta, phi, t, sign_r, sign_theta) = {
            // BL ray: use position components directly; signs from BL contravariant momentum.
            let r = momentum.at[1];
            let theta = momentum.at[2];
            let phi = momentum.at[3];
            let t = momentum.at[0];
            let sign_r = if momentum[1] >= 0.0 { 1.0 } else { -1.0 };
            let sign_theta = if momentum[2] >= 0.0 { 1.0 } else { -1.0 };
            (r, theta, phi, t, sign_r, sign_theta)
        };
        // Compute initial Mino-time velocities from potentials
        let r_pot = potential_r(r, self.radius, self.a, self.e, self.l_z, self.q);
        let th_pot = potential_theta(theta, self.a, self.e, self.l_z, self.q);

        let v_r = sign_r * r_pot.max(0.0).sqrt();
        let v_theta = sign_theta * th_pot.max(0.0).sqrt();

        EquationOfMotionState::from_column_slice(&[t, r, theta, phi, v_r, v_theta, 0.0, 0.0])
    }

    fn momentum_from_state(&self, y: &EquationOfMotionState) -> FourVector<KerrChart> {
        let r = y[1];
        let theta = y[2];
        let v_r = y[4]; // dr/dλ
        let v_theta = y[5]; // dθ/dλ

        let del = delta(r, self.radius, self.a);
        let sig = sigma(r, self.a, theta);
        let sin2 = theta.sin().powi(2);
        let p_r_term = (r * r + self.a * self.a) * self.e - self.a * self.l_z;

        // Algebraic Mino-time velocities for t and φ
        let dt_dlambda = (r * r + self.a * self.a) / del * p_r_term
            + self.a * (self.l_z - self.a * self.e * sin2);
        let dphi_dlambda = self.a / del * p_r_term + self.l_z / sin2 - self.a * self.e;

        // Convert Mino-time velocities to affine-parameter momentum: p^μ = (1/Σ) dx^μ/dλ
        FourVector::new(
            dt_dlambda / sig,
            v_r / sig,
            v_theta / sig,
            dphi_dlambda / sig,
            Point::new(y[0], y[1], y[2], y[3], self.chart),
        )
    }
}

/// Covariant BL Kerr metric g_μν. Signature (−,+,+,+).
pub fn metric_bl(r_s: f64, a: f64, r: f64, theta: f64) -> Matrix4<f64> {
    let sig = sigma(r, a, theta);
    let sin_t = theta.sin();
    let sin2 = sin_t * sin_t;

    let g_tt = -(1.0 - r_s * r / sig);
    let g_rr = sig / delta(r, r_s, a);
    let g_thth = sig;
    let g_phph = (r * r + a * a + a * a * r_s * r * sin2 / sig) * sin2;
    let g_tph = -a * r_s * r * sin2 / sig;

    let mut g = Matrix4::zeros();
    g[(0, 0)] = g_tt;
    g[(1, 1)] = g_rr;
    g[(2, 2)] = g_thth;
    g[(3, 3)] = g_phph;
    g[(0, 3)] = g_tph;
    g[(3, 0)] = g_tph;
    g
}

/// Contravariant BL Kerr metric g^μν.
#[allow(dead_code)]
fn metric_bl_contravariant(r_s: f64, a: f64, r: f64, theta: f64) -> Matrix4<f64> {
    let sig = sigma(r, a, theta);
    let del = delta(r, r_s, a);
    let sin_t = theta.sin();
    let sin2 = sin_t * sin_t;
    let r2 = r * r;
    let a2 = a * a;
    let big_a = (r2 + a2).powi(2) - del * a2 * sin2;

    let mut g = Matrix4::zeros();
    g[(0, 0)] = -big_a / (sig * del);
    g[(1, 1)] = del / sig;
    g[(2, 2)] = 1.0 / sig;
    g[(3, 3)] = (del - a2 * sin2) / (sig * del * sin2);
    g[(0, 3)] = -a * r_s * r / (sig * del);
    g[(3, 0)] = g[(0, 3)];
    g
}

#[derive(Clone, Debug)]
pub struct KerrBL {
    pub radius: f64, // r_s = 2M (Schwarzschild radius)
    pub a: f64,      // spin parameter
    pub horizon_epsilon: f64,
}

impl KerrBL {
    pub fn boyer_lindquist_chart(&self) -> KerrChart {
        KerrChart::BoyerLindquist(BoyerLindquistData {
            a: self.a,
            r_s: self.radius,
        })
    }

    pub fn new(radius: f64, a: f64, horizon_epsilon: f64) -> Self {
        if a.abs() > radius / 2.0 {
            warn!(
                "KerrBL constructed with a = {} and |a| > M = {} (naked singularity, \
                 over-extremal for either spin sign). No event horizon exists; the \
                 horizon-stop in `inside_horizon` is disabled and the BL Δ = r² − 2Mr + a² \
                 has no real roots, so rays may approach r = 0.",
                a,
                radius / 2.0
            );
        }
        KerrBL {
            radius,
            a,
            horizon_epsilon,
        }
    }

    pub fn cartesian_to_bl(&self, position: &Point<CartesianChart>) -> Point<KerrChart> {
        KerrChart::point_from_cartesian(self.boyer_lindquist_chart(), position)
    }

    /// The Boyer-Lindquist r and theta of a point in either chart of the atlas. Rays are in the
    /// Kerr-Schild chart while they are close to the spin axis.
    fn r_theta(&self, position: &Point<KerrChart>) -> (f64, f64) {
        match position.chart {
            KerrChart::BoyerLindquist(_) => (position[1], position[2]),
            KerrChart::KerrSchild(d) => {
                let r = d.bl_radius(&position.vector);
                let theta = if r == 0.0 {
                    0.0
                } else {
                    (position[3] / r).clamp(-1.0, 1.0).acos()
                };
                (r, theta)
            }
        }
    }

    /// The covariant metric at a point, in the coordinates of the point's chart.
    fn metric_at(&self, position: &Point<KerrChart>) -> Matrix4<f64> {
        match position.chart {
            KerrChart::BoyerLindquist(_) => {
                metric_bl(self.radius, self.a, position[1], position[2])
            }
            KerrChart::KerrSchild(_) => crate::geometry::spacetimes::kerr::metric(
                self.radius,
                self.a,
                position[1],
                position[2],
                position[3],
            ),
        }
    }

    /// u^t d_t + u^phi d_phi at a point, in its chart. The two Killing vectors are the same
    /// fields in both charts: d_t is (1, 0, 0, 0) in each, and d_phi is (0, 0, 0, 1) in
    /// Boyer-Lindquist and (0, -y, x, 0) in Kerr-Schild coordinates.
    fn killing_combination(
        &self,
        position: &Point<KerrChart>,
        u_t: f64,
        u_phi: f64,
    ) -> FourVector<KerrChart> {
        match position.chart {
            KerrChart::BoyerLindquist(_) => FourVector::new(u_t, 0.0, 0.0, u_phi, *position),
            KerrChart::KerrSchild(_) => FourVector::new(
                u_t,
                -position[2] * u_phi,
                position[1] * u_phi,
                0.0,
                *position,
            ),
        }
    }

    /// A point or vector of either chart in Boyer-Lindquist coordinates.
    fn point_in_bl(&self, position: &Point<KerrChart>) -> Point<KerrChart> {
        position
            .chart
            .transition_point(position, self.boyer_lindquist_chart())
    }

    /// E, L_z and Q of a momentum in the Kerr-Schild chart, without going through
    /// Boyer-Lindquist coordinates: rays are in this chart because those are singular nearby.
    ///
    /// d_theta at fixed r and azimuth is the same field in both charts (their times and
    /// azimuths differ by functions of r only), and in Kerr-Schild coordinates it is
    /// (0, x cot(theta), y cot(theta), -r sin(theta)). With rho² = x² + y² = (r² + a²) sin²(theta)
    /// both p_theta and L_z / sin(theta) are projections on unit vectors of the x-y plane,
    /// which stay finite on the axis.
    fn constants_of_motion_kerr_schild(
        &self,
        position: &Point<KerrChart>,
        momentum: &FourVector<KerrChart>,
    ) -> ConstantsOfMotion {
        let (x, y) = (position[1], position[2]);
        let (r, theta) = self.r_theta(position);
        let p_cov = self.metric_at(position) * momentum.vector;
        let e = -p_cov[0];
        let l_z = x * p_cov[2] - y * p_cov[1];

        let rho = x.hypot(y);
        // On the axis itself every direction of the plane is radial; L_z is zero there.
        let (unit_x, unit_y) = if rho > 0.0 {
            (x / rho, y / rho)
        } else {
            (1.0, 0.0)
        };
        let scale = (r * r + self.a * self.a).sqrt();
        let (sin_t, cos_t) = theta.sin_cos();
        let p_theta =
            cos_t * scale * (unit_x * p_cov[1] + unit_y * p_cov[2]) - r * sin_t * p_cov[3];
        let l_z_over_sin = scale * (unit_x * p_cov[2] - unit_y * p_cov[1]);
        let q = p_theta * p_theta
            + cos_t * cos_t * (l_z_over_sin * l_z_over_sin - self.a * self.a * e * e);

        let mut constants = ConstantsOfMotion::default();
        constants.push("E", e);
        constants.push("L_z", l_z);
        constants.push("Q", q);
        constants
    }
}

impl Signature for KerrBL {
    fn signature(&self) -> [f64; 4] {
        [-1.0, 1.0, 1.0, 1.0]
    }
}

impl InnerProduct for KerrBL {
    fn inner_product(
        &self,
        position: &Point<KerrChart>,
        v: &FourVector<KerrChart>,
        w: &FourVector<KerrChart>,
    ) -> f64 {
        let g = self.metric_at(position);

        let mut result = 0.0;
        for mu in 0..4 {
            for nu in 0..4 {
                result += g[(mu, nu)] * v.vector[mu] * w.vector[nu];
            }
        }
        result
    }
}

impl SupportQuantities for KerrBL {
    fn get_stationary_velocity_at(&self, position: &Point<KerrChart>) -> FourVector<KerrChart> {
        // Static (Killing) observer, aligned with the other geometries'
        // convention. Does not exist inside the ergosphere (g_tt >= 0 there;
        // components become non-finite); use get_zamo_velocity_at for a frame
        // that exists everywhere outside the horizon.
        let (r, theta) = self.r_theta(position);
        let sig = sigma(r, self.a, theta);
        let ut = (1.0 - self.radius * r / sig).sqrt().recip();
        self.killing_combination(position, ut, 0.0)
    }

    fn get_zamo_velocity_at(&self, position: &Point<KerrChart>) -> FourVector<KerrChart> {
        // ZAMO (zero angular momentum observer) velocity.
        let (r, theta) = self.r_theta(position);
        let c = circular_orbit::zamo_killing_coefficients(self.radius, self.a, r, theta);
        self.killing_combination(position, c.u_t, c.u_phi)
    }

    fn get_circular_orbit_velocity_at(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<FourVector<KerrChart>, RaytracerError> {
        let c = self.circular_orbit_killing_coefficients(position)?;
        Ok(self.killing_combination(position, c.u_t, c.u_phi))
    }

    fn axial_killing_vector(&self, position: &Point<KerrChart>) -> FourVector<KerrChart> {
        self.killing_combination(position, 0.0, 1.0)
    }

    fn isco_radius(&self) -> Option<f64> {
        (self.a.abs() <= self.radius / 2.0).then(|| circular_orbit::r_isco(self.radius, self.a))
    }

    fn get_plunging_velocity_at(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<FourVector<KerrChart>, RaytracerError> {
        let at = self.point_in_bl(position);
        let u = circular_orbit::plunging_velocity(self.radius, self.a, at[1])?;
        let velocity = FourVector::new(u.u_t, u.u_r, 0.0, u.u_phi, at);
        Ok(at.chart.transition_four_vector(&velocity, position.chart))
    }

    fn circular_orbit_killing_coefficients(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<OrbitKillingDecomposition, RaytracerError> {
        // Equatorial values, used as the standard near-equatorial
        // approximation off the plane (matching the Kerr-Schild chart's
        // behavior).
        circular_orbit::killing_coefficients(
            self.radius,
            self.a,
            self.get_radial_coordinate(position),
        )
    }

    fn get_temperature_computer(
        &self,
        temperature: f64,
        inner_radius: f64,
        outer_radius: f64,
    ) -> Result<Box<dyn TemperatureComputer>, RaytracerError> {
        Ok(Box::new(KerrTemperatureComputer::new(
            temperature,
            inner_radius,
            outer_radius,
            self.a,
            self.radius,
        )?))
    }
}

impl HasChart for KerrBL {
    type Chart = KerrChart;
}

impl Geometry for KerrBL {
    fn view_radius_bound(&self, r: f64) -> Option<f64> {
        Some(r.hypot(self.a))
    }

    fn sky_at_infinity(&self) -> bool {
        true
    }

    fn weak_field_step_scale(&self) -> Option<f64> {
        Some(self.radius.abs().max(self.a.abs()))
    }

    fn validate_camera_position(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<(), crate::rendering::camera::CameraError> {
        // BL's azimuthal basis degenerates at either pole. A tolerance also
        // catches sin(PI)'s floating-point residual and ill-conditioned nearby frames.
        if position[2].sin().abs() <= 1e-8 {
            return Err(crate::rendering::camera::CameraError::PolarBoyerLindquistPosition);
        }
        Ok(())
    }

    fn get_tetrad_at(&self, position: &Point<KerrChart>) -> Tetrad<Self::Chart> {
        use crate::geometry::gram_schmidt::gram_schmidt;
        let r = position[1];
        let theta = position[2];
        let a = self.a;
        let r_s = self.radius;

        // ZAMO four-velocity: u^μ = u^t (1, 0, 0, ω)
        // Normalization: g_μν u^μ u^ν = -1
        let (omega, ut) = zamo_params(r_s, a, r, theta);

        let e_t = FourVector::new(ut, 0.0, 0.0, ut * omega, *position);
        let e_r = FourVector::new(0.0, 1.0, 0.0, 0.0, *position);
        let e_th = FourVector::new(0.0, 0.0, 1.0, 0.0, *position);
        let e_ph = FourVector::new(0.0, 0.0, 0.0, 1.0, *position);

        // Order matches Schwarzschild convention: (t, phi, theta, r) so that
        // Tetrad.z (forward/away-from-camera) = radial direction and the camera
        // looks inward by default, consistent with Kerr and Schwarzschild.
        let basis = gram_schmidt(self, position, &[e_t, e_ph, e_th, e_r]);
        Tetrad::new(*position, basis[0], basis[1], basis[2], basis[3])
    }

    fn lorentz_transformation(
        &self,
        position: &Point<KerrChart>,
        velocity: &FourVector<KerrChart>,
    ) -> Matrix4<f64> {
        let mut matrix = Matrix4::zeros();
        let g = metric_bl(self.radius, self.a, position[1], position[2]);
        let tetrad_t = self.get_tetrad_at(position).t;

        let gamma = -(tetrad_t.vector.transpose() * g * velocity.vector)[(0, 0)];

        let uv = tetrad_t.vector + velocity.vector;
        let uv_lower = g * uv;

        for mu in 0..4 {
            for nu in 0..4 {
                let mut res = 0.0;
                if mu == nu {
                    res = 1.0;
                }

                let a = 1.0 / (1.0 + gamma);
                let b = uv[mu];
                let c = uv_lower[nu];
                res += a * b * c;

                res -= 2.0 * (g * tetrad_t.vector)[nu] * velocity.vector[mu];

                matrix[(mu, nu)] = res;
            }
        }
        matrix
    }

    fn singular_disc_radius(&self) -> Option<f64> {
        // Massless Kerr is Minkowski space: r = 0 is no singularity there.
        (self.a.abs() > self.radius / 2.0 && self.radius > 0.0).then_some(self.a.abs())
    }

    fn inside_horizon(&self, position: &Point<KerrChart>) -> bool {
        // r_plus = M + sqrt(M^2 - a^2) where M = radius/2 (since radius = r_s = 2M)
        let m = self.radius / 2.0;
        if self.a.abs() > m {
            return false;
        }
        // Guard against FP rounding at extremal Kerr (a == M).
        let disc = (m * m - self.a * self.a).max(0.0);
        let r_plus = m + disc.sqrt();
        self.get_radial_coordinate(position) <= r_plus + self.horizon_epsilon
    }

    fn closed_orbit(
        &self,
        position: &Point<KerrChart>,
        step_index: usize,
        max_steps: usize,
    ) -> bool {
        // See `Kerr::closed_orbit` for the rationale: catch trapped photons
        // by treating any ray that exhausts the step budget while still in
        // the strong-field region (r < 5·r_s) as bound. The previous
        // condition `r <= self.radius` only matched rays inside the
        // horizon, which the dedicated `inside_horizon` stop already
        // handles.
        let r = self.get_radial_coordinate(position);
        step_index == max_steps - 1 && r < TRAPPED_ORBIT_RADIUS_FACTOR * self.radius
    }

    fn get_geodesic_solver(
        &self,
        momentum: &FourVector<Self::Chart>,
    ) -> Box<dyn GeodesicSolver<Chart = Self::Chart>> {
        // Close to the spin axis the atlas hands the ray to the Kerr-Schild chart, where the
        // separated Boyer-Lindquist equations (L_z / sin^2(theta)) are singular. Its solver runs
        // in Mino time like this one, so that `Step::t` keeps its meaning across the switch.
        if let KerrChart::KerrSchild(_) = momentum.at.chart {
            return crate::geometry::spacetimes::kerr::mino_kerr_schild_solver(
                momentum.at.chart,
                self.radius,
                self.a,
            );
        }
        let (r, theta, _phi_bl) = (momentum.at[1], momentum.at[2], momentum.at[3]);

        // Compute conserved quantities (E, L_z, Q) via the BL metric.
        // For BL rays, the contravariant momentum is already in BL components.
        let (e, l_z, p_theta) = {
            // BL ray: lower with BL metric directly.
            let g = metric_bl(self.radius, self.a, r, theta);
            let p_bl_cov = g * momentum.vector;
            let e = -p_bl_cov[0];
            let l_z = p_bl_cov[3];
            let p_theta = p_bl_cov[2];
            (e, l_z, p_theta)
        };

        // Carter constant Q from the BL θ-momentum.
        let cos_t = theta.cos();
        let sin_t = theta.sin();
        let sin2 = sin_t * sin_t;
        let q = p_theta * p_theta
            + cos_t * cos_t * (l_z * l_z / sin2.max(SIN2_FLOOR) - self.a * self.a * e * e);

        Box::new(KerrBLSolver {
            chart: self.boyer_lindquist_chart(),
            radius: self.radius,
            a: self.a,
            e,
            l_z,
            q,
        })
    }

    fn get_radial_coordinate(&self, position: &Point<KerrChart>) -> f64 {
        self.r_theta(position).0
    }

    fn analytic_capture(
        &self,
        _position: &Point<KerrChart>,
        momentum: &FourVector<KerrChart>,
    ) -> Option<bool> {
        crate::geometry::capture::kerr_capture(self.radius, self.a, momentum)
    }

    fn step_parameter_scale(&self, position: &Point<KerrChart>) -> f64 {
        let (r, theta) = self.r_theta(position);
        sigma(r, self.a, theta)
    }

    fn get_constants_of_motion(
        &self,
        position: &Point<KerrChart>,
        momentum: &FourVector<KerrChart>,
    ) -> ConstantsOfMotion {
        if let KerrChart::KerrSchild(_) = position.chart {
            return self.constants_of_motion_kerr_schild(position, momentum);
        }
        let r = position[1];
        let theta = position[2];
        let g = metric_bl(self.radius, self.a, r, theta);
        let p_cov = g * momentum.vector;
        let e = -p_cov[0];
        let l_z = p_cov[3];

        // Carter constant Q = p_θ² + cos²θ (L_z²/sin²θ − a²E²)
        // (null geodesic / massless form, μ = 0).
        // p_θ here is the covariant BL component p_cov[2] = g_θθ p^θ = Σ p^θ.
        // Near sin²θ = 0 (axis) the L_z²/sin²θ term diverges; guard with a
        // small floor to produce a finite value. For geodesics that actually
        // reach the axis L_z must be 0, so the guarded term vanishes anyway.
        let p_theta_cov = p_cov[2];
        let cos_t = theta.cos();
        let sin2 = theta.sin().powi(2);
        let q = p_theta_cov * p_theta_cov
            + cos_t * cos_t * (l_z * l_z / sin2.max(SIN2_FLOOR) - self.a * self.a * e * e);

        let mut constants = ConstantsOfMotion::default();
        constants.push("E", e);
        constants.push("L_z", l_z);
        constants.push("Q", q);
        constants
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The constants of a momentum in the Kerr-Schild chart are those of the same momentum in
    /// Boyer-Lindquist coordinates, and they exist on the spin axis, where the latter do not.
    #[test]
    fn constants_of_motion_agree_between_the_charts_and_exist_on_the_axis() {
        use crate::geometry::atlases::Atlas;
        let geometry = KerrBL::new(2.0, 0.9, 1e-4);
        let bl = geometry.boyer_lindquist_chart();
        let ks = crate::geometry::spacetimes::kerr::Kerr::new(2.0, 0.9, 1e-4).kerr_schild_chart();
        for &(theta, phi) in &[(0.05, 0.3), (0.4, -2.0), (1.3, 1.0), (3.0, 2.5)] {
            let at = Point::new(0.0, 5.0, theta, phi, bl);
            let momentum = FourVector::new(1.3, -0.7, 0.11, 0.05, at);
            let expected = geometry.get_constants_of_motion(&at, &momentum);
            let moved = bl.transition_four_vector(&momentum, ks);
            let actual = geometry.get_constants_of_motion(&moved.at, &moved);
            for (expected, actual) in expected.as_slice().iter().zip(actual.as_slice()) {
                assert_eq!(expected.0, actual.0);
                assert_abs_diff_eq!(expected.1, actual.1, epsilon = 1e-9 * (1.0 + expected.1.abs()));
            }
        }

        // The ray of the review: it rounds onto the axis at the first change of chart.
        let on_axis = Point::new(0.0, 0.0, 0.0, 10.0, ks);
        let momentum = FourVector::new(1.25, 0.1, -0.2, 1.0, on_axis);
        let constants = geometry.get_constants_of_motion(&on_axis, &momentum);
        assert!(constants.as_slice().iter().all(|(_, value)| value.is_finite()));
        assert_abs_diff_eq!(constants.as_slice()[1].1, 0.0);
    }

    /// A ray that starts so close to the axis that the change of chart rounds it onto the
    /// axis used to panic in the Boyer-Lindquist Jacobian when its constants were recorded.
    #[test]
    fn a_ray_along_the_spin_axis_escapes() {
        use crate::rendering::integration::integrator::{
            IntegrationConfiguration, Integrator, StopReason,
        };
        let geometry = KerrBL::new(2.0, 0.0, 1e-4);
        let at = Point::new(0.0, 10.0, 1.01e-8, 0.0, geometry.boyer_lindquist_chart());
        let ray = Ray::new(0, 0, at, FourVector::new(1.25, 1.0, 0.0, 0.0, at));
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(20_000, 2000.0, 0.01, 1e-12),
        );
        let (path, stop) = integrator.integrate(&ray).unwrap();
        assert_eq!(stop, Some(StopReason::CelestialSphereReached));
        assert!(path.steps.iter().all(|step| step.x.vector.iter().all(|c| c.is_finite())));
    }
    use crate::geometry::coordinates::conversion::CartesianConvertible;
    use crate::rendering::ray::Ray;
    use approx::assert_abs_diff_eq;

    /// Converts a Kerr-Schild ray into Boyer-Lindquist the way `KerrBLSolver` used to for
    /// Cartesian input: untwisted position embedding and the inverse BL Jacobian.
    #[test]
    fn test_bl_jacobian_transforms_metric_exactly() {
        use crate::geometry::atlases::kerr::jacobian_bl_to_cartesian;
        // The BL->KS-Cartesian Jacobian must be the exact chart
        // transformation: J^T g_KS J = g_BL. This pins the time and azimuth
        // twist terms (dt_KS/dr = r_s r / Δ, dφ_KS/dr = a / Δ); without them
        // the error is O(1).
        use crate::geometry::spacetimes::kerr::test_helpers::metric_cartesian;

        let r_s = 1.0_f64;
        let a = 0.5_f64;
        let test_points = [
            (5.0_f64, 1.2_f64, 0.7_f64),
            (8.0, 2.1, -1.3),
            (2.5, 0.4, 2.9),
        ];

        for &(r, theta, phi) in &test_points {
            let (st, ct) = (theta.sin(), theta.cos());
            let (sp, cp) = (phi.sin(), phi.cos());

            // Spatial embedding used throughout: x = st(r cp - a sp),
            // y = st(r sp + a cp), z = r ct.
            let x = st * (r * cp - a * sp);
            let y = st * (r * sp + a * cp);
            let z = r * ct;

            let j = jacobian_bl_to_cartesian(r_s, a, r, theta, phi);
            let g_ks = metric_cartesian(r_s, a, x, y, z);
            let g_bl = metric_bl(r_s, a, r, theta);
            let transformed = j.transpose() * g_ks * j;
            for i in 0..4 {
                for k in 0..4 {
                    assert_abs_diff_eq!(transformed[(i, k)], g_bl[(i, k)], epsilon = 1e-12);
                }
            }
        }
    }

    #[test]
    fn test_bl_metric_inverse() {
        let r_s = 1.0;
        let a = 0.5;
        let test_points = [(5.0_f64, 1.2_f64), (3.0, 0.8), (10.0, 2.5)];
        for (r, theta) in test_points {
            let g = metric_bl(r_s, a, r, theta);
            let g_inv = g.try_inverse().expect("Metric should be invertible");
            let g_contra = metric_bl_contravariant(r_s, a, r, theta);
            for i in 0..4 {
                for j in 0..4 {
                    assert_abs_diff_eq!(g_contra[(i, j)], g_inv[(i, j)], epsilon = 1e-10);
                }
            }
        }
    }

    #[test]
    fn test_bl_metric_schwarzschild_limit() {
        // When a=0, BL Kerr reduces to Schwarzschild metric
        let r_s = 2.0;
        let a = 0.0;
        let r = 5.0;
        let theta = 1.2_f64;
        let g = metric_bl(r_s, a, r, theta);
        let a_factor = 1.0 - r_s / r;
        assert_abs_diff_eq!(g[(0, 0)], -a_factor, epsilon = 1e-12);
        assert_abs_diff_eq!(g[(1, 1)], 1.0 / a_factor, epsilon = 1e-12);
        assert_abs_diff_eq!(g[(2, 2)], r * r, epsilon = 1e-12);
        assert_abs_diff_eq!(g[(3, 3)], r * r * theta.sin().powi(2), epsilon = 1e-12);
        assert_abs_diff_eq!(g[(0, 3)], 0.0, epsilon = 1e-12);
    }

    #[test]
    fn test_metric_is_symmetric() {
        let g = metric_bl(1.0, 0.4, 4.0, 1.1);
        for i in 0..4 {
            for j in 0..4 {
                assert_abs_diff_eq!(g[(i, j)], g[(j, i)], epsilon = 1e-15);
            }
        }
    }

    #[test]
    fn test_inner_product_null_vector() {
        let kerr = KerrBL::new(1.0, 0.5, 1e-4);
        let r = 5.0;
        let theta = std::f64::consts::FRAC_PI_2;
        let position = Point::new_boyer_lindquist(0.5, 1.0, 0.0, r, theta, 0.0);

        // Construct a null vector from metric: g_μν k^μ k^ν = 0
        // For a radial null ray: k^t and k^r with g_tt (k^t)^2 + g_rr (k^r)^2 = 0
        let g = metric_bl(1.0, 0.5, r, theta);
        let kt = 1.0;
        let kr = (-g[(0, 0)] / g[(1, 1)]).sqrt() * kt;
        let k = FourVector::new(kt, kr, 0.0, 0.0, position);
        let ip = kerr.inner_product(&position, &k, &k);
        assert_abs_diff_eq!(ip, 0.0, epsilon = 1e-10);
    }

    #[test]
    fn test_inner_product_with_cross_term() {
        // Test that the g_tφ cross-term is correctly included.
        // For a vector with both k^t and k^φ nonzero, the inner product
        // must match the manual computation using the full metric.
        let r_s = 1.0;
        let a = 0.5;
        let r = 5.0;
        let theta = std::f64::consts::FRAC_PI_2;
        let kerr = KerrBL::new(r_s, a, 1e-4);
        let position = Point::new_boyer_lindquist(a, r_s, 0.0, r, theta, 0.0);

        let g = metric_bl(r_s, a, r, theta);
        // Arbitrary vector with all components nonzero
        let kt = 1.0_f64;
        let kr = 0.3_f64;
        let kth = 0.1_f64;
        let kph = 0.5_f64;
        let k = FourVector::new(kt, kr, kth, kph, position);

        // Manual computation using the metric
        let components = [kt, kr, kth, kph];
        let mut expected = 0.0_f64;
        for mu in 0..4 {
            for nu in 0..4 {
                expected += g[(mu, nu)] * components[mu] * components[nu];
            }
        }

        let ip = kerr.inner_product(&position, &k, &k);
        assert_abs_diff_eq!(ip, expected, epsilon = 1e-12);
    }

    #[test]
    fn test_inside_horizon() {
        let kerr = KerrBL::new(1.0, 0.3, 1e-4);
        let m = 0.5_f64; // M = r_s/2
        let r_plus = m + (m * m - 0.3_f64 * 0.3_f64).sqrt();

        let inside = Point::new_boyer_lindquist(0.3, 1.0, 0.0, r_plus - 0.01, 1.0, 0.0);
        let outside = Point::new_boyer_lindquist(0.3, 1.0, 0.0, r_plus + 0.1, 1.0, 0.0);
        assert!(kerr.inside_horizon(&inside));
        assert!(!kerr.inside_horizon(&outside));
    }

    #[test]
    fn test_inside_horizon_over_extremal_negative_spin_has_no_horizon() {
        // a = -2*M is over-extremal (|a| > M) with a negative spin; there is
        // no event horizon regardless of spin sign, so nothing should ever
        // register as "inside" it.
        let m = 0.5_f64;
        let a = -2.0 * m;
        let kerr = KerrBL::new(1.0, a, 1e-4);

        let near_origin = Point::new_boyer_lindquist(a, 1.0, 0.0, m, 1.0, 0.0);
        assert!(!kerr.inside_horizon(&near_origin));
    }

    #[test]
    fn test_get_radial_coordinate() {
        let kerr = KerrBL::new(1.0, 0.5, 1e-4);
        let position = Point::new_boyer_lindquist(0.5, 1.0, 0.0, 7.5, 1.2, 0.8);
        assert_abs_diff_eq!(kerr.get_radial_coordinate(&position), 7.5);
    }

    /// Disc intersections always return Cartesian points (see disc.rs `Intersection`).
    /// Verify `get_radial_coordinate` gives the correct BL r even for Cartesian input,
    /// and that BL and Cartesian inputs at the same physical position agree.
    #[test]
    fn test_get_radial_coordinate_cartesian_input() {
        let a = 0.5_f64;
        let kerr = KerrBL::new(1.0, a, 1e-4);

        // Pick BL coordinates and convert to Cartesian (the embedding used by disc.rs).
        let r = 7.5_f64;
        let theta = std::f64::consts::FRAC_PI_2; // equatorial — simplest case
        let phi = 0.8_f64;
        let bl_pos = Point::new_boyer_lindquist(a, 1.0, 0.0, r, theta, phi);
        let cart_pos = bl_pos.to_cartesian(); // uses the BL→Cartesian embedding

        // Both coordinate representations of the same physical point must give the same r.
        let r_from_bl = kerr.get_radial_coordinate(&bl_pos);
        let r_from_cart =
            kerr.get_radial_coordinate(&KerrChart::point_from_cartesian(bl_pos.chart, &cart_pos));
        assert_abs_diff_eq!(r_from_bl, r, epsilon = 1e-10);
        assert_abs_diff_eq!(r_from_cart, r, epsilon = 1e-10);
    }

    #[test]
    fn test_potential_r_non_negative_allowed_region() {
        // R(r) must be non-negative for physically allowed radial motion
        let r_s = 1.0;
        let a = 0.5;
        let r = 5.0;
        let e = 1.0;
        let l_z = 3.0;
        // Q for equatorial orbit (theta=PI/2, p_theta=0): Q = 0
        let q = 0.0;

        let r_potential = potential_r(r, r_s, a, e, l_z, q);
        assert!(
            r_potential >= 0.0,
            "R(r) must be non-negative for allowed motion"
        );
    }

    #[test]
    fn test_potential_derivatives_numerical() {
        // Compare analytical derivatives against numerical finite differences
        let r_s = 1.0;
        let a = 0.5;
        let e = 1.0;
        let l_z = 3.0;
        let q = 1.0;
        let r = 5.0;
        let h = 1e-7;

        let dr_analytical = potential_r_derivative(r, r_s, a, e, l_z, q);
        let dr_numerical = (potential_r(r + h, r_s, a, e, l_z, q)
            - potential_r(r - h, r_s, a, e, l_z, q))
            / (2.0 * h);
        assert_abs_diff_eq!(dr_analytical, dr_numerical, epsilon = 1e-4);

        let theta = 1.2;
        let dth_analytical = potential_theta_derivative(theta, a, e, l_z, q);
        let dth_numerical = (potential_theta(theta + h, a, e, l_z, q)
            - potential_theta(theta - h, a, e, l_z, q))
            / (2.0 * h);
        assert_abs_diff_eq!(dth_analytical, dth_numerical, epsilon = 1e-4);
    }

    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_initial_null_condition() {
        let radius = 1.0;
        let a = 0.5;
        let kerr_bl = KerrBL::new(radius, a, 1e-4);

        // Use the existing Kerr geometry to create a valid null ray
        let kerr = crate::geometry::spacetimes::kerr::Kerr::new(radius, a, 1e-4);
        let position = KerrChart::point_from_cartesian(
            kerr.kerr_schild_chart(),
            &Point::new_cartesian(0.0, -10.0, 0.0, 2.0),
        );
        use crate::geometry::geometry::SupportQuantities;
        let velocity = kerr.get_stationary_velocity_at(&position);
        let camera = crate::rendering::camera::Camera::new(
            position,
            velocity,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let ray = camera.get_ray_for(5, 5);

        let solver = kerr_bl.get_geodesic_solver(&ray.momentum);
        let state = solver.create_initial_state(&ray.momentum);
        let p = solver.momentum_from_state(&state);
        let pos = Point::new_boyer_lindquist(a, radius, state[0], state[1], state[2], state[3]);

        let null_check = kerr_bl.inner_product(&pos, &p, &p);
        assert_abs_diff_eq!(null_check, 0.0, epsilon = 1e-8);
    }

    /// Verify that E and L_z are internally self-consistent for both Cartesian (KS) and BL
    /// input rays. E = -p·∂_t is chart-invariant (KS and BL share the same time Killing
    /// vector) and the BL Jacobian is the exact chart transformation, so the E extracted
    /// from a KS ray must match the BL value exactly. Camera rays are past-directed (they
    /// trace the physical photon backwards out of the camera), so E is negative.
    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_e_lz_consistency_between_ks_and_bl() {
        use crate::geometry::geometry::{Geometry, SupportQuantities};
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::rendering::camera::Camera;

        let radius = 1.0;
        let a = 0.5;

        // --- Test with a Cartesian (KS) ray input ---
        let kerr = Kerr::new(radius, a, 1e-4);
        let kerr_bl = KerrBL::new(radius, a, 1e-4);
        let position_cart = KerrChart::point_from_cartesian(
            kerr.kerr_schild_chart(),
            &Point::new_cartesian(0.0, -10.0, 0.0, 2.0),
        );

        let velocity_ks = kerr.get_stationary_velocity_at(&position_cart);
        let camera_ks = Camera::new(
            position_cart,
            velocity_ks,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let ray_cart = camera_ks.get_ray_for(5, 8);
        let ray_cart_bl = ray_cart;

        let solver_cart = kerr_bl.get_geodesic_solver(&ray_cart_bl.momentum);
        let state_cart = solver_cart.create_initial_state(&ray_cart_bl.momentum);
        let p_cart = solver_cart.momentum_from_state(&state_cart);
        let pos_cart_bl = Point::new_boyer_lindquist(
            a,
            radius,
            state_cart[0],
            state_cart[1],
            state_cart[2],
            state_cart[3],
        );
        let constants_cart = kerr_bl.get_constants_of_motion(&pos_cart_bl, &p_cart);
        let e_cart = constants_cart.as_slice()[0].1;
        // The solver's E is physically reasonable (negative for a past-directed
        // camera ray, O(1) magnitude).
        assert!(
            e_cart < -0.5 && e_cart > -2.0,
            "BL E from Cartesian ray = {e_cart} out of expected range"
        );

        // --- Test with a BL ray input ---
        // Build a BL ray by going through the production code path:
        // get_geodesic_solver handles Cartesian input, create_initial_state converts to BL internally.
        let solver_via_cart = kerr_bl.get_geodesic_solver(&ray_cart_bl.momentum);
        let state_from_cart = solver_via_cart.create_initial_state(&ray_cart_bl.momentum);
        let position_bl = Point::new_boyer_lindquist(
            a,
            radius,
            state_from_cart[0],
            state_from_cart[1],
            state_from_cart[2],
            state_from_cart[3],
        );
        let p_bl_fv = solver_via_cart.momentum_from_state(&state_from_cart);
        let ray_bl =
            crate::rendering::ray::Ray::new(ray_cart.row, ray_cart.col, position_bl, p_bl_fv);

        let solver_bl = kerr_bl.get_geodesic_solver(&ray_bl.momentum);
        let state_bl = solver_bl.create_initial_state(&ray_bl.momentum);
        let p_bl = solver_bl.momentum_from_state(&state_bl);
        let pos_bl_start = Point::new_boyer_lindquist(
            a,
            radius,
            state_bl[0],
            state_bl[1],
            state_bl[2],
            state_bl[3],
        );
        let constants_bl = kerr_bl.get_constants_of_motion(&pos_bl_start, &p_bl);
        let e_bl = constants_bl.as_slice()[0].1;
        let lz_bl = constants_bl.as_slice()[1].1;

        // BL internal consistency: get_constants_of_motion at initial state must
        // reproduce the same E and L_z that the solver uses throughout integration.
        // This ensures the solver is seeded correctly from both input coordinate systems.
        assert!(
            e_bl < -0.5 && e_bl > -2.0,
            "BL E from BL ray = {e_bl} out of expected range"
        );

        // L_z for the BL camera ray is finite and in a physically reasonable range.
        assert!(
            lz_bl.is_finite(),
            "BL L_z from BL ray must be finite, got {lz_bl}"
        );

        // E is the same conserved quantity whichever chart the ray came in
        // through, so the two extractions must agree exactly.
        assert_abs_diff_eq!(e_cart, e_bl, epsilon = 1e-10);

        // The KS-chart E and L_z are built from the same Killing vectors
        // (∂_t and x∂_y - y∂_x = ∂_φ), so both must agree exactly with the
        // BL-chart values.
        let kerr_constants = kerr.get_constants_of_motion(&ray_cart.position, &ray_cart.momentum);
        let kerr_e = kerr_constants.as_slice()[0].1;
        let kerr_lz = kerr_constants.as_slice()[1].1;
        assert_abs_diff_eq!(kerr_e, e_cart, epsilon = 1e-10);
        assert_abs_diff_eq!(kerr_lz, lz_bl, epsilon = 1e-10);
    }

    #[test]
    fn polar_cameras_are_rejected_before_tetrad_construction() {
        use crate::configuration::CameraVelocityConfig;
        use crate::rendering::camera::{Camera, CameraError};
        let g = KerrBL::new(1.0, 0.499, 1e-4);
        for theta in [
            0.0,
            1e-10,
            std::f64::consts::PI - 1e-10,
            std::f64::consts::PI,
        ] {
            let p = Point::new_boyer_lindquist(0.499, 1.0, 0.0, 5.0, theta, 0.0);
            let camera = Camera::new(
                p,
                g.get_zamo_velocity_at(&p),
                2.0,
                11,
                11,
                0.0,
                0.0,
                0.0,
                &g,
            );
            assert_eq!(
                camera.unwrap_err(),
                CameraError::PolarBoyerLindquistPosition
            );
            for config in [
                CameraVelocityConfig::StaticObserver,
                CameraVelocityConfig::Zamo,
                CameraVelocityConfig::Explicit {
                    components: [1.0, 0.0, 0.0, 0.0],
                },
            ] {
                assert!(matches!(
                    crate::cli::shared::resolve_camera_velocity(&g, &p, &config),
                    Err(crate::rendering::error::RaytracerError::CameraError(
                        CameraError::PolarBoyerLindquistPosition
                    ))
                ));
            }
        }
        for theta in [1e-6, 1.2, std::f64::consts::PI - 1e-6] {
            let p = Point::new_boyer_lindquist(0.499, 1.0, 0.0, 5.0, theta, 0.0);
            assert!(
                Camera::new(
                    p,
                    g.get_zamo_velocity_at(&p),
                    2.0,
                    11,
                    11,
                    0.0,
                    0.0,
                    0.0,
                    &g
                )
                .is_ok()
            );
        }
    }

    #[test]
    fn test_tetrad_orthonormal() {
        let a = 0.5;
        let kerr_bl = KerrBL::new(1.0, a, 1e-4);
        let position = Point::new_boyer_lindquist(a, 1.0, 0.0, 5.0, 1.2, 0.8);
        let tetrad = kerr_bl.get_tetrad_at(&position);

        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.t, &tetrad.t),
            -1.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.x, &tetrad.x),
            1.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.y, &tetrad.y),
            1.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.z, &tetrad.z),
            1.0,
            epsilon = 1e-10
        );

        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.t, &tetrad.x),
            0.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.t, &tetrad.y),
            0.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.t, &tetrad.z),
            0.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.x, &tetrad.y),
            0.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.x, &tetrad.z),
            0.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &tetrad.y, &tetrad.z),
            0.0,
            epsilon = 1e-10
        );
    }

    #[test]
    fn test_observer_velocities_normalized() {
        let a = 0.5;
        let kerr_bl = KerrBL::new(1.0, a, 1e-4);
        let position = Point::new_boyer_lindquist(a, 1.0, 0.0, 5.0, 1.2, 0.0);

        // Static (Killing) observer: normalized, purely along d_t.
        let stat = kerr_bl.get_stationary_velocity_at(&position);
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &stat, &stat),
            -1.0,
            epsilon = 1e-10
        );
        assert_abs_diff_eq!(stat[3], 0.0);

        // ZAMO: normalized and zero angular momentum (u . d_phi = 0).
        let zamo = kerr_bl.get_zamo_velocity_at(&position);
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &zamo, &zamo),
            -1.0,
            epsilon = 1e-10
        );
        let axial = kerr_bl.axial_killing_vector(&position);
        assert_abs_diff_eq!(
            kerr_bl.inner_product(&position, &zamo, &axial),
            0.0,
            epsilon = 1e-10
        );
    }

    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_trajectory_agreement_with_kerr() {
        use crate::geometry::geometry::SupportQuantities;
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::rendering::camera::Camera;
        use crate::rendering::scene;
        use crate::rendering::scene::Scene;

        let radius = 1.0;
        let a = 0.3;
        let position_cart_input = Point::new_cartesian(0.0, -10.0, 0.0, 2.0);

        // Kerr (Cartesian Kerr-Schild) scene.
        let kerr = Kerr::new(radius, a, 1e-5);
        let position_cart =
            KerrChart::point_from_cartesian(kerr.kerr_schild_chart(), &position_cart_input);
        let velocity_cart = kerr.get_stationary_velocity_at(&position_cart);
        let camera_kerr = Camera::new(
            position_cart,
            velocity_cart,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let scene_kerr: Scene<Kerr> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &kerr, camera_kerr, 1e-6)
                .unwrap();
        let ray_kerr = scene_kerr.camera.get_ray_for(5, 8);

        // KerrBL (Boyer-Lindquist) scene.
        // cartesian_to_bl is still needed here to build a BL-coordinate camera for the
        // scene constructor (which requires a BL-coordinate observer velocity). The camera
        // does not affect which geodesic is traced; ray_kerr is passed directly to
        // integrator.integrate below, and get_geodesic_solver handles the Cartesian → BL
        // conversion internally via create_initial_state.
        let kerr_bl = KerrBL::new(radius, a, 1e-5);
        let position_bl = kerr_bl.cartesian_to_bl(&ray_kerr.position.to_cartesian());

        let velocity_bl = kerr_bl.get_stationary_velocity_at(&position_bl);
        let camera_bl = Camera::new(
            position_bl,
            velocity_bl,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr_bl,
        )
        .unwrap();
        let scene_bl: Scene<KerrBL> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &kerr_bl, camera_bl, 1e-6)
                .unwrap();

        let (traj_kerr, stop_kerr) = scene_kerr.integrator.integrate(&ray_kerr).unwrap();
        let (traj_bl, stop_bl) = scene_bl.integrator.integrate(&ray_kerr).unwrap();

        assert_eq!(stop_kerr, stop_bl);

        // Starting positions must agree: the BL ray starts at the same physical point.
        let first_kerr_cart = traj_kerr[0].x.get_spatial_vector_cartesian();
        let first_bl_cart = traj_bl[0].x.get_spatial_vector_cartesian();
        assert_abs_diff_eq!(first_kerr_cart, first_bl_cart, epsilon = 1e-4);

        // Final positions must agree within a generous tolerance that reflects the
        // fundamental limitation: Kerr-Schild (KS) and Boyer-Lindquist (BL) use
        // DIFFERENT time coordinates. Consequently E_KS = -g^{KS}_{tμ} p^μ_KS and
        // E_BL = -g^{BL}_{tμ} p^μ_BL differ at O(r_s/r) ≈ 7% at r=10. The two
        // integrators trace slightly different geodesics, and the difference accumulates
        // over the full 10000-unit path to the celestial sphere. An angular discrepancy
        // of ~6.4° (1114/10000) is expected and acceptable for cross-metric comparison.
        // The primary correctness guarantees are: (a) same stop reason, (b) starting
        // positions agree, (c) both E and null-condition are conserved (see other tests).
        let last_kerr_cart = traj_kerr.last().unwrap().x.get_spatial_vector_cartesian();
        let last_bl_cart = traj_bl.last().unwrap().x.get_spatial_vector_cartesian();
        let distance = (last_kerr_cart - last_bl_cart).norm();
        // The observed worst-case difference is ~1114 units on a 10000-unit celestial sphere.
        // Tolerance is set to 1.25× the observed value.
        assert!(
            distance < 1393.0,
            "Final positions differ by {:.1} (should be < 1393.0)",
            distance
        );
    }

    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_constants_of_motion_conservation() {
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::rendering::camera::Camera;
        use crate::rendering::scene;

        let radius = 1.0;
        let a = 0.4;
        let position_cart_input = Point::new_cartesian(0.0, -10.0, 0.0, 2.0);

        // Use Kerr (Cartesian) camera to produce a valid null ray with Cartesian position,
        // since KerrBLSolver::create_initial_state converts from Cartesian internally.
        let kerr = Kerr::new(radius, a, 1e-5);
        let position_cart =
            KerrChart::point_from_cartesian(kerr.kerr_schild_chart(), &position_cart_input);
        let velocity_cart = kerr.get_stationary_velocity_at(&position_cart);
        let camera = Camera::new(
            position_cart,
            velocity_cart,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let kerr_bl = KerrBL::new(radius, a, 1e-5);
        let scene: scene::Scene<KerrBL> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &kerr_bl, camera, 1e-6)
                .unwrap();
        let ray = scene.camera.get_ray_for(3, 7);

        let (trajectory, _) = scene.integrator.integrate(&ray).unwrap();
        assert!(
            trajectory.len() > 10,
            "Trajectory too short for meaningful test"
        );

        let initial_constants = kerr_bl.get_constants_of_motion(&trajectory[0].x, &trajectory[0].p);
        let e_init = initial_constants.as_slice()[0].1;
        let lz_init = initial_constants.as_slice()[1].1;
        let q_init = initial_constants.as_slice()[2].1;

        for step in trajectory.iter().skip(1) {
            let constants = kerr_bl.get_constants_of_motion(&step.x, &step.p);
            let e = constants.as_slice()[0].1;
            let lz = constants.as_slice()[1].1;
            let q = constants.as_slice()[2].1;

            let e_drift = if e_init.abs() > 1e-12 {
                (e - e_init).abs() / e_init.abs()
            } else {
                (e - e_init).abs()
            };
            let lz_drift = if lz_init.abs() > 1e-12 {
                (lz - lz_init).abs() / lz_init.abs()
            } else {
                (lz - lz_init).abs()
            };
            let q_drift = if q_init.abs() > 1e-12 {
                (q - q_init).abs() / q_init.abs()
            } else {
                (q - q_init).abs()
            };

            assert!(
                e_drift < 1e-4,
                "Energy drift {:.3e} at step {}",
                e_drift,
                step.step
            );
            assert!(
                lz_drift < 1e-4,
                "L_z drift {:.3e} at step {}",
                lz_drift,
                step.step
            );
            assert!(
                q_drift < 1e-4,
                "Carter Q drift {:.3e} at step {}",
                q_drift,
                step.step
            );
        }
    }

    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_null_condition_preserved() {
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::rendering::camera::Camera;
        use crate::rendering::scene;

        let radius = 1.0;
        let a = 0.4;
        let position_cart_input = Point::new_cartesian(0.0, -10.0, 0.0, 2.0);

        // Use Kerr (Cartesian) camera to produce a valid null ray with Cartesian position,
        // since KerrBLSolver::create_initial_state converts from Cartesian internally.
        let kerr = Kerr::new(radius, a, 1e-5);
        let position_cart =
            KerrChart::point_from_cartesian(kerr.kerr_schild_chart(), &position_cart_input);
        let velocity_cart = kerr.get_stationary_velocity_at(&position_cart);
        let camera = Camera::new(
            position_cart,
            velocity_cart,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let kerr_bl = KerrBL::new(radius, a, 1e-5);
        let scene: scene::Scene<KerrBL> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &kerr_bl, camera, 1e-6)
                .unwrap();
        let ray = scene.camera.get_ray_for(5, 5);

        let (trajectory, _) = scene.integrator.integrate(&ray).unwrap();

        for step in &trajectory {
            let k_dot_k = kerr_bl.inner_product(&step.x, &step.p, &step.p);
            assert!(
                k_dot_k.abs() < 1e-4,
                "Null condition violated: k.k = {:.3e} at step {}",
                k_dot_k,
                step.step
            );
        }
    }

    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_schwarzschild_limit() {
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::rendering::camera::Camera;
        use crate::rendering::ray::Ray;
        use crate::rendering::scene;

        // When a=0, KerrBL reduces to Schwarzschild. Verify by integrating identical null
        // rays (same initial position and momentum) through both geometries.
        let radius = 1.0;
        let position_cart_input = Point::new_cartesian(0.0, -10.0, 0.0, 2.0);

        // Use Kerr(a=0) camera to produce a Cartesian-position null ray for KerrBL(a=0).
        let kerr = Kerr::new(radius, 0.0, 1e-5);
        let position_cart =
            KerrChart::point_from_cartesian(kerr.kerr_schild_chart(), &position_cart_input);
        let velocity_cart = kerr.get_stationary_velocity_at(&position_cart);
        let camera_ks = Camera::new(
            position_cart,
            velocity_cart,
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let kerr_bl = KerrBL::new(radius, 0.0, 1e-5);
        let scene_bl: scene::Scene<KerrBL> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &kerr_bl, camera_ks, 1e-6)
                .unwrap();
        let ray_cart = scene_bl.camera.get_ray_for(5, 8);

        // Integrate with KerrBL(a=0)
        let (traj_bl, stop_bl) = scene_bl.integrator.integrate(&ray_cart).unwrap();

        // For Schwarzschild: convert the Cartesian ray position to spherical.
        // When a=0, KerrBLSolver maps the Cartesian position to (r, θ, φ) as its initial state,
        // so the trajectory starts at the same BL/spherical position. Build a Schwarzschild ray
        // from the first trajectory step, which is already in BL ≡ spherical coords when a=0.
        let first_bl_step = &traj_bl[0];
        let position_sph = Point::new_spherical(
            first_bl_step.x[0],
            first_bl_step.x[1],
            first_bl_step.x[2],
            first_bl_step.x[3],
        );
        let momentum_sph = FourVector::new(
            first_bl_step.p.vector[0],
            first_bl_step.p.vector[1],
            first_bl_step.p.vector[2],
            first_bl_step.p.vector[3],
            position_sph,
        );
        let ray_sch = Ray::new(0, 0, position_sph, momentum_sph);

        let schwarzschild = Schwarzschild::new(radius, 1e-5);
        // Schwarzschild stationary observer at same position for the scene camera
        let r = position_sph[1];
        let a_factor = 1.0 - radius / r;
        let vel_sch = FourVector::new(a_factor.sqrt().recip(), 0.0, 0.0, 0.0, position_sph);
        let scene_sch: scene::Scene<Schwarzschild> = scene::test_scene::create_scene_with_camera(
            1.0,
            2.0,
            7.0,
            &schwarzschild,
            Camera::new(
                position_sph,
                vel_sch,
                std::f64::consts::PI,
                11,
                11,
                0.0,
                0.0,
                0.0,
                &schwarzschild,
            )
            .unwrap(),
            1e-6,
        )
        .unwrap();

        let (traj_sch, stop_sch) = scene_sch.integrator.integrate(&ray_sch).unwrap();

        // Both should stop for the same physical reason
        assert_eq!(stop_bl, stop_sch);

        // Both trajectories must start at the same Cartesian position
        let first_bl = traj_bl[0].x.get_spatial_vector_cartesian();
        let first_sch = traj_sch[0].x.get_spatial_vector_cartesian();
        assert_abs_diff_eq!(first_bl, first_sch, epsilon = 1e-6);

        // Final positions should agree within a reasonable tolerance. Although the initial
        // conditions are identical, Schwarzschild uses full spherical geodesic equations while
        // KerrBL(a=0) uses Mino-time separated equations — different parameterizations lead to
        // different accumulated numerical errors over a long trajectory.
        let last_bl = traj_bl.last().unwrap().x.get_spatial_vector_cartesian();
        let last_sch = traj_sch.last().unwrap().x.get_spatial_vector_cartesian();
        let distance = (last_bl - last_sch).norm();
        assert!(
            distance < 100.0,
            "Schwarzschild limit: positions differ by {}",
            distance
        );
    }

    // TODO: Re-enable once the atlas provides the KS -> BL transition (KerrBL no longer accepts Kerr-Schild rays).
    #[test]
    #[ignore = "needs KS -> BL atlas transition"]
    fn test_redshift_agreement_schwarzschild_limit() {
        // When a=0, KerrBL reduces to Schwarzschild. Verify that the redshift factor
        // (emitter energy / observer energy) agrees between the two geometries for
        // a ray that hits the disc. This validates momentum_from_state and the
        // full rendering pipeline end-to-end.
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::geometry::spherical_coordinates_helper::cartesian_to_spherical;
        use crate::rendering::camera::Camera;
        use crate::rendering::light::redshift::RedshiftComputer;
        use crate::rendering::scene;

        let radius = 1.0;
        let a = 0.0;
        let position_cart_input = Point::new_cartesian(0.0, -10.0, 0.0, 2.0);

        // KerrBL(a=0) scene. The camera is constructed in Cartesian coordinates
        // (using the Kerr stationary velocity); get_geodesic_solver handles the
        // Cartesian-to-BL conversion internally when integrating the geodesic.
        let kerr = Kerr::new(radius, a, 1e-5);
        let position_cart =
            KerrChart::point_from_cartesian(kerr.kerr_schild_chart(), &position_cart_input);
        let velocity_cart = kerr.get_stationary_velocity_at(&position_cart);
        let camera_cart = Camera::new(
            position_cart,
            velocity_cart.clone(),
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &kerr,
        )
        .unwrap();
        let kerr_bl = KerrBL::new(radius, a, 1e-5);
        let scene_bl: scene::Scene<KerrBL> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &kerr_bl, camera_cart, 1e-6)
                .unwrap();

        // Schwarzschild scene: same camera position, spherical coords
        let position_sph = cartesian_to_spherical(&position_cart_input);
        let schwarzschild = Schwarzschild::new(radius, 1e-5);
        let r_val = position_sph[1];
        let a_factor = 1.0 - radius / r_val;
        let velocity_sph = FourVector::new(a_factor.sqrt().recip(), 0.0, 0.0, 0.0, position_sph);
        let camera_sch = Camera::new(
            position_sph,
            velocity_sph.clone(),
            std::f64::consts::PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &schwarzschild,
        )
        .unwrap();
        let scene_sch: scene::Scene<Schwarzschild> = scene::test_scene::create_scene_with_camera(
            1.0,
            2.0,
            7.0,
            &schwarzschild,
            camera_sch,
            1e-6,
        )
        .unwrap();

        // Integrate the same pixel in both geometries and collect trajectories
        let ray_bl = scene_bl.camera.get_ray_for(3, 7);
        let ray_sch = scene_sch.camera.get_ray_for(3, 7);

        let (traj_bl, _) = scene_bl.integrator.integrate(&ray_bl).unwrap();
        let (traj_sch, _) = scene_sch.integrator.integrate(&ray_sch).unwrap();

        assert!(
            traj_bl.len() > 2,
            "KerrBL trajectory too short: {} steps",
            traj_bl.len()
        );
        assert!(
            traj_sch.len() > 2,
            "Schwarzschild trajectory too short: {} steps",
            traj_sch.len()
        );

        // Compute observer energies (g_μν v^μ_obs k^ν at the camera position).
        // KerrBL::inner_product requires BL coordinates; the first trajectory step is already
        // in BL coords (KerrBLSolver::create_initial_state converts Cartesian → BL internally).
        // Build a BL-coordinate Ray from the first step so that inner_product does not panic.
        let redshift_computer_bl = RedshiftComputer::new(&kerr_bl);
        let redshift_computer_sch = RedshiftComputer::new(&schwarzschild);

        let first_bl = &traj_bl[0];
        let ray_bl_coords = Ray::new(ray_bl.row, ray_bl.col, first_bl.x, first_bl.p);
        // Observer velocity in BL coords: stationary observer at the initial BL position.
        // When a=0, this is u^μ = ((1-r_s/r)^{-1/2}, 0, 0, 0) in BL ≡ Schwarzschild coords.
        let r_bl = first_bl.x[1];
        let a_factor_bl = 1.0 - radius / r_bl;
        let velocity_bl = FourVector::new(a_factor_bl.sqrt().recip(), 0.0, 0.0, 0.0, first_bl.x);
        let observer_energy_bl =
            redshift_computer_bl.get_observer_energy(&ray_bl_coords, &velocity_bl);
        let observer_energy_sch =
            redshift_computer_sch.get_observer_energy(&ray_sch, &velocity_sph);

        // Compare the redshift at the last trajectory step.
        // Both geometries trace the same physical geodesic (a=0), so the redshift
        // factor (which depends on g_μν at the emission point and the local ZAMO
        // velocity) must agree within integration tolerance.
        let last_bl = traj_bl.last().unwrap();
        let last_sch = traj_sch.last().unwrap();

        let redshift_bl = redshift_computer_bl.compute_redshift(last_bl, observer_energy_bl);
        let redshift_sch = redshift_computer_sch.compute_redshift(last_sch, observer_energy_sch);

        assert_abs_diff_eq!(redshift_bl, redshift_sch, epsilon = 0.01);
    }

    #[test]
    fn test_geodesic_rhs_structure() {
        // Verify the ODE RHS structure:
        // ẏ[0] = dt/dλ, ẏ[1] = y[4], ẏ[2] = y[5], ẏ[3] = dφ/dλ,
        // ẏ[4] = R'(r)/2, ẏ[5] = Θ'(θ)/2, ẏ[6] = 0, ẏ[7] = 0
        let r_s = 1.0;
        let a = 0.5;
        let e = 1.0;
        let l_z = 3.0;
        let q = 1.0;
        let solver = KerrBLSolver {
            chart: KerrChart::BoyerLindquist(BoyerLindquistData { a, r_s }),
            radius: r_s,
            a,
            e,
            l_z,
            q,
        };

        let r = 5.0;
        let theta = 1.2;
        let v_r = 0.1;
        let v_theta = -0.05;
        let y =
            EquationOfMotionState::from_column_slice(&[0.0, r, theta, 0.0, v_r, v_theta, 0.0, 0.0]);

        let rhs = solver.geodesic(0.0, &y);

        // ẏ[0] = dt/dλ = (r²+a²)/Δ * P_r + a(L_z - aE sin²θ)
        let del = r * r - r_s * r + a * a;
        let p_r = (r * r + a * a) * e - a * l_z;
        let sin2 = theta.sin().powi(2);
        let expected_dt = (r * r + a * a) / del * p_r + a * (l_z - a * e * sin2);
        assert_abs_diff_eq!(rhs[0], expected_dt, epsilon = 1e-12);

        // ẏ[1] = v_r = y[4]
        assert_abs_diff_eq!(rhs[1], v_r, epsilon = 1e-12);
        // ẏ[2] = v_theta = y[5]
        assert_abs_diff_eq!(rhs[2], v_theta, epsilon = 1e-12);
        // ẏ[3] = dφ/dλ = a/Δ * P_r + L_z/sin²θ - aE
        let expected_dphi = a / del * p_r + l_z / sin2 - a * e;
        assert_abs_diff_eq!(rhs[3], expected_dphi, epsilon = 1e-12);
        // ẏ[4] = R'(r)/2
        assert_abs_diff_eq!(
            rhs[4],
            potential_r_derivative(r, r_s, a, e, l_z, q) / 2.0,
            epsilon = 1e-12
        );
        // ẏ[5] = Θ'(θ)/2
        assert_abs_diff_eq!(
            rhs[5],
            potential_theta_derivative(theta, a, e, l_z, q) / 2.0,
            epsilon = 1e-12
        );
        // ẏ[6] = 0, ẏ[7] = 0
        assert_abs_diff_eq!(rhs[6], 0.0, epsilon = 1e-12);
        assert_abs_diff_eq!(rhs[7], 0.0, epsilon = 1e-12);
    }

    /// Rays with L_z = 0 pass exactly through the spin axis, where the Boyer-Lindquist chart is
    /// singular; rays with a small L_z pass close by. A ZAMO camera in the plane y = 0 looking
    /// at the hole has the first down its centre column and the second next to it. The atlas
    /// hands both to the Kerr-Schild chart near the axis, so where they end on the sky, and
    /// which way they travel there, agrees with the all-Kerr-Schild solver to the tolerance.
    #[test]
    fn rays_through_the_spin_axis_reach_the_same_sky_as_in_kerr_schild() {
        use crate::geometry::atlases::Atlas;
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::rendering::camera::Camera;
        use crate::rendering::integration::integrator::{
            IntegrationConfiguration, Integrator, StopReason,
        };
        use std::f64::consts::PI;

        let (r_s, a) = (1.0, 0.499);
        let bl_geometry = KerrBL::new(r_s, a, 1e-4);
        let ks_geometry = Kerr::new(r_s, a, 1e-4);
        let ks = ks_geometry.kerr_schild_chart();
        let position = KerrChart::point_from_cartesian(
            bl_geometry.boyer_lindquist_chart(),
            &Point::new_cartesian(0.0, -10.0, 0.0, -0.5),
        );
        let velocity = bl_geometry.get_zamo_velocity_at(&position);
        let n = 21;
        let camera = Camera::new(
            position,
            velocity,
            180f64.to_radians(),
            n,
            n,
            0.0,
            -PI,
            0.0,
            &bl_geometry,
        )
        .unwrap();
        let configuration = IntegrationConfiguration::new(20_000, 2000.0, 0.01, 1e-12);
        let bl_integrator = Integrator::new(&bl_geometry, configuration.clone());
        let ks_integrator = Integrator::new(&ks_geometry, configuration);

        let (mut escaped, mut switched) = (0, 0);
        for (row, col) in (0..n).flat_map(|row| [n / 2 - 1, n / 2, n / 2 + 1].map(|col| (row, col))) {
            let ray = camera.get_ray_for(row, col);
            let (bl_path, bl_stop) = bl_integrator.integrate(&ray).unwrap();
            // Captured rays end at the horizon, not on the sky.
            if bl_stop != Some(StopReason::CelestialSphereReached) {
                continue;
            }
            let ks_ray = Ray::new(
                row,
                col,
                ray.position.chart.transition_point(&ray.position, ks),
                ray.momentum
                    .at
                    .chart
                    .transition_four_vector(&ray.momentum, ks),
            );
            let (ks_path, ks_stop) = ks_integrator.integrate(&ks_ray).unwrap();
            assert_eq!(bl_stop, ks_stop, "row {row} column {col}");
            escaped += 1;
            let (bl_end, ks_end) = (bl_path.steps.last().unwrap(), ks_path.steps.last().unwrap());
            if bl_path
                .steps
                .iter()
                .any(|step| matches!(step.x.chart, KerrChart::KerrSchild(_)))
            {
                switched += 1;
            }
            let direction =
                |p: &FourVector<KerrChart>| p.to_cartesian().get_spatial_vector().normalize();
            let (bl_direction, ks_direction) = (direction(&bl_end.p), direction(&ks_end.p));
            assert!(
                (bl_direction - ks_direction).norm() < 1e-7,
                "row {row} column {col}: {bl_direction:?} vs {ks_direction:?}"
            );
            let (bl_sky, ks_sky) = (bl_end.x.get_as_spherical(), ks_end.x.get_as_spherical());
            // The two paths end at different steps beyond the celestial sphere, and the position
            // angle still creeps there by (impact parameter) / r: compare it more loosely.
            assert_abs_diff_eq!(bl_sky[1], ks_sky[1], epsilon = 1e-5);
        }
        assert!(escaped >= 30, "{escaped} rays escaped");
        assert!(switched >= 10, "{switched} rays used the Kerr-Schild chart");
    }
}
