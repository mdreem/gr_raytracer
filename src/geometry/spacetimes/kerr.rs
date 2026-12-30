use crate::geometry::atlases::kerr::KerrChart;
use crate::geometry::circular_orbit::{self, OrbitKillingDecomposition};
use crate::geometry::coordinates::kerr_schild::KerrSchildData;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{
    GeodesicSolver, Geometry, HasChart, InnerProduct, Signature, SupportQuantities,
    TRAPPED_ORBIT_RADIUS_FACTOR,
};
use crate::geometry::gram_schmidt::gram_schmidt;
use crate::geometry::point::Point;
use crate::geometry::tetrad::Tetrad;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::runge_kutta::OdeFunction;
use crate::rendering::integration::state::EquationOfMotionState;
use crate::rendering::light::temperature::{KerrTemperatureComputer, TemperatureComputer};
use log::{debug, trace, warn};
use nalgebra::{Const, Matrix4, OVector, Vector3, Vector4};

#[derive(Clone, Debug)]
pub struct Kerr {
    pub radius: f64,
    pub a: f64,
    pub horizon_epsilon: f64,
}

struct KerrSolver {
    chart: KerrChart,
    radius: f64,
    a: f64,
}

fn compute_r_sqr(a: f64, x: f64, y: f64, z: f64) -> f64 {
    let rho_sqr = x * x + y * y + z * z;
    0.5 * (rho_sqr - a * a + ((rho_sqr - a * a) * (rho_sqr - a * a) + 4.0 * a * a * z * z).sqrt())
}

fn k_covector(a: f64, x: f64, y: f64, z: f64) -> Vector4<f64> {
    let r_sqr = compute_r_sqr(a, x, y, z);
    let r = r_sqr.sqrt();

    let k_0 = 1.0;
    let k_x = (r * x + a * y) / (r_sqr + a * a);
    let k_y = (r * y - a * x) / (r_sqr + a * a);
    let k_z = z / r;

    Vector4::new(k_0, k_x, k_y, k_z)
}

// Ignore negative r for now.
pub(crate) fn metric(radius: f64, a: f64, x: f64, y: f64, z: f64) -> Matrix4<f64> {
    let r_sqr = compute_r_sqr(a, x, y, z);
    let r = r_sqr.sqrt();
    let f = (r * r * r * radius) / (r * r * r * r + a * a * z * z);

    let k = k_covector(a, x, y, z);
    let k_0 = k[0];
    let k_x = k[1];
    let k_y = k[2];
    let k_z = k[3];

    let mut metric = Matrix4::zeros();
    metric[(0, 0)] = k_0 * k_0 * f - 1.0;
    metric[(0, 1)] = k_0 * k_x * f;
    metric[(0, 2)] = k_0 * k_y * f;
    metric[(0, 3)] = k_0 * k_z * f;

    metric[(1, 0)] = metric[(0, 1)];
    metric[(1, 1)] = k_x * k_x * f + 1.0;
    metric[(1, 2)] = k_x * k_y * f;
    metric[(1, 3)] = k_x * k_z * f;

    metric[(2, 0)] = metric[(0, 2)];
    metric[(2, 1)] = metric[(1, 2)];
    metric[(2, 2)] = k_y * k_y * f + 1.0;
    metric[(2, 3)] = k_y * k_z * f;

    metric[(3, 0)] = metric[(0, 3)];
    metric[(3, 1)] = metric[(1, 3)];
    metric[(3, 2)] = metric[(2, 3)];
    metric[(3, 3)] = k_z * k_z * f + 1.0;

    trace!("metric: {:?}", metric);

    metric
}

// For Kerr-Schild form g_{mu nu} = eta_{mu nu} + f k_mu k_nu, the inverse is
// g^{mu nu} = eta^{mu nu} - f k^mu k^nu.
fn metric_contravariant(radius: f64, a: f64, x: f64, y: f64, z: f64) -> Matrix4<f64> {
    let r_sqr = compute_r_sqr(a, x, y, z);
    let r = r_sqr.sqrt();
    let f = (r * r * r * radius) / (r * r * r * r + a * a * z * z);

    let k_cov = k_covector(a, x, y, z);
    // Raise with eta^{mu nu} = diag(-1, 1, 1, 1).
    let k_contravariant = [-k_cov[0], k_cov[1], k_cov[2], k_cov[3]];

    let mut metric = Matrix4::zeros();
    metric[(0, 0)] = -1.0;
    metric[(1, 1)] = 1.0;
    metric[(2, 2)] = 1.0;
    metric[(3, 3)] = 1.0;

    for i in 0..4 {
        for j in 0..4 {
            metric[(i, j)] -= f * k_contravariant[i] * k_contravariant[j];
        }
    }

    metric
}

#[cfg(test)]
pub mod test_helpers {
    /// Exposes the Kerr-Schild Cartesian metric for cross-chart tests.
    pub fn metric_cartesian(radius: f64, a: f64, x: f64, y: f64, z: f64) -> nalgebra::Matrix4<f64> {
        super::metric(radius, a, x, y, z)
    }
}

impl Kerr {
    pub fn kerr_schild_chart(&self) -> KerrChart {
        KerrChart::KerrSchild(KerrSchildData {
            a: self.a,
            r_s: self.radius,
        })
    }

    pub fn new(radius: f64, a: f64, horizon_epsilon: f64) -> Self {
        if a.abs() > radius / 2.0 {
            warn!(
                "Kerr constructed with a = {} and |a| > M = {} (naked singularity, \
                 over-extremal for either spin sign). No event horizon exists; the \
                 horizon-stop in `inside_horizon` is disabled and rays may spiral \
                 arbitrarily close to r = 0.",
                a,
                radius / 2.0
            );
        }
        Kerr {
            radius,
            a,
            horizon_epsilon,
        }
    }
}

impl OdeFunction<Const<8>> for KerrSolver {
    // TODO: maybe just have geodesic being used in solver. This doesn't need to be that generic here.
    fn apply(&self, t: f64, y: &OVector<f64, Const<8>>) -> OVector<f64, Const<8>> {
        self.geodesic(t, y)
    }
}

/// Exact -dH/dx^i for H = 1/2 g^{mu nu} p_mu p_nu in Kerr-Schild coordinates: the rate of
/// change of the covariant momentum (p_x, p_y, p_z) along a geodesic.
///
/// With g^{mu nu} = eta^{mu nu} - f k^mu k^nu the Hamiltonian is
/// H = 1/2 eta^{mu nu} p_mu p_nu - 1/2 f (k.p)^2, k.p = k^mu p_mu = -p_t + k_x p_x + k_y p_y + k_z p_z,
/// so -dH/dx^i = 1/2 (d_i f) (k.p)^2 + f (k.p) (d_i k_j) p_j. Both f and k depend on position
/// through the Boyer-Lindquist radius r(x, y, z), the root of r^4 - (rho^2 - a^2) r^2 - a^2 z^2 = 0,
/// whose gradient follows by implicit differentiation.
///
/// This replaces central differences of the metric, whose noise of about 1e-10 sat above the
/// integrator's default tolerance and showed as a drift of L_z.
fn momentum_rate(radius: f64, a: f64, x: f64, y: f64, z: f64, p: &Vector4<f64>) -> [f64; 3] {
    let r_sqr = compute_r_sqr(a, x, y, z);
    let r = r_sqr.sqrt();
    let a_sqr = a * a;
    // D = r^4 + a^2 z^2 and S = r^2 + a^2.
    let d = r_sqr * r_sqr + a_sqr * z * z;
    let s = r_sqr + a_sqr;

    let f = radius * r * r_sqr / d;
    let k_x = (r * x + a * y) / s;
    let k_y = (r * y - a * x) / s;
    let k_z = z / r;
    let k_dot_p = -p[0] + k_x * p[1] + k_y * p[2] + k_z * p[3];

    // Gradient of r.
    let grad_r = [r * r_sqr * x / d, r * r_sqr * y / d, r * s * z / d];
    // f = radius r^3 / D as a function of (r, z).
    let df_dr = radius * r_sqr * (3.0 * a_sqr * z * z - r_sqr * r_sqr) / (d * d);
    let df_dz = -2.0 * radius * r * r_sqr * a_sqr * z / (d * d);
    // k_j p_j as a function of (r, x, y, z): its partial derivatives at fixed r, and by r.
    let dkp_dr = ((x - 2.0 * r * k_x) * p[1] + (y - 2.0 * r * k_y) * p[2]) / s - z / r_sqr * p[3];
    let dkp_explicit = [
        (r * p[1] - a * p[2]) / s,
        (a * p[1] + r * p[2]) / s,
        p[3] / r,
    ];

    let mut rate = [0.0; 3];
    for i in 0..3 {
        let df = df_dr * grad_r[i] + if i == 2 { df_dz } else { 0.0 };
        let dkp = dkp_dr * grad_r[i] + dkp_explicit[i];
        rate[i] = 0.5 * df * k_dot_p * k_dot_p + f * k_dot_p * dkp;
    }
    rate
}

/// The Kerr-Schild solver run in Mino time instead of the affine parameter, for a geometry
/// whose other chart integrates in Mino time (`KerrBL`): `Step::t` then means the same on both
/// sides of a chart switch. With d(affine) = Sigma d(Mino) every derivative is the affine one
/// times Sigma = r^2 + a^2 cos^2(theta); the state itself (position and covariant momentum) is
/// the same.
struct MinoKerrSchildSolver(KerrSolver);

/// Sigma = r^2 + a^2 cos^2(theta) at a point in Kerr-Schild coordinates, where cos(theta) = z / r.
pub(crate) fn sigma_kerr_schild(a: f64, x: f64, y: f64, z: f64) -> f64 {
    let r_sqr = compute_r_sqr(a, x, y, z);
    r_sqr + a * a * z * z / r_sqr
}

/// A solver for the Kerr-Schild `chart` that integrates in Mino time.
pub(crate) fn mino_kerr_schild_solver(
    chart: KerrChart,
    radius: f64,
    a: f64,
) -> Box<dyn GeodesicSolver<Chart = KerrChart>> {
    Box::new(MinoKerrSchildSolver(KerrSolver { chart, radius, a }))
}

impl OdeFunction<Const<8>> for MinoKerrSchildSolver {
    fn apply(&self, t: f64, y: &OVector<f64, Const<8>>) -> OVector<f64, Const<8>> {
        self.geodesic(t, y)
    }
}

impl GeodesicSolver for MinoKerrSchildSolver {
    type Chart = KerrChart;

    fn chart(&self) -> Self::Chart {
        self.0.chart
    }

    fn geodesic(&self, t: f64, y: &EquationOfMotionState) -> EquationOfMotionState {
        sigma_kerr_schild(self.0.a, y[1], y[2], y[3]) * self.0.geodesic(t, y)
    }

    fn create_initial_state(&self, momentum: &FourVector<Self::Chart>) -> EquationOfMotionState {
        self.0.create_initial_state(momentum)
    }

    fn momentum_from_state(&self, y: &EquationOfMotionState) -> FourVector<KerrChart> {
        self.0.momentum_from_state(y)
    }
}

impl GeodesicSolver for KerrSolver {
    type Chart = KerrChart;

    fn chart(&self) -> Self::Chart {
        self.chart
    }

    /// Hamiltonian geodesics
    /// H(x, p) = 0.5 * g^{\mu\nu} p_\mu p_\nu
    /// d x^\mu / d\lambda = \partial H / \partial p_\mu = g^{\mu\nu} p_\nu
    /// d p_\mu / d\lambda = - \partial H / \partial x^\mu = -0.5 * \partial g^{\alpha\beta} / \partial x^\mu * p_\alpha p_\beta
    ///
    /// See https://arxiv.org/abs/1801.02378 for this formulation.
    fn geodesic(&self, _: f64, y_state: &EquationOfMotionState) -> EquationOfMotionState {
        let _t = y_state[0];
        let x = y_state[1];
        let y = y_state[2];
        let z = y_state[3];

        let p_t = y_state[4];
        let p_x = y_state[5];
        let p_y = y_state[6];
        let p_z = y_state[7];

        trace!("y_state = {:?}", y_state);

        let p = Vector4::new(p_t, p_x, p_y, p_z);

        let contravariant_metric = metric_contravariant(self.radius, self.a, x, y, z);
        trace!("contravariant_metric = {:?}", contravariant_metric);

        debug_assert!(!p_t.is_nan());

        // Compute dot{x}^\mu.
        let xdot = contravariant_metric * p;
        let dt = xdot[0];
        let dx = xdot[1];
        let dy = xdot[2];
        let dz = xdot[3];

        // Compute accelerations. p_t is conserved: the metric does not depend on t.
        let a_t = 0.0;
        let [a_x, a_y, a_z] = momentum_rate(self.radius, self.a, x, y, z, &p);

        EquationOfMotionState::from_column_slice(&[dt, dx, dy, dz, a_t, a_x, a_y, a_z])
    }

    fn create_initial_state(&self, momentum: &FourVector<Self::Chart>) -> EquationOfMotionState {
        let (x, y, z) = (momentum.at[1], momentum.at[2], momentum.at[3]);
        let covariant_metric = metric(self.radius, self.a, x, y, z);
        trace!("covariant_metric = {:?}", covariant_metric);

        let momentum_covariant = covariant_metric * momentum.vector;

        EquationOfMotionState::from_column_slice(&[
            momentum.at[0],
            momentum.at[1],
            momentum.at[2],
            momentum.at[3],
            momentum_covariant[0],
            momentum_covariant[1],
            momentum_covariant[2],
            momentum_covariant[3],
        ])
    }

    fn momentum_from_state(&self, y: &EquationOfMotionState) -> FourVector<KerrChart> {
        let contravariant_metric = metric_contravariant(self.radius, self.a, y[1], y[2], y[3]);
        let covariant = Vector4::new(y[4], y[5], y[6], y[7]);
        let contravariant = contravariant_metric * covariant;

        FourVector::new(
            contravariant[0],
            contravariant[1],
            contravariant[2],
            contravariant[3],
            Point::new(y[0], y[1], y[2], y[3], self.chart),
        )
    }
}

impl InnerProduct for Kerr {
    fn inner_product(
        &self,
        position: &Point<KerrChart>,
        v: &FourVector<KerrChart>,
        w: &FourVector<KerrChart>,
    ) -> f64 {
        assert_eq!(v.at.chart, w.at.chart);
        let metric = metric(self.radius, self.a, position[1], position[2], position[3]);
        (v.vector.transpose() * metric * w.vector).x
    }
}

impl Signature for Kerr {
    fn signature(&self) -> [f64; 4] {
        [-1.0, 1.0, 1.0, 1.0]
    }
}

impl HasChart for Kerr {
    type Chart = KerrChart;
}

impl Geometry for Kerr {
    fn view_radius_bound(&self, r: f64) -> Option<f64> {
        Some(r.hypot(self.a))
    }

    fn sky_at_infinity(&self) -> bool {
        true
    }

    fn weak_field_step_scale(&self) -> Option<f64> {
        Some(self.radius.abs().max(self.a.abs()))
    }

    fn get_tetrad_at(&self, position: &Point<KerrChart>) -> Tetrad<KerrChart> {
        let x = position[1];
        let y = position[2];
        let z = position[3];

        let r_sqr = compute_r_sqr(self.a, x, y, z);
        let r = r_sqr.sqrt();
        let f = (r * r * r * self.radius) / (r * r * r * r + self.a * self.a * z * z);

        let k = k_covector(self.a, x, y, z);
        let k_x = k[1];
        let k_y = k[2];
        let k_z = k[3];

        let alpha = 1.0 / (1.0 + f).sqrt();
        let bfac = f / (1.0 + f);
        let beta = Vector3::new(bfac * k_x, bfac * k_y, bfac * k_z);

        debug!("alpha = {:?}, beta = {:?}", alpha, beta);
        let e_t = FourVector::new(
            1.0 / alpha,
            -beta[0] / alpha,
            -beta[1] / alpha,
            -beta[2] / alpha,
            *position,
        );
        let e_1 = FourVector::new(0.0, 1.0, 0.0, 0.0, *position);
        let e_2 = FourVector::new(0.0, 0.0, 1.0, 0.0, *position);
        let e_3 = FourVector::new(0.0, 0.0, 0.0, 1.0, *position);

        let basis = gram_schmidt(self, position, &[e_t, e_1, e_2, e_3]);

        debug!("{:?}", basis);

        Tetrad::new(*position, basis[0], basis[1], basis[2], basis[3])
    }

    fn lorentz_transformation(
        &self,
        position: &Point<KerrChart>,
        velocity: &FourVector<KerrChart>,
    ) -> Matrix4<f64> {
        debug!(
            "Lorentz transformation at position {:?} with velocity {:?}",
            position, velocity
        );
        let mut matrix = Matrix4::zeros();
        let metric = metric(self.radius, self.a, position[1], position[2], position[3]);
        debug!("metric: {:?}", metric);
        let tetrad_t = self.get_tetrad_at(position).t;

        let gamma = -(tetrad_t.vector.transpose() * metric * velocity.vector)[(0, 0)];
        debug!("gamma: {}", gamma);

        debug!(
            "scalar prod tetrad_t: {:?}",
            self.inner_product(position, &tetrad_t, &tetrad_t)
        );
        debug!(
            "scalar prod velocity: {:?}",
            self.inner_product(position, velocity, velocity)
        );

        let uv = tetrad_t.vector + velocity.vector;
        let uv_lower = metric * uv;

        debug!("uv = {:?}", uv);
        debug!("uv_lower = {:?}", uv_lower);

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

                res -= 2.0 * (metric * tetrad_t.vector)[nu] * velocity.vector[mu];

                matrix[(mu, nu)] = res;
            }
        }
        debug!("lorentz transformation = {:?}", matrix);
        matrix
    }

    /// This geometry integrates in Kerr-Schild coordinates only, by choice: they are regular
    /// on the spin axis and through the horizon, so there is no place where the atlas' other
    /// chart would do better. `KerrBL` is the geometry that switches between the two.
    fn integration_chart(&self, _position: &Point<KerrChart>) -> KerrChart {
        self.kerr_schild_chart()
    }

    fn singular_disc_radius(&self) -> Option<f64> {
        // Massless Kerr is Minkowski space: r = 0 is no singularity there.
        (self.a.abs() > self.radius / 2.0 && self.radius > 0.0).then_some(self.a.abs())
    }

    fn inside_horizon(&self, position: &Point<KerrChart>) -> bool {
        let (x, y, z) = (position[1], position[2], position[3]);
        if self.a.abs() > self.radius / 2.0 {
            // Without mass the metric function vanishes: the geometry is
            // Minkowski and r = 0 is a coordinate artefact, not a singularity.
            if self.radius <= 0.0 {
                return false;
            }
            // No horizon, but the metric is still singular at r = 0, so rays
            // need stopping before they reach it.
            let r = compute_r_sqr(self.a, x, y, z).sqrt();
            return r <= self.horizon_epsilon;
        }
        let r = compute_r_sqr(self.a, x, y, z).sqrt();
        // Guard against FP rounding at extremal Kerr (a == M) producing a
        // negative argument; mathematically the discriminant is >= 0 here.
        let m = 0.5 * self.radius;
        let disc = (m * m - self.a * self.a).max(0.0);
        let rp = m + disc.sqrt();
        r <= rp + self.horizon_epsilon
    }

    fn ray_reached_horizon(
        &self,
        position: &Point<KerrChart>,
        momentum: &FourVector<KerrChart>,
        started_inside_horizon: bool,
    ) -> bool {
        if !started_inside_horizon || self.radius <= 0.0 || self.a.abs() > 0.5 * self.radius {
            return self.inside_horizon(position);
        }

        // Named margins for stopping interior rays cleanly before coordinate
        // blowup at the past (anti-)horizon r -> r_+^- or inner horizon / r = 0.
        const PAST_HORIZON_MARGIN_FACTOR: f64 = 10.0;
        const SINGULARITY_STOP_FRACTION: f64 = 1e-3;
        const HORIZON_GENERATOR_EPS: f64 = 1e-12;

        let (x, y, z) = (position[1], position[2], position[3]);
        let r = compute_r_sqr(self.a, x, y, z).sqrt();
        let m = 0.5 * self.radius;
        let disc_sqrt = (m * m - self.a * self.a).max(0.0).sqrt();
        let r_plus = m + disc_sqrt;
        let r_minus = (m - disc_sqrt).max(0.0);

        let inner_stop = r_minus
            + self
                .horizon_epsilon
                .max(SINGULARITY_STOP_FRACTION * self.radius);
        if r <= inner_stop {
            return true;
        }
        if r > r_plus + self.horizon_epsilon {
            return false;
        }
        if !momentum.vector.iter().all(|v| v.is_finite()) {
            return true;
        }

        // Sign of dr/dλ along the traced ray; a ray that crossed r_+ outward,
        // turned around outside, and falls back inward hits the past horizon.
        let dr_sign = r * r * (x * momentum[1] + y * momentum[2] + z * momentum[3])
            + self.a * self.a * z * momentum[3];
        if dr_sign <= 0.0 {
            return true;
        }

        // Horizon Killing generator χ = ∂_t + Ω_H ∂_φ. A past-directed ray
        // inside r_+ can cross the future event horizon outward into r > r_+
        // only when χ·p_past = p_t + Ω_H p_φ > 0. Rays with χ·p_past <= 0
        // asymptotically pile up against the past (anti-)horizon r -> r_+^-
        // with diverging covariant p_r and belong to the black-hole shadow.
        let p_cov = metric(self.radius, self.a, x, y, z) * momentum.vector;
        let p_phi = -y * p_cov[1] + x * p_cov[2];
        let omega_h = self.a / (r_plus * r_plus + self.a * self.a);
        let chi_dot_p = p_cov[0] + omega_h * p_phi;
        let chi_eps = HORIZON_GENERATOR_EPS * momentum.vector.amax();
        if chi_dot_p <= chi_eps {
            let past_horizon_margin = (self.horizon_epsilon * PAST_HORIZON_MARGIN_FACTOR)
                .max(SINGULARITY_STOP_FRACTION * self.radius);
            if r >= r_plus - past_horizon_margin {
                return true;
            }
        }
        false
    }

    fn closed_orbit(
        &self,
        position: &Point<KerrChart>,
        step_index: usize,
        max_steps: usize,
    ) -> bool {
        // The ray ran out of step budget without escaping or being absorbed.
        // If it's still in the strong-field region (within ~5·r_s of the
        // origin), classify it as trapped so the renderer paints it dark
        // rather than as the celestial-sphere fallback colour. Outside that
        // distance the ray is plausibly escaping and we leave the rendering
        // path unchanged (`None` stop reason). The earlier condition
        // `r <= self.radius` only fired inside the horizon, which the
        // dedicated horizon stop already catches.
        let r = self.get_radial_coordinate(position);
        step_index == max_steps - 1 && r < TRAPPED_ORBIT_RADIUS_FACTOR * self.radius
    }

    fn get_geodesic_solver(
        &self,
        _momentum: &FourVector<Self::Chart>,
    ) -> Box<dyn GeodesicSolver<Chart = Self::Chart>> {
        Box::new(KerrSolver {
            chart: self.kerr_schild_chart(),
            radius: self.radius,
            a: self.a,
        })
    }

    fn get_radial_coordinate(&self, position: &Point<KerrChart>) -> f64 {
        let rho_sqr = compute_r_sqr(self.a, position[1], position[2], position[3]);
        rho_sqr.sqrt()
    }

    fn analytic_capture(
        &self,
        _position: &Point<KerrChart>,
        momentum: &FourVector<KerrChart>,
    ) -> Option<bool> {
        crate::geometry::capture::kerr_capture(self.radius, self.a, momentum)
    }

    fn get_constants_of_motion(
        &self,
        position: &Point<KerrChart>,
        momentum: &FourVector<KerrChart>,
    ) -> crate::geometry::geometry::ConstantsOfMotion {
        let mut constants = crate::geometry::geometry::ConstantsOfMotion::default();

        let (x, y, z) = (position[1], position[2], position[3]);

        // covariant momentum p_mu = g_{mu nu} p^nu
        let covariant_metric = metric(self.radius, self.a, x, y, z);
        let p_cov = covariant_metric * momentum.vector;

        // E = - p_mu dt^mu = - p_t
        let e = -p_cov[0];
        constants.push("E", e);

        // L_z is associated with rotation around z axis
        // d/dphi in Cartesian coords: x d/dy - y d/dx
        // L_z = p_mu (dphi)^mu = p_x (-y) + p_y (x)
        let l_z = -y * p_cov[1] + x * p_cov[2];
        constants.push("L_z", l_z);

        constants
    }
}

impl SupportQuantities for Kerr {
    fn get_stationary_velocity_at(&self, position: &Point<KerrChart>) -> FourVector<KerrChart> {
        let (x, y, z) = (position[1], position[2], position[3]);
        let r_sqr = compute_r_sqr(self.a, x, y, z);
        let r = r_sqr.sqrt();
        let f = (r * r * r * self.radius) / (r * r * r * r + self.a * self.a * z * z);
        FourVector::new((1.0 - f).sqrt().recip(), 0.0, 0.0, 0.0, *position)
    }

    fn get_zamo_velocity_at(&self, position: &Point<KerrChart>) -> FourVector<KerrChart> {
        let (x, y, z) = (position[1], position[2], position[3]);
        let r = compute_r_sqr(self.a, x, y, z).sqrt();
        let theta = if r == 0.0 {
            0.0
        } else {
            (z / r).clamp(-1.0, 1.0).acos()
        };
        let c = circular_orbit::zamo_killing_coefficients(self.radius, self.a, r, theta);
        c.u_t * FourVector::new(1.0, 0.0, 0.0, 0.0, *position)
            + c.u_phi * self.axial_killing_vector(position)
    }

    // See https://arxiv.org/abs/1104.5499.
    // This is only valid for circular orbits in the equatorial plane, but should be a good
    // approximation for near-circular orbits not too close to the black hole.
    fn get_circular_orbit_velocity_at(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<FourVector<KerrChart>, RaytracerError> {
        let c = self.circular_orbit_killing_coefficients(position)?;
        Ok(c.u_t * FourVector::new(1.0, 0.0, 0.0, 0.0, *position)
            + c.u_phi * self.axial_killing_vector(position))
    }

    fn axial_killing_vector(&self, position: &Point<KerrChart>) -> FourVector<KerrChart> {
        // d_phi = x d_y - y d_x in the Kerr-Schild Cartesian chart.
        FourVector::new(0.0, -position[2], position[1], 0.0, *position)
    }

    fn isco_radius(&self) -> Option<f64> {
        (self.a.abs() <= self.radius / 2.0).then(|| circular_orbit::r_isco(self.radius, self.a))
    }

    fn get_plunging_velocity_at(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<FourVector<KerrChart>, RaytracerError> {
        use crate::geometry::atlases::Atlas;
        use crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData;
        // Assembled in Boyer-Lindquist components and carried over by the atlas; the
        // divergence of the components at the horizon cancels in Kerr-Schild coordinates.
        let bl = KerrChart::BoyerLindquist(BoyerLindquistData {
            a: self.a,
            r_s: self.radius,
        });
        let at = position.chart.transition_point(position, bl);
        let u = circular_orbit::plunging_velocity(self.radius, self.a, at[1])?;
        let velocity = FourVector::new(u.u_t, u.u_r, 0.0, u.u_phi, at);
        Ok(bl.transition_four_vector(&velocity, position.chart))
    }

    fn circular_orbit_killing_coefficients(
        &self,
        position: &Point<KerrChart>,
    ) -> Result<OrbitKillingDecomposition, RaytracerError> {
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

#[cfg(test)]
mod tests {
    use super::{metric, metric_contravariant};
    use crate::geometry::atlases::kerr::KerrChart;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::geometry::{Geometry, InnerProduct, SupportQuantities};
    use crate::geometry::point::Point;
    use crate::geometry::spacetimes::kerr::Kerr;
    use crate::rendering::camera::Camera;
    use crate::rendering::camera::debug::save_rays_to_file;
    use crate::rendering::scene;
    use crate::rendering::scene::Scene;
    use approx::assert_abs_diff_eq;
    use nalgebra::Vector4;
    use std::f64::consts::PI;

    fn ks(geometry: &Kerr, t: f64, x: f64, y: f64, z: f64) -> Point<KerrChart> {
        Point::new_from_vector(Vector4::new(t, x, y, z), geometry.kerr_schild_chart())
    }

    #[test]
    fn test_metric_contravariant_matches_inverse() {
        let radius = 1.0;
        let a = 0.5;
        let points = [(3.0, -4.0, 1.5), (-7.5, 2.0, 0.3), (10.0, 1.0, -2.5)];

        for (x, y, z) in points {
            let g_cov = metric(radius, a, x, y, z);
            let g_inv = g_cov.try_inverse().expect("Metric should be invertible");
            let g_contra = metric_contravariant(radius, a, x, y, z);

            for i in 0..4 {
                for j in 0..4 {
                    assert_abs_diff_eq!(g_contra[(i, j)], g_inv[(i, j)], epsilon = 1e-10);
                }
            }
        }
    }

    #[test]
    fn test_inside_horizon_over_extremal_negative_spin_has_no_horizon() {
        // a = -2*M is over-extremal (|a| > M) with a negative spin: no event
        // horizon exists for either spin sign, so ordinary points outside the
        // singularity must not register as "inside".
        let radius = 1.0;
        let m = radius / 2.0;
        let a = -2.0 * m;
        let geometry = Kerr::new(radius, a, 1e-4);

        for rho in [m * 0.5, 1.0, 5.0, 50.0] {
            let point = ks(&geometry, 0.0, 0.0, 0.0, rho);
            assert!(
                !geometry.inside_horizon(&point),
                "z = {rho} should be outside"
            );
        }
    }

    #[test]
    fn test_massless_kerr_stops_nothing() {
        // radius = 0 with spin is the flat-space control scene: no mass, so no
        // singularity, and the r = 0 disc must not swallow rays.
        let geometry = Kerr::new(0.0, 0.55, 1e-4);

        let on_the_disc = ks(&geometry, 0.0, 0.3, 0.0, 0.0);
        assert!(!geometry.inside_horizon(&on_the_disc));
        let at_the_origin = ks(&geometry, 0.0, 0.0, 0.0, 0.0);
        assert!(!geometry.inside_horizon(&at_the_origin));
    }

    #[test]
    fn test_over_extremal_stops_rays_at_the_singularity() {
        // Without a horizon the only thing to stop a ray is r = 0 itself,
        // where the metric is singular. In these spheroidal coordinates that
        // is the whole equatorial disc rho <= |a|, not just the ring.
        let radius = 1.0;
        let a = -2.0 * (radius / 2.0);
        let geometry = Kerr::new(radius, a, 1e-4);

        let on_the_disc = ks(&geometry, 0.0, 0.5 * a.abs(), 0.0, 0.0);
        assert!(geometry.inside_horizon(&on_the_disc));

        // Off the disc, at the same distance from the axis, r > 0 and the ray
        // carries on.
        let off_the_disc = ks(&geometry, 0.0, 0.5 * a.abs(), 0.0, 1.0);
        assert!(!geometry.inside_horizon(&off_the_disc));
    }

    #[test]
    fn test_tetrad_orthonormal() {
        let geometry = Kerr::new(2.0, NO_ANGULAR_MOMENTUM, 1e-4);
        let position = ks(&geometry, 2.0, 3.0, 4.0, 5.0);

        let tetrad = geometry.get_tetrad_at(&position);

        let k = tetrad.t + (-tetrad.z);
        let s = geometry.inner_product(&position, &k, &k);
        assert_abs_diff_eq!(s, 0.0);

        assert_abs_diff_eq!(
            geometry.inner_product(&position, &tetrad.t, &tetrad.t),
            -1.0
        );
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.x, &tetrad.x), 1.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.y, &tetrad.y), 1.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.z, &tetrad.z), 1.0);

        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.t, &tetrad.x), 0.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.t, &tetrad.y), 0.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.t, &tetrad.z), 0.0);

        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.x, &tetrad.y), 0.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.x, &tetrad.z), 0.0);

        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.y, &tetrad.z), 0.0);
    }

    const KERR_RADIUS_EPSILON: f64 = 1e-4;
    const NO_ANGULAR_MOMENTUM: f64 = 0.0;

    #[test]
    fn test_lorentz_transformed_tetrad_orthonormal() {
        let radius = 2.0;
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, KERR_RADIUS_EPSILON);
        let position = ks(&geometry, 2.0, 3.0, 4.0, 5.0);
        let r = geometry.get_radial_coordinate(&position);
        let a = 1.0 - radius / r;

        let velocity = FourVector::new(1.0 / a.sqrt(), 0.0, 0.0, 0.0, position);

        let original_tetrad = geometry.get_tetrad_at(&position);
        let tetrad = crate::rendering::camera::lorentz_transform_tetrad(
            &geometry,
            &original_tetrad,
            &position,
            &velocity,
        );

        let k = tetrad.t + (-tetrad.z);
        let s = geometry.inner_product(&position, &k, &k);
        assert_abs_diff_eq!(s, 0.0, epsilon = 1e-8);

        assert_abs_diff_eq!(tetrad.t.vector, velocity.vector, epsilon = 1e-6);

        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.t, &tetrad.x), 0.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.t, &tetrad.y), 0.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.t, &tetrad.z), 0.0);

        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.x, &tetrad.y), 0.0);
        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.x, &tetrad.z), 0.0);

        assert_abs_diff_eq!(geometry.inner_product(&position, &tetrad.y, &tetrad.z), 0.0);
    }

    #[ignore]
    #[test]
    fn save_camera_rays() {
        let rows = 30;
        let cols = 30;

        let radius = 2.0;
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4);
        let position = ks(&geometry, 0.0, 0.0, 0.0, -10.0);
        let velocity = FourVector::new(1.0, 0.0, 0.0, 0.0, position);
        let camera = Camera::new(
            position,
            velocity,
            PI,
            rows,
            cols,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &Kerr::new(2.0, NO_ANGULAR_MOMENTUM, 1e-4),
        )
        .unwrap();

        save_rays_to_file(rows, cols, &position, geometry, camera);
    }

    #[test]
    fn test_kerr_ray() {
        let radius = 2.0;
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4);
        let position = ks(&geometry, 2.0, 3.0, 4.0, 5.0);
        let r = geometry.get_radial_coordinate(&position);
        let a = 1.0 - radius / r;
        let velocity = FourVector::new(1.0 / a.sqrt(), 0.0, 0.0, 0.0, position);
        let camera = Camera::new(
            position,
            velocity,
            PI,
            11,
            11,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &Kerr::new(2.0, NO_ANGULAR_MOMENTUM, 1e-4),
        )
        .unwrap();

        let ray = camera.get_ray_for(1, 6);
        assert_abs_diff_eq!(
            geometry.inner_product(&position, &ray.momentum, &ray.momentum),
            0.0,
            epsilon = 1e-8
        );
    }

    fn create_camera(position: Point<KerrChart>, radius: f64) -> Camera<KerrChart> {
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4);
        let r = geometry.get_radial_coordinate(&position);
        let a = 1.0 - radius / r;
        let momentum = FourVector::new(1.0 / a.sqrt(), 0.0, 0.0, 0.0, position);
        let camera = Camera::new(
            position,
            momentum,
            PI,
            11,
            11,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4),
        )
        .unwrap();
        camera
    }

    #[test]
    fn test_ray_null_condition_momentum() {
        let radius = 2.0;
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4);
        let position = ks(&geometry, 2.0, 5.0, 0.0, 0.0);
        let camera = create_camera(position, radius);

        let m_s = geometry.inner_product(&position, &camera.velocity, &camera.velocity);
        assert_abs_diff_eq!(m_s, -1.0, epsilon = 1e-8);

        for i in 1..11 {
            let ray = camera.get_ray_for(6, i);
            let m_s = geometry.inner_product(&position, &ray.momentum, &ray.momentum);
            assert_abs_diff_eq!(m_s, 0.0, epsilon = 1e-8);
        }
        for i in 1..11 {
            let ray = camera.get_ray_for(i, 6);
            let m_s = geometry.inner_product(&position, &ray.momentum, &ray.momentum);
            assert_abs_diff_eq!(m_s, 0.0, epsilon = 1e-8);
        }
    }

    #[test]
    fn test_trajectories_equal_with_rotated_momentum() {
        let radius = 0.0;
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4);
        let position = ks(&geometry, 2.0, 1.0, 0.0, 0.0);
        let camera = create_camera(position, radius);
        let scene: Scene<Kerr> =
            scene::test_scene::create_scene_with_camera(1.0, 2.0, 7.0, &geometry, camera, 1e-5)
                .unwrap();

        let ray_a = scene.camera.get_ray_for(5, 10);
        let ray_b = scene.camera.get_ray_for(0, 5);

        println!("ray_a: {:?}", ray_a);
        println!("ray_b: {:?}", ray_b);

        // ensure rays are rotated by 90 degrees.
        assert_abs_diff_eq!(ray_a.momentum.vector[2], -ray_b.momentum.vector[3]);
        assert_abs_diff_eq!(ray_a.momentum.vector[3], ray_b.momentum.vector[2]);

        let (trajectory_a, _) = scene
            .integrator
            .integrate(&ray_a)
            .expect("unable to integrate ray_a");
        let (trajectory_b, _) = scene
            .integrator
            .integrate(&ray_b)
            .expect("unable to integrate ray_b");
        assert_eq!(trajectory_a.len(), trajectory_b.len());

        for i in 0..trajectory_a.len() {
            let step_a = &trajectory_a[i];
            let step_b = &trajectory_b[i];

            assert_abs_diff_eq!(step_a.x[1], step_b.x[1], epsilon = 1e-5);
            assert_abs_diff_eq!(step_a.x[2], -step_b.x[3], epsilon = 1e-5);
            assert_abs_diff_eq!(step_a.x[3], step_b.x[2], epsilon = 1e-5);
        }
    }

    #[test]
    fn test_circular_orbit_velocity() {
        let radius = 1.0;
        let geometry = Kerr::new(radius, NO_ANGULAR_MOMENTUM, 1e-4);

        let position = ks(&geometry, 0.0, 0.0, 3.0, 0.0);
        let velocity = geometry.get_circular_orbit_velocity_at(&position).unwrap();

        assert_abs_diff_eq!(velocity[0], std::f64::consts::SQRT_2, epsilon = 1e-8);
        assert_abs_diff_eq!(velocity[1], -0.5773502691896257, epsilon = 1e-8);
        assert_abs_diff_eq!(velocity[2], 0.0, epsilon = 1e-8);
        assert_abs_diff_eq!(velocity[3], 0.0, epsilon = 1e-8);
    }

    /// Radial free-fall 4-velocity (E = 1, dropped from rest at infinity) in
    /// ingoing Kerr–Schild coordinates at `(r0, 0, 0)` for Schwarzschild (a = 0).
    fn ks_radial_freefall_velocity(
        geometry: &Kerr,
        position: Point<KerrChart>,
        r0: f64,
    ) -> FourVector<KerrChart> {
        let u = (geometry.radius / r0).sqrt();
        let u_t = (1.0 + u + u * u) / (1.0 + u);
        let u_x = -u;
        FourVector::new(u_t, u_x, 0.0, 0.0, position)
    }

    #[test]
    fn test_interior_schwarzschild_freefall_horizon_crossing() {
        use crate::rendering::camera::lorentz_transform_tetrad;
        use crate::rendering::integration::integrator::{
            IntegrationConfiguration, Integrator, StopReason,
        };
        use crate::rendering::ray::Ray;

        let geometry = Kerr::new(1.0, NO_ANGULAR_MOMENTUM, 1e-4);
        let config = IntegrationConfiguration::new(20_000, 50.0, 0.01, 1e-9);
        let integrator = Integrator::new(&geometry, config);

        // At r = r_s = 1.0, a radially free-falling observer (E = 1) sees an
        // exact sky half-angle of 180° - arccos(23/31) = 137.897° from outward
        // (+x) and a 42.103° shadow cap inward (-x).
        // At r = 0.5 r_s, escaping rays (0°, 90°, 120°) still cross r_s outward
        // to infinity, while both exterior-turnaround rays (130°) and E_fut < 0
        // past-horizon rays (150°, 180°) terminate cleanly at HorizonReached.
        let cases: &[(f64, &[(f64, bool)])] = &[
            (
                1.0,
                &[
                    (0.0, false),
                    (90.0, false),
                    (136.0, false),
                    (140.0, true),
                    (155.0, true),
                    (180.0, true),
                ],
            ),
            (
                0.5,
                &[
                    (0.0, false),
                    (90.0, false),
                    (120.0, false),
                    (130.0, true),
                    (150.0, true),
                    (180.0, true),
                ],
            ),
        ];

        for &(r0, angles) in cases {
            let position = ks(&geometry, 0.0, r0, 0.0, 0.0);
            let velocity = ks_radial_freefall_velocity(&geometry, position, r0);
            assert_abs_diff_eq!(
                geometry.inner_product(&position, &velocity, &velocity),
                -1.0,
                epsilon = 1e-10
            );
            let tetrad = lorentz_transform_tetrad(
                &geometry,
                &geometry.get_tetrad_at(&position),
                &position,
                &velocity,
            );
            // At (r0, 0, 0), tetrad.x points radially outward (+x) and tetrad.y is tangential (+y).
            for &(deg_from_out, expect_captured) in angles {
                let psi = deg_from_out.to_radians();
                let dir = psi.cos() * tetrad.x + psi.sin() * tetrad.y;
                let momentum = dir + (-tetrad.t);
                assert_abs_diff_eq!(
                    geometry.inner_product(&position, &momentum, &momentum),
                    0.0,
                    epsilon = 1e-10
                );

                // Verify exact analytic capture agrees with the integrator.
                assert_eq!(
                    geometry.analytic_capture(&position, &momentum),
                    Some(expect_captured),
                    "analytic_capture mismatch at r0={r0}, psi_out={deg_from_out}°"
                );

                let ray = Ray::new(0, 0, position, momentum);
                let (_path, stop) = integrator
                    .integrate(&ray)
                    .expect("interior ray integration must succeed");
                let expected_stop = if expect_captured {
                    Some(StopReason::HorizonReached)
                } else {
                    Some(StopReason::CelestialSphereReached)
                };
                assert_eq!(
                    stop, expected_stop,
                    "integrator stop mismatch at r0={r0}, psi_out={deg_from_out}°"
                );
            }
        }
    }

    #[test]
    fn test_interior_spinning_kerr_horizon_crossing() {
        use crate::rendering::integration::integrator::{
            IntegrationConfiguration, Integrator, StopReason,
        };
        use crate::rendering::ray::Ray;

        // Spinning Kerr (r_s = 1.0, M = 0.5, a = 0.3): r_+ = 0.9, r_- = 0.1.
        // Place camera at r = 0.6 in the equatorial plane using the regular KS normal observer.
        let a = 0.3;
        let geometry = Kerr::new(1.0, a, 1e-4);
        let r0 = 0.6;
        let x0 = (r0 * r0 + a * a).sqrt();
        let position = ks(&geometry, 0.0, x0, 0.0, 0.0);
        let tetrad = geometry.get_tetrad_at(&position);

        let config = IntegrationConfiguration::new(20_000, 50.0, 0.01, 1e-9);
        let integrator = Integrator::new(&geometry, config);

        // Outward along +x escapes to infinity; inward along -x hits the past horizon.
        for (dir, expect_captured, label) in
            [(tetrad.x, false, "outward"), (-tetrad.x, true, "inward")]
        {
            let momentum = dir + (-tetrad.t);
            assert_eq!(
                geometry.analytic_capture(&position, &momentum),
                Some(expect_captured),
                "analytic_capture mismatch for spinning Kerr interior ({label})"
            );
            let ray = Ray::new(0, 0, position, momentum);
            let (_path, stop) = integrator
                .integrate(&ray)
                .expect("spinning Kerr interior integration must succeed");
            let expected_stop = if expect_captured {
                Some(StopReason::HorizonReached)
            } else {
                Some(StopReason::CelestialSphereReached)
            };
            assert_eq!(
                stop, expected_stop,
                "integrator stop mismatch for spinning Kerr interior ({label})"
            );
        }
    }

    /// The exact momentum rate against central differences of the Hamiltonian, also inside the
    /// horizon, close to the axis and for both spin signs.
    #[test]
    fn momentum_rate_matches_differences_of_the_hamiltonian() {
        use super::momentum_rate;
        let hamiltonian = |radius: f64, a: f64, x: f64, y: f64, z: f64, p: &Vector4<f64>| {
            0.5 * (p.transpose() * metric_contravariant(radius, a, x, y, z) * p)[(0, 0)]
        };
        let p = Vector4::new(-1.3, 0.4, -0.7, 0.9);
        for (radius, a) in [(1.0, 0.499), (2.0, -0.94), (1.0, 0.0), (1.0, 0.7)] {
            for (x, y, z) in [
                (5.0, -3.0, 2.0),
                (0.3, 0.2, 0.9),
                (1e-3, -2e-3, 4.0),
                (-12.0, 7.0, -1e-3),
                (0.5, 0.1, -0.4),
            ] {
                let rate = momentum_rate(radius, a, x, y, z, &p);
                let h = 1e-5;
                let numeric = [
                    (hamiltonian(radius, a, x + h, y, z, &p)
                        - hamiltonian(radius, a, x - h, y, z, &p))
                        / (2.0 * h),
                    (hamiltonian(radius, a, x, y + h, z, &p)
                        - hamiltonian(radius, a, x, y - h, z, &p))
                        / (2.0 * h),
                    (hamiltonian(radius, a, x, y, z + h, &p)
                        - hamiltonian(radius, a, x, y, z - h, &p))
                        / (2.0 * h),
                ];
                for i in 0..3 {
                    let scale = rate[i].abs().max(1.0);
                    assert!(
                        (rate[i] + numeric[i]).abs() < 1e-7 * scale,
                        "a = {a} at ({x}, {y}, {z}), component {i}: {} vs {}",
                        rate[i],
                        -numeric[i]
                    );
                }
            }
        }
    }

    /// With exact derivatives the axial angular momentum is conserved to the integrator's
    /// tolerance along a ray that winds around the hole, not just to 1e-10.
    #[test]
    fn angular_momentum_is_conserved_to_the_tolerance() {
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use crate::rendering::ray::Ray;
        let geometry = Kerr::new(2.0, 0.94, 1e-5);
        let position = ks(&geometry, 0.0, 20.0, 0.0, 3.0);
        // Aimed just outside the photon shell.
        let spatial = Vector4::new(0.0, -1.0, 0.262, -0.1);
        let g = metric(geometry.radius, geometry.a, 20.0, 0.0, 3.0);
        // Null: g_tt (p^t)^2 + 2 g_ti p^t v^i + g_ij v^i v^j = 0, the future-directed root.
        let (g_tt, g_tv, g_vv) = (
            g[(0, 0)],
            (g * spatial)[0],
            (spatial.transpose() * g * spatial)[(0, 0)],
        );
        let p_t = (-g_tv - (g_tv * g_tv - g_tt * g_vv).sqrt()) / g_tt;
        let momentum = FourVector::new(p_t, spatial[1], spatial[2], spatial[3], position);
        let l_z = |x: &Point<KerrChart>, p: &FourVector<KerrChart>| {
            geometry.inner_product(x, &geometry.axial_killing_vector(x), p)
        };
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(20_000, 100.0, 0.01, 1e-13),
        );
        let (path, _) = integrator
            .integrate(&Ray::new(0, 0, position, momentum))
            .unwrap();
        let start = l_z(&position, &momentum);
        let drift = path
            .steps
            .iter()
            .map(|step| (l_z(&step.x, &step.p) - start).abs())
            .fold(0.0, f64::max);
        assert!(path.steps.len() > 50);
        assert!(
            drift < 1e-11 * start.abs().max(1.0),
            "L_z drifts by {drift:e}"
        );
    }
}
