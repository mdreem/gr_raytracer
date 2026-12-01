use crate::geometry::atlases::poincare_ball::PoincareBallChart;
use crate::geometry::circular_orbit::OrbitKillingDecomposition;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{
    ConstantsOfMotion, GeodesicSolver, Geometry, HasChart, InnerProduct, Signature,
    SupportQuantities,
};
use crate::geometry::point::Point;
use crate::geometry::quotient::CoverSpace;
use crate::geometry::tetrad::Tetrad;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::runge_kutta::OdeFunction;
use crate::rendering::integration::state::EquationOfMotionState;
use crate::rendering::light::temperature::{ConstantTemperatureComputer, TemperatureComputer};
use nalgebra::{Const, Matrix3, Matrix4, OVector, Vector3, Vector4};

/// The static universe R x H^3, hyperbolic space of curvature radius R, in the Poincare ball,
/// ds^2 = dt^2 - R^2 Omega^2 |du|^2 with Omega = 2 / (1 - |u|^2), |u| < 1: the counterpart of
/// `HyperSphere`'s stereographic chart, with the sign of |u|^2 flipped.
///
/// Light runs along geodesics, which in the ball are diameters and circular arcs meeting the
/// unit sphere at right angles, and escapes towards that sphere, the sphere at infinity: rays are
/// stopped once they are `escape_distance` (in units of R) from the origin and show the
/// celestial texture in the direction they are headed, the point at infinity they approach.
#[derive(Clone, Debug)]
pub struct Hyperbolic {
    pub radius: f64,
    pub escape_distance: f64,
}

/// Distance from the origin, in units of R, at which rays in plain hyperbolic space count as
/// escaped: they are then within 4 e^-20 of the unit sphere in the ball, and their position on
/// it within as much of the point at infinity they approach.
pub const DEFAULT_ESCAPE_DISTANCE: f64 = 20.0;

/// Conformal factor Omega of hyperbolic space of unit curvature radius in the ball.
pub fn conformal_factor(position: &Point<PoincareBallChart>) -> f64 {
    let u_sq = position[1].powi(2) + position[2].powi(2) + position[3].powi(2);
    2.0 / (1.0 - u_sq)
}

/// The Minkowski product a_0 b_0 - a . b of R^{3,1}.
#[cfg(test)]
pub fn minkowski(a: &Vector4<f64>, b: &Vector4<f64>) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

/// The point of the hyperboloid X_0^2 - |X|^2 = 1, X_0 > 0, at ball coordinates `u`; the origin
/// of the ball is (1, 0, 0, 0), and the hyperbolic distance of two points is the arcosh of their
/// Minkowski product.
pub fn hyperboloid(u: &Vector3<f64>) -> Vector4<f64> {
    let d = 1.0 - u.norm_squared();
    let x = 2.0 * u / d;
    Vector4::new((2.0 - d) / d, x[0], x[1], x[2])
}

/// The ball coordinates of a point of the hyperboloid.
pub fn ball(x: &Vector4<f64>) -> Vector3<f64> {
    Vector3::new(x[1], x[2], x[3]) / (1.0 + x[0])
}

/// The boost along the unit vector `direction` by `rapidity`: the hyperbolic translation along
/// the geodesic through the origin in that direction, by `rapidity` R.
pub fn boost(direction: &Vector3<f64>, rapidity: f64) -> Matrix4<f64> {
    let n = direction.normalize();
    let (s, c) = (rapidity.sinh(), rapidity.cosh());
    let mut m = Matrix4::identity();
    m[(0, 0)] = c;
    for i in 0..3 {
        m[(0, i + 1)] = s * n[i];
        m[(i + 1, 0)] = s * n[i];
        for j in 0..3 {
            m[(i + 1, j + 1)] += (c - 1.0) * n[i] * n[j];
        }
    }
    m
}

/// The rotation by `angle` about `axis` through the origin, right-handed.
pub fn rotation(axis: &Vector3<f64>, angle: f64) -> Matrix4<f64> {
    let r: Matrix3<f64> =
        *nalgebra::Rotation3::from_axis_angle(&nalgebra::Unit::new_normalize(*axis), angle)
            .matrix();
    let mut m = Matrix4::identity();
    m.fixed_view_mut::<3, 3>(1, 1).copy_from(&r);
    m
}

/// The derivative of `hyperboloid` at `u` applied to `du`.
fn embedding_differential(u: &Vector3<f64>, du: &Vector3<f64>) -> Vector4<f64> {
    let d = 1.0 - u.norm_squared();
    let u_du = u.dot(du);
    let dx = 2.0 * du / d + 4.0 * u_du * u / (d * d);
    Vector4::new(4.0 * u_du / (d * d), dx[0], dx[1], dx[2])
}

/// The derivative of `ball` at `x` applied to the tangent vector `dx`.
fn projection_differential(x: &Vector4<f64>, dx: &Vector4<f64>) -> Vector3<f64> {
    let (y, dy) = (
        Vector3::new(x[1], x[2], x[3]),
        Vector3::new(dx[1], dx[2], dx[3]),
    );
    dy / (1.0 + x[0]) - y * dx[0] / (1.0 + x[0]).powi(2)
}

struct HyperbolicSolver;

impl OdeFunction<Const<8>> for HyperbolicSolver {
    fn apply(&self, t: f64, y: &OVector<f64, Const<8>>) -> OVector<f64, Const<8>> {
        self.geodesic(t, y)
    }
}

impl GeodesicSolver for HyperbolicSolver {
    type Chart = PoincareBallChart;

    fn chart(&self) -> Self::Chart {
        PoincareBallChart::Ball
    }

    /// For the conformally flat metric Omega^2 |du|^2 the acceleration is
    /// |v|^2 grad ln Omega - 2 (v . grad ln Omega) v, with grad ln Omega = 2 u / (1 - |u|^2).
    fn geodesic(&self, _: f64, y: &EquationOfMotionState) -> EquationOfMotionState {
        let u = Vector3::new(y[1], y[2], y[3]);
        let v = Vector3::new(y[5], y[6], y[7]);
        let denom = 1.0 - u.norm_squared();
        let a = (2.0 * v.norm_squared() * u - 4.0 * u.dot(&v) * v) / denom;
        EquationOfMotionState::from_column_slice(&[y[4], v[0], v[1], v[2], 0.0, a[0], a[1], a[2]])
    }
}

impl HasChart for Hyperbolic {
    type Chart = PoincareBallChart;
}

impl InnerProduct for Hyperbolic {
    fn inner_product(
        &self,
        position: &Point<PoincareBallChart>,
        v: &FourVector<PoincareBallChart>,
        w: &FourVector<PoincareBallChart>,
    ) -> f64 {
        let scale = (self.radius * conformal_factor(position)).powi(2);
        v[0] * w[0] - scale * (v[1] * w[1] + v[2] * w[2] + v[3] * w[3])
    }
}

impl Signature for Hyperbolic {
    fn signature(&self) -> [f64; 4] {
        [1.0, -1.0, -1.0, -1.0]
    }
}

impl Geometry for Hyperbolic {
    /// The coordinate directions normalised by the metric, as for `HyperSphere`.
    fn get_tetrad_at(&self, position: &Point<PoincareBallChart>) -> Tetrad<PoincareBallChart> {
        let e = 1.0 / (self.radius * conformal_factor(position));
        Tetrad::new(
            *position,
            FourVector::new(1.0, 0.0, 0.0, 0.0, *position),
            FourVector::new(0.0, e, 0.0, 0.0, *position),
            FourVector::new(0.0, 0.0, e, 0.0, *position),
            FourVector::new(0.0, 0.0, 0.0, e, *position),
        )
    }

    /// Only the static observer is supported.
    fn lorentz_transformation(
        &self,
        _position: &Point<PoincareBallChart>,
        _velocity: &FourVector<PoincareBallChart>,
    ) -> Matrix4<f64> {
        Matrix4::identity()
    }

    fn inside_horizon(&self, _position: &Point<PoincareBallChart>) -> bool {
        false
    }

    fn closed_orbit(
        &self,
        _position: &Point<PoincareBallChart>,
        _step_index: usize,
        _max_steps: usize,
    ) -> bool {
        false
    }

    fn get_geodesic_solver(
        &self,
        _momentum: &FourVector<Self::Chart>,
    ) -> Box<dyn GeodesicSolver<Chart = Self::Chart>> {
        Box::new(HyperbolicSolver)
    }

    /// Distance from the origin, 2 R artanh |u|.
    fn get_radial_coordinate(&self, position: &Point<PoincareBallChart>) -> f64 {
        let u = Vector3::new(position[1], position[2], position[3]).norm();
        2.0 * self.radius * u.atanh()
    }

    fn get_constants_of_motion(
        &self,
        _position: &Point<PoincareBallChart>,
        momentum: &FourVector<PoincareBallChart>,
    ) -> ConstantsOfMotion {
        let mut constants = ConstantsOfMotion::default();
        constants.push("E", momentum[0]);
        constants
    }
}

impl SupportQuantities for Hyperbolic {
    fn get_stationary_velocity_at(
        &self,
        position: &Point<PoincareBallChart>,
    ) -> FourVector<PoincareBallChart> {
        FourVector::new(1.0, 0.0, 0.0, 0.0, *position)
    }

    fn get_zamo_velocity_at(
        &self,
        position: &Point<PoincareBallChart>,
    ) -> FourVector<PoincareBallChart> {
        self.get_stationary_velocity_at(position)
    }

    fn get_circular_orbit_velocity_at(
        &self,
        position: &Point<PoincareBallChart>,
    ) -> Result<FourVector<PoincareBallChart>, RaytracerError> {
        Ok(self.get_stationary_velocity_at(position))
    }

    /// Rotation about the u_3 axis.
    fn axial_killing_vector(
        &self,
        position: &Point<PoincareBallChart>,
    ) -> FourVector<PoincareBallChart> {
        FourVector::new(0.0, -position[2], position[1], 0.0, *position)
    }

    fn circular_orbit_killing_coefficients(
        &self,
        _position: &Point<PoincareBallChart>,
    ) -> Result<OrbitKillingDecomposition, RaytracerError> {
        Ok(OrbitKillingDecomposition {
            u_t: 1.0,
            u_phi: 0.0,
        })
    }

    fn get_temperature_computer(
        &self,
        temperature: f64,
        _inner_radius: f64,
        _outer_radius: f64,
    ) -> Result<Box<dyn TemperatureComputer>, RaytracerError> {
        Ok(Box::new(ConstantTemperatureComputer::new(temperature)))
    }
}

/// Hyperbolic space is modelled by the hyperboloid in R^{3,1} (`hyperboloid`), its isometries
/// by Lorentz matrices.
impl CoverSpace for Hyperbolic {
    fn embed(&self, position: &Point<PoincareBallChart>) -> Vector4<f64> {
        hyperboloid(&Vector3::new(position[1], position[2], position[3]))
    }

    fn move_point(
        &self,
        isometry: &Matrix4<f64>,
        position: &Point<PoincareBallChart>,
    ) -> Point<PoincareBallChart> {
        let u = ball(&(isometry * self.embed(position)));
        Point::new(position[0], u[0], u[1], u[2], position.chart)
    }

    fn move_vector(
        &self,
        isometry: &Matrix4<f64>,
        vector: &FourVector<PoincareBallChart>,
    ) -> FourVector<PoincareBallChart> {
        let at = &vector.at;
        let u = Vector3::new(at[1], at[2], at[3]);
        let dx = isometry * embedding_differential(&u, &vector.get_spatial_vector());
        let x = isometry * hyperboloid(&u);
        let du = projection_differential(&x, &dx);
        FourVector::new(
            vector[0],
            du[0],
            du[1],
            du[2],
            self.move_point(isometry, at),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
    use crate::rendering::ray::Ray;

    const RADIUS: f64 = 1.5;

    fn geometry() -> Hyperbolic {
        Hyperbolic {
            radius: RADIUS,
            escape_distance: DEFAULT_ESCAPE_DISTANCE,
        }
    }

    /// A ray at `u` with unit proper speed along `direction`, forwards in time, so that its time
    /// coordinate is the distance travelled.
    fn ray(u: Vector3<f64>, direction: Vector3<f64>) -> Ray<PoincareBallChart> {
        let p = Point::new(0.0, u[0], u[1], u[2], PoincareBallChart::Ball);
        let v = direction.normalize() / (RADIUS * conformal_factor(&p));
        let momentum = FourVector::new(1.0, v[0], v[1], v[2], p);
        assert!(geometry().inner_product(&p, &momentum, &momentum).abs() < 1e-12);
        Ray::new(0, 0, p, momentum)
    }

    fn integrator(geometry: &Hyperbolic) -> Integrator<'_, Hyperbolic> {
        Integrator::new(
            geometry,
            IntegrationConfiguration::new(100_000, 6.0, 0.01, 1e-10),
        )
    }

    const GEOMETRY: Hyperbolic = Hyperbolic {
        radius: RADIUS,
        escape_distance: 6.0,
    };

    fn integrate(
        ray: &Ray<PoincareBallChart>,
    ) -> crate::rendering::ray::IntegratedRay<PoincareBallChart> {
        let (steps, stop) = integrator(&GEOMETRY).integrate(ray).unwrap();
        assert_eq!(
            stop,
            Some(crate::rendering::integration::integrator::StopReason::CelestialSphereReached)
        );
        steps
    }

    /// The Hermite curves of the ray's steps.
    fn integrate_dense(
        ray: &Ray<PoincareBallChart>,
    ) -> Vec<crate::rendering::integration::dense_output::DenseRaySegment<PoincareBallChart>> {
        let (_, segments, stop) = integrator(&GEOMETRY)
            .integrate_with_dense_output(ray)
            .unwrap();
        assert_eq!(
            stop,
            Some(crate::rendering::integration::integrator::StopReason::CelestialSphereReached)
        );
        segments
    }

    #[test]
    fn tetrad_is_orthonormal() {
        let geometry = geometry();
        let p = Point::new(0.0, 0.3, -0.5, 0.6, PoincareBallChart::Ball);
        let tetrad = geometry.get_tetrad_at(&p);
        let e = [tetrad.t, tetrad.x, tetrad.y, tetrad.z];
        for i in 0..4 {
            for j in 0..4 {
                let expected = match (i, j) {
                    (0, 0) => 1.0,
                    _ if i == j => -1.0,
                    _ => 0.0,
                };
                let g = geometry.inner_product(&p, &e[i], &e[j]);
                assert!((g - expected).abs() < 1e-12, "g({i}, {j}) = {g}");
            }
        }
    }

    /// The conformal factor is the ratio of hyperbolic to coordinate length: the hyperboloid's
    /// Minkowski length of a small coordinate step is Omega times its length.
    #[test]
    fn the_conformal_factor_relates_coordinate_and_proper_lengths() {
        let u = Vector3::new(0.3, -0.5, 0.6);
        let du = Vector3::new(1e-7, 2e-7, -1.5e-7);
        let dx = hyperboloid(&(u + du)) - hyperboloid(&u);
        let p = Point::new(0.0, u[0], u[1], u[2], PoincareBallChart::Ball);
        let proper = (-minkowski(&dx, &dx)).sqrt();
        assert!((proper / du.norm() - conformal_factor(&p)).abs() < 1e-5);
        // And the embedding's differential, exactly.
        let dx = embedding_differential(&u, &du);
        assert!(((-minkowski(&dx, &dx)).sqrt() / du.norm() - conformal_factor(&p)).abs() < 1e-12);
        assert!((minkowski(&hyperboloid(&u), &hyperboloid(&u)) - 1.0).abs() < 1e-12);
    }

    /// Along a diameter the distance travelled, the time coordinate, is 2 R artanh |u|.
    #[test]
    fn distance_along_a_diameter_is_twice_the_artanh() {
        let steps = integrate(&ray(Vector3::zeros(), Vector3::new(0.3, -0.2, 0.9)));
        for step in &steps.steps {
            let u = Vector3::new(step.x[1], step.x[2], step.x[3]);
            assert!((step.x[0] - 2.0 * RADIUS * u.norm().atanh()).abs() < 1e-7);
            assert!(u.cross(&Vector3::new(0.3, -0.2, 0.9)).norm() < 1e-9 * u.norm().max(1e-3));
        }
    }

    /// Off the origin rays follow circular arcs that meet the unit sphere at right angles: on
    /// the hyperboloid, cosh(s / R) A + sinh(s / R) T.
    #[test]
    fn rays_follow_circles_orthogonal_to_the_boundary() {
        let u = Vector3::new(0.4, 0.1, -0.3);
        let n = Vector3::new(-0.2, 0.7, 0.4).normalize();
        let steps = integrate(&ray(u, n));
        let a = hyperboloid(&u);
        let p = Point::new(0.0, u[0], u[1], u[2], PoincareBallChart::Ball);
        let t = embedding_differential(&u, &n) / conformal_factor(&p);
        assert!((minkowski(&t, &t) + 1.0).abs() < 1e-12);
        let mut centre_radius = Vec::new();
        for step in &steps.steps {
            let s = step.x[0] / RADIUS;
            let expected = s.cosh() * a + s.sinh() * t;
            let found = hyperboloid(&Vector3::new(step.x[1], step.x[2], step.x[3]));
            assert!(((found - expected).norm() / expected[0]) < 1e-7, "at {s}");
            centre_radius.push(Vector3::new(step.x[1], step.x[2], step.x[3]));
        }
        // In the ball the points lie on one circle, which meets the unit sphere at right angles:
        // its centre c and radius rho have |c|^2 = 1 + rho^2.
        let (p0, p1, p2) = (centre_radius[1], centre_radius[centre_radius.len() / 2], u);
        let normal = (p1 - p0).cross(&(p2 - p0));
        let m = nalgebra::Matrix3::from_rows(&[
            (p1 - p0).transpose(),
            (p2 - p0).transpose(),
            normal.transpose(),
        ]);
        let rhs = Vector3::new(
            (p1.norm_squared() - p0.norm_squared()) / 2.0,
            (p2.norm_squared() - p0.norm_squared()) / 2.0,
            normal.dot(&p0),
        );
        let c = m.try_inverse().unwrap() * rhs;
        let rho = (p0 - c).norm();
        assert!((c.norm_squared() - 1.0 - rho * rho).abs() < 1e-6);
        for q in &centre_radius {
            assert!(((q - c).norm() - rho).abs() < 1e-6);
        }
    }

    /// The apparent angular radius of a ball of radius r at distance d obeys
    /// sin alpha = sinh(r / R) / sinh(d / R): the camera off the origin, its rays curved arcs in
    /// the ball, the ball around the origin. Bisect for the ray that just grazes it.
    #[test]
    fn angular_size_of_a_ball_shrinks_with_sinh_of_the_distance() {
        for (d, r) in [(1.0, 0.4), (2.5, 0.7), (4.0, 0.3)] {
            let camera = Vector3::new(0.0, 0.0, -(d / (2.0 * RADIUS)).tanh());
            let closest = |alpha: f64| {
                let segments =
                    integrate_dense(&ray(camera, Vector3::new(alpha.sin(), 0.0, alpha.cos())));
                let mut nearest = f64::INFINITY;
                for segment in &segments {
                    for k in 0..=200 {
                        let x = segment.sample(k as f64 / 200.0).unwrap().x;
                        let u = Vector3::new(x[1], x[2], x[3]).norm();
                        nearest = nearest.min(2.0 * RADIUS * u.atanh());
                    }
                }
                nearest
            };
            let (mut lo, mut hi) = (0.0, 1.5);
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                if closest(mid) < r {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let expected = ((r / RADIUS).sinh() / (d / RADIUS).sinh()).asin();
            assert!((lo - expected).abs() < 1e-6, "d {d}: {lo} vs {expected}");
        }
    }

    /// Boosts and rotations are Lorentz transformations, and moving vectors keeps their length.
    #[test]
    fn isometries_keep_the_hyperboloid_and_lengths() {
        let eta = Matrix4::from_diagonal(&Vector4::new(1.0, -1.0, -1.0, -1.0));
        let geometry = geometry();
        let u = Vector3::new(0.2, -0.4, 0.3);
        for m in [
            boost(&Vector3::new(0.3, 0.5, -0.2), 1.3),
            rotation(&Vector3::new(0.1, 0.9, 0.4), 2.0),
            boost(&Vector3::z(), -0.7) * rotation(&Vector3::x(), 0.4),
        ] {
            assert!((m.transpose() * eta * m - eta).norm() < 1e-12);
            assert!(m[(0, 0)] > 0.0 && (m.determinant() - 1.0).abs() < 1e-12);
            let p = Point::new(0.0, u[0], u[1], u[2], PoincareBallChart::Ball);
            let v = FourVector::new(1.0, 0.4, -0.1, 0.25, p);
            let moved = geometry.move_vector(&m, &v);
            let before = geometry.inner_product(&p, &v, &v);
            let after = geometry.inner_product(&moved.at, &moved, &moved);
            assert!((before - after).abs() < 1e-12 * before.abs().max(1.0));
            assert!((geometry.embed(&moved.at) - m * hyperboloid(&u)).norm() < 1e-12);
        }
        assert!(
            (boost(&Vector3::y(), 0.8) * Vector4::x()
                - hyperboloid(&Vector3::new(0.0, (0.4f64).tanh(), 0.0)))
            .norm()
                < 1e-12
        );
    }
}
