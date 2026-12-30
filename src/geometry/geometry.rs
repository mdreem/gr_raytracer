use crate::cli::cli::GlobalOpts;
use crate::configuration::RenderConfig;
use crate::geometry::atlases::Atlas;
use crate::geometry::circular_orbit::OrbitKillingDecomposition;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::chart::{Chart, GeometryChart};
use crate::geometry::four_vector::FourVector;
use crate::geometry::point::Point;
use crate::geometry::quotient::Quotient;
use crate::geometry::tetrad::Tetrad;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::runge_kutta::OdeFunction;
use crate::rendering::integration::state::EquationOfMotionState;
use crate::rendering::light::temperature::TemperatureComputer;
use nalgebra::{Const, Matrix4, Vector4};
use std::io::Write;

pub trait GeodesicSolver: OdeFunction<Const<8>> {
    type Chart: Chart;
    fn chart(&self) -> Self::Chart;
    fn geodesic(&self, t: f64, y: &EquationOfMotionState) -> EquationOfMotionState;
    fn create_initial_state(&self, momentum: &FourVector<Self::Chart>) -> EquationOfMotionState {
        EquationOfMotionState::from_column_slice(&[
            momentum.at[0],
            momentum.at[1],
            momentum.at[2],
            momentum.at[3],
            momentum[0],
            momentum[1],
            momentum[2],
            momentum[3],
        ])
    }
    fn momentum_from_state(&self, y: &EquationOfMotionState) -> FourVector<Self::Chart> {
        FourVector::new(
            y[4],
            y[5],
            y[6],
            y[7],
            Point::new(y[0], y[1], y[2], y[3], self.chart()),
        )
    }
}

pub trait InnerProduct: HasChart {
    fn inner_product(
        &self,
        position: &Point<Self::Chart>,
        v: &FourVector<Self::Chart>,
        w: &FourVector<Self::Chart>,
    ) -> f64;
}

pub trait Signature {
    fn signature(&self) -> [f64; 4];
}

/// Support quantities that can be derived from the geometry.
/// This includes things like computing various velocities at a given position or ways to
/// compute temperatures.
pub trait SupportQuantities: HasChart {
    /// The static (Killing) observer: at rest relative to infinity, purely
    /// along d_t. Does not exist inside the ergosphere of a spinning hole
    /// (components become non-finite there).
    fn get_stationary_velocity_at(&self, position: &Point<Self::Chart>) -> FourVector<Self::Chart>;
    /// The ZAMO (zero angular momentum observer / locally non-rotating
    /// frame): co-rotates with frame dragging, u . d_phi = 0. Coincides with
    /// the static observer wherever there is no rotation; exists everywhere
    /// outside the horizon, including inside the ergosphere.
    fn get_zamo_velocity_at(&self, position: &Point<Self::Chart>) -> FourVector<Self::Chart>;
    fn get_circular_orbit_velocity_at(
        &self,
        position: &Point<Self::Chart>,
    ) -> Result<FourVector<Self::Chart>, RaytracerError>;
    /// The axial Killing vector d_phi (generator of rotations about the spin
    /// axis) expressed in this geometry's chart: (0,0,0,1) in spherical/BL
    /// charts, (0, -y, x, 0) in Cartesian charts. Contracting the ray momentum
    /// with it yields the conserved p_phi.
    fn axial_killing_vector(&self, position: &Point<Self::Chart>) -> FourVector<Self::Chart>;
    /// Killing coefficients (u^t, u^phi) of the equatorial circular orbit at
    /// the position's radius. Chart-independent scalars; see
    /// `OrbitKillingDecomposition` for how they pair with conserved (p_t, p_phi).
    fn circular_orbit_killing_coefficients(
        &self,
        position: &Point<Self::Chart>,
    ) -> Result<OrbitKillingDecomposition, RaytracerError>;
    /// The radius of the innermost stable circular orbit, where the geometry has one: inside
    /// it, disc gas plunges (`get_plunging_velocity_at`) instead of circling.
    fn isco_radius(&self) -> Option<f64> {
        None
    }
    /// The four-velocity of disc gas inside the ISCO, see `circular_orbit::plunging_velocity`.
    fn get_plunging_velocity_at(
        &self,
        _position: &Point<Self::Chart>,
    ) -> Result<FourVector<Self::Chart>, RaytracerError> {
        Err(RaytracerError::NoCircularOrbitPossible)
    }
    fn get_temperature_computer(
        &self,
        temperature: f64,
        inner_radius: f64,
        outer_radius: f64,
    ) -> Result<Box<dyn TemperatureComputer>, RaytracerError>;
}

#[derive(Debug, Clone, Default)]
#[allow(dead_code)]
pub struct ConstantsOfMotion {
    constants: Vec<(&'static str, f64)>,
}

#[allow(dead_code)]
impl ConstantsOfMotion {
    pub fn push(&mut self, name: &'static str, value: f64) {
        self.constants.push((name, value));
    }

    pub fn as_slice(&self) -> &[(&'static str, f64)] {
        &self.constants
    }
}

/// Radius, in units of the Schwarzschild radius `r_s`, within which a photon
/// that has exhausted the integrator's step budget without escaping or being
/// absorbed is classified as trapped (a bound / closed orbit). The threshold
/// comfortably contains the photon sphere (1.5·r_s) and the accretion disc
/// while staying well inside the celestial sphere. Shared by the
/// `closed_orbit` implementations of the black-hole geometries.
pub const TRAPPED_ORBIT_RADIUS_FACTOR: f64 = 5.0;

pub trait HasChart {
    type Chart: GeometryChart;
}

pub trait Geometry: HasChart + InnerProduct + SupportQuantities + Signature + Sync {
    /// Reject camera locations where this geometry cannot construct a regular frame.
    fn validate_camera_position(
        &self,
        _position: &Point<Self::Chart>,
    ) -> Result<(), crate::rendering::camera::CameraError> {
        Ok(())
    }
    fn get_tetrad_at(&self, position: &Point<Self::Chart>) -> Tetrad<Self::Chart>;
    fn lorentz_transformation(
        &self,
        position: &Point<Self::Chart>,
        velocity: &FourVector<Self::Chart>,
    ) -> Matrix4<f64>;
    fn inside_horizon(&self, position: &Point<Self::Chart>) -> bool;
    /// Whether the current ray step has reached a horizon stop.
    ///
    /// By default this delegates to [`Self::inside_horizon`]. Geometries in
    /// horizon-regular coordinates (such as ingoing Kerr–Schild [`Kerr`])
    /// override this so a past-directed ray launched from an interior camera
    /// (`r_cam <= r_+`) can cross outward through the future event horizon into
    /// the exterior universe while still stopping rays that fall back into the
    /// horizon, pile up against the past (anti-)horizon, or approach the inner
    /// horizon / singularity.
    fn ray_reached_horizon(
        &self,
        position: &Point<Self::Chart>,
        _momentum: &FourVector<Self::Chart>,
        _started_inside_horizon: bool,
    ) -> bool {
        self.inside_horizon(position)
    }
    fn closed_orbit(
        &self,
        position: &Point<Self::Chart>,
        step_index: usize,
        max_steps: usize,
    ) -> bool;
    fn get_geodesic_solver(
        &self,
        momentum: &FourVector<Self::Chart>,
    ) -> Box<dyn GeodesicSolver<Chart = Self::Chart>>;
    fn get_radial_coordinate(&self, position: &Point<Self::Chart>) -> f64;
    /// The chart to continue integrating in at `position`: the atlas' choice by default.
    /// Geometries whose solver handles only some of their charts restrict it.
    fn integration_chart(&self, position: &Point<Self::Chart>) -> Self::Chart {
        position.chart.best_chart(position)
    }
    /// Whether the celestial sphere stands for a sky at infinity, as in an asymptotically flat
    /// spacetime: an escaped ray then samples the sky in the direction it travels, as the star
    /// catalogue does, not at the point where it crosses the finite sphere that ends the
    /// integration. The two differ by about (impact parameter) / (sphere radius). `false`
    /// treats the sphere as a surface at its radius, which is all a curved or closed space has.
    fn sky_at_infinity(&self) -> bool {
        false
    }
    /// Characteristic mass/spin length for independently checked enlarged
    /// integration steps outside 100 times this scale. Zero denotes flat space.
    /// None retains the conservative policy (including quotient geometries).
    fn weak_field_step_scale(&self) -> Option<f64> {
        None
    }

    /// The largest distance from the origin, in the Cartesian view, of points at the metric radius
    /// `r` or less. `None` where the view gives no such bound.
    fn view_radius_bound(&self, _r: f64) -> Option<f64> {
        None
    }

    /// d(affine parameter)/d(`Step::t`) at `position`: 1 for solvers that integrate in the
    /// affine parameter, Σ for ones that integrate in Mino time (KerrBL).
    fn step_parameter_scale(&self, _position: &Point<Self::Chart>) -> f64 {
        1.0
    }
    /// Whether the photon with this momentum, traced in the direction it points,
    /// ends at the horizon (`Some(true)`) or at infinity (`Some(false)`), from
    /// the exact solution rather than by integrating. `None` where the geometry
    /// cannot say: no horizon, or a photon on or bound near a photon orbit.
    /// Used to check the integrated shadow of every render.
    fn analytic_capture(
        &self,
        _position: &Point<Self::Chart>,
        _momentum: &FourVector<Self::Chart>,
    ) -> Option<bool> {
        None
    }
    /// Radius of a singular disc r = 0 in the plane z = 0 of the Cartesian view that no horizon
    /// hides (over-extremal Kerr); `None` where there is none.
    fn singular_disc_radius(&self) -> Option<f64> {
        None
    }
    /// Where space is a round 3-sphere (`HyperSphere`): the point of the unit 3-sphere in R^4
    /// at `position`, with the north pole at (1, 0, 0, 0). Triangles are then checked against
    /// geodesic triangles instead of the flat triangles of the Cartesian view. `None` elsewhere.
    fn unit_three_sphere_embedding(&self, _position: &Point<Self::Chart>) -> Option<Vector4<f64>> {
        None
    }
    /// Where space is a quotient of a cover (`QuotientSpace`): its fundamental domain and face
    /// pairings, by which the integrator keeps rays in the domain. `None` elsewhere.
    fn quotient(&self) -> Option<&dyn Quotient<Self::Chart>> {
        None
    }
    /// Return the invariants along a geodesic, e.g. E and L_z.
    #[allow(dead_code)]
    fn get_constants_of_motion(
        &self,
        position: &Point<Self::Chart>,
        momentum: &FourVector<Self::Chart>,
    ) -> ConstantsOfMotion;
}

pub trait RenderableGeometry {
    fn render(
        &self,
        opts: GlobalOpts,
        config: RenderConfig,
        camera_position: Point<CartesianChart>,
        filename: String,
        from_row: Option<u32>,
        from_col: Option<u32>,
        to_row: Option<u32>,
        to_col: Option<u32>,
    ) -> Result<crate::cli::shared::RenderReport, RaytracerError>;

    fn render_ray(
        &self,
        row: i64,
        col: i64,
        opts: GlobalOpts,
        config: RenderConfig,
        camera_position: Point<CartesianChart>,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError>;

    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError>;
}
