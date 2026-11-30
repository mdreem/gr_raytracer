use crate::cli::cli::GlobalOpts;
use crate::cli::shared::{
    assert_future_directed, create_scene, integrate_and_save_ray, render, resolve_camera_velocity,
};
use crate::configuration::RenderConfig;
use crate::geometry::atlases::poincare_ball::PoincareBallChart;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{Geometry, RenderableGeometry};
use crate::geometry::point::Point;
use crate::geometry::quotient::QuotientSpace;
use crate::geometry::spacetimes::hyperbolic::Hyperbolic;
use crate::rendering::error::RaytracerError;
use crate::rendering::light::color::ToneMappingMethod;
use crate::rendering::raytracer;
use crate::rendering::scene::Scene;
use log::info;
use std::io::Write;

/// A point given in the Cartesian view, the Poincare ball; it must lie inside the unit ball.
fn from_cartesian_view(
    position: &Point<CartesianChart>,
) -> Result<Point<PoincareBallChart>, RaytracerError> {
    let point = PoincareBallChart::point_from_cartesian(PoincareBallChart::Ball, position);
    let u = point.get_spatial_vector_cartesian();
    if u.norm() < 1.0 {
        Ok(point)
    } else {
        Err(RaytracerError::InvalidConfiguration(format!(
            "{:?} is not inside the Poincare ball, the unit ball of the Cartesian view of \
             hyperbolic space.",
            [u[0], u[1], u[2]]
        )))
    }
}

fn create_scene_internal<'a, G: Geometry<Chart = PoincareBallChart>>(
    geometry: &'a G,
    opts: GlobalOpts,
    config: &RenderConfig,
    camera_position: Point<CartesianChart>,
) -> Result<Scene<'a, G>, RaytracerError> {
    let camera_position = from_cartesian_view(&camera_position)?;
    let momentum = resolve_camera_velocity(geometry, &camera_position, &config.camera_velocity)?;
    assert_future_directed(
        "Hyperbolic camera four-velocity",
        geometry,
        &camera_position,
        &momentum,
    )?;
    create_scene(geometry, camera_position, momentum, opts, config.clone())
}

/// In plain hyperbolic space rays escape at `escape_distance`, which takes the place of the
/// integrator's maximal radius: both are distances from the origin in units of R there.
fn with_escape_distance(geometry: &Hyperbolic, mut opts: GlobalOpts) -> GlobalOpts {
    opts.max_radius = geometry.escape_distance;
    opts
}

impl RenderableGeometry for Hyperbolic {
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
    ) -> Result<crate::cli::shared::RenderReport, RaytracerError> {
        render_hyperbolic(
            self,
            with_escape_distance(self, opts),
            config,
            camera_position,
            filename,
            [from_row, from_col, to_row, to_col],
        )
    }

    fn render_ray(
        &self,
        row: i64,
        col: i64,
        opts: GlobalOpts,
        config: RenderConfig,
        camera_position: Point<CartesianChart>,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        let opts = with_escape_distance(self, opts);
        render_hyperbolic_ray(self, row, col, opts, config, camera_position, write)
    }

    /// `direction` is a spatial direction in the Cartesian view, the ball's coordinate
    /// directions.
    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        let opts = with_escape_distance(self, opts);
        render_hyperbolic_ray_at(self, position, direction, opts, write)
    }
}

/// A hyperbolic closed universe renders like hyperbolic space, from a camera inside the domain.
impl RenderableGeometry for QuotientSpace<Hyperbolic> {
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
    ) -> Result<crate::cli::shared::RenderReport, RaytracerError> {
        self.check_inside("camera position", &from_cartesian_view(&camera_position)?)?;
        render_hyperbolic(
            self,
            opts,
            config,
            camera_position,
            filename,
            [from_row, from_col, to_row, to_col],
        )
    }

    fn render_ray(
        &self,
        row: i64,
        col: i64,
        opts: GlobalOpts,
        config: RenderConfig,
        camera_position: Point<CartesianChart>,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        self.check_inside("camera position", &from_cartesian_view(&camera_position)?)?;
        render_hyperbolic_ray(self, row, col, opts, config, camera_position, write)
    }

    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        self.check_inside("render_ray_at position", &from_cartesian_view(&position)?)?;
        render_hyperbolic_ray_at(self, position, direction, opts, write)
    }
}

fn render_hyperbolic<G: Geometry<Chart = PoincareBallChart>>(
    geometry: &G,
    opts: GlobalOpts,
    config: RenderConfig,
    camera_position: Point<CartesianChart>,
    filename: String,
    [from_row, from_col, to_row, to_col]: [Option<u32>; 4],
) -> Result<crate::cli::shared::RenderReport, RaytracerError> {
    let tone_mapping = opts.tone_mapping;
    let exposure = opts.exposure;
    let verify_accuracy = opts.verify_accuracy;
    let scene = create_scene_internal(geometry, opts, &config, camera_position)?;

    render(
        scene,
        filename,
        tone_mapping,
        exposure,
        verify_accuracy,
        from_row,
        from_col,
        to_row,
        to_col,
    )
}

fn render_hyperbolic_ray<G: Geometry<Chart = PoincareBallChart>>(
    geometry: &G,
    row: i64,
    col: i64,
    opts: GlobalOpts,
    config: RenderConfig,
    camera_position: Point<CartesianChart>,
    write: &mut dyn Write,
) -> Result<(), RaytracerError> {
    let scene = create_scene_internal(geometry, opts, &config, camera_position)?;

    let raytracer = raytracer::Raytracer::new(scene, ToneMappingMethod::default(), 1.0);
    let (integrated_ray, stop_reason) = raytracer.integrate_ray_at_point(row, col)?;
    info!("Stop reason: {:?}", stop_reason);
    integrated_ray.save(write)?;
    Ok(())
}

fn render_hyperbolic_ray_at<G: Geometry<Chart = PoincareBallChart>>(
    geometry: &G,
    position: Point<CartesianChart>,
    direction: FourVector<CartesianChart>,
    opts: GlobalOpts,
    write: &mut dyn Write,
) -> Result<(), RaytracerError> {
    let at = from_cartesian_view(&position)?;
    let spatial = FourVector::new(0.0, direction[1], direction[2], direction[3], at);
    let norm = (-geometry.inner_product(&at, &spatial, &spatial)).sqrt();
    if !(norm.is_finite() && norm > 0.0) {
        return Err(RaytracerError::InvalidConfiguration(
            "render_ray_at direction must have a non-zero finite spatial part.".to_string(),
        ));
    }
    let momentum = FourVector::new(norm, direction[1], direction[2], direction[3], at);
    assert_future_directed(
        "Hyperbolic render_ray_at momentum",
        geometry,
        &at,
        &momentum,
    )?;

    integrate_and_save_ray(geometry, at, momentum, opts, write)
}
