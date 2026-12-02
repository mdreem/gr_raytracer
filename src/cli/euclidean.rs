use crate::cli::cli::GlobalOpts;
use crate::cli::shared::{
    assert_future_directed, create_scene, integrate_and_save_ray, render, resolve_camera_velocity,
};
use crate::configuration::RenderConfig;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{Geometry, RenderableGeometry};
use crate::geometry::point::Point;
use crate::geometry::quotient::QuotientSpace;
use crate::geometry::spacetimes::euclidean::EuclideanSpace;
use crate::rendering::error::RaytracerError;
use crate::rendering::light::color::ToneMappingMethod;
use crate::rendering::raytracer;
use log::debug;
use std::io::Write;

impl RenderableGeometry for EuclideanSpace {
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
        render_flat(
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
        render_flat_ray(self, row, col, opts, config, camera_position, write)
    }

    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        render_flat_ray_at(self, position, direction, opts, write)
    }
}

/// A flat closed universe renders like Euclidean space, from a camera inside the cube.
impl RenderableGeometry for QuotientSpace<EuclideanSpace> {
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
        self.check_inside("camera position", &camera_position)?;
        render_flat(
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
        self.check_inside("camera position", &camera_position)?;
        render_flat_ray(self, row, col, opts, config, camera_position, write)
    }

    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        self.check_inside("render_ray_at position", &position)?;
        render_flat_ray_at(self, position, direction, opts, write)
    }
}

fn render_flat<G: Geometry<Chart = CartesianChart>>(
    geometry: &G,
    opts: GlobalOpts,
    config: RenderConfig,
    camera_position: Point<CartesianChart>,
    filename: String,
    [from_row, from_col, to_row, to_col]: [Option<u32>; 4],
) -> Result<crate::cli::shared::RenderReport, RaytracerError> {
    let momentum = resolve_camera_velocity(geometry, &camera_position, &config.camera_velocity)?;
    assert_future_directed(
        "Euclidean camera four-velocity",
        geometry,
        &camera_position,
        &momentum,
    )?;
    let tone_mapping = opts.tone_mapping;
    let exposure = opts.exposure;
    let verify_accuracy = opts.verify_accuracy;
    let scene = create_scene(geometry, camera_position, momentum, opts, config.clone())?;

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

fn render_flat_ray<G: Geometry<Chart = CartesianChart>>(
    geometry: &G,
    row: i64,
    col: i64,
    opts: GlobalOpts,
    config: RenderConfig,
    camera_position: Point<CartesianChart>,
    write: &mut dyn Write,
) -> Result<(), RaytracerError> {
    let momentum = resolve_camera_velocity(geometry, &camera_position, &config.camera_velocity)?;
    assert_future_directed(
        "Euclidean camera four-velocity",
        geometry,
        &camera_position,
        &momentum,
    )?;

    let scene = create_scene(geometry, camera_position, momentum, opts, config.clone())?;
    let raytracer = raytracer::Raytracer::new(scene, ToneMappingMethod::default(), 1.0);
    let (integrated_ray, stop_reason) = raytracer.integrate_ray_at_point(row, col)?;
    debug!("Stop reason: {:?}", stop_reason);
    integrated_ray.save(write)?;
    Ok(())
}

fn render_flat_ray_at<G: Geometry<Chart = CartesianChart>>(
    geometry: &G,
    position: Point<CartesianChart>,
    direction: FourVector<CartesianChart>,
    opts: GlobalOpts,
    write: &mut dyn Write,
) -> Result<(), RaytracerError> {
    let spatial_norm =
        (direction[1] * direction[1] + direction[2] * direction[2] + direction[3] * direction[3])
            .sqrt();
    if !(spatial_norm.is_finite() && spatial_norm > 0.0) {
        return Err(RaytracerError::InvalidConfiguration(
            "render_ray_at direction must have a non-zero finite spatial part.".to_string(),
        ));
    }
    let momentum = FourVector::new(
        spatial_norm,
        direction[1],
        direction[2],
        direction[3],
        position,
    );
    assert_future_directed(
        "Euclidean render_ray_at momentum",
        geometry,
        &position,
        &momentum,
    )?;

    integrate_and_save_ray(geometry, position, momentum, opts, write)
}
