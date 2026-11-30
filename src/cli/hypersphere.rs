use crate::cli::cli::GlobalOpts;
use crate::cli::shared::{
    assert_future_directed, create_scene, in_best_chart, integrate_and_save_ray, render,
    resolve_camera_velocity,
};
use crate::configuration::RenderConfig;
use crate::geometry::atlases::Atlas;
use crate::geometry::atlases::stereographic::StereographicChart;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{Geometry, RenderableGeometry};
use crate::geometry::point::Point;
use crate::geometry::quotient::QuotientSpace;
use crate::geometry::spacetimes::hypersphere::HyperSphere;
use crate::rendering::error::RaytracerError;
use crate::rendering::light::color::ToneMappingMethod;
use crate::rendering::raytracer;
use crate::rendering::scene::Scene;
use log::info;
use std::io::Write;

/// A point given in the Cartesian view, i.e. in north stereographic coordinates u in units of
/// the radius, in the chart of the atlas best suited there: the south chart beyond |u| = 2.
///
/// The point of the unit 3-sphere X = (X_0, X_1, X_2, X_3), with the north pole at X_0 = 1, has
/// u = (X_1, X_2, X_3) / (1 + X_0). So u = 0 is the north pole, |u| = 1 the equator, and the
/// point at geodesic distance chi from the north pole in the direction n has u = tan(chi / 2 R) n.
fn from_cartesian_view(position: &Point<CartesianChart>) -> Point<StereographicChart> {
    in_best_chart(&StereographicChart::point_from_cartesian(
        StereographicChart::WithNorthPole,
        position,
    ))
}

fn create_scene_internal<'a, G: Geometry<Chart = StereographicChart>>(
    geometry: &'a G,
    opts: GlobalOpts,
    config: &RenderConfig,
    camera_position: Point<CartesianChart>,
) -> Result<Scene<'a, G>, RaytracerError> {
    let camera_position = from_cartesian_view(&camera_position);
    let momentum = resolve_camera_velocity(geometry, &camera_position, &config.camera_velocity)?;
    assert_future_directed(
        "HyperSphere camera four-velocity",
        geometry,
        &camera_position,
        &momentum,
    )?;
    create_scene(geometry, camera_position, momentum, opts, config.clone())
}

impl RenderableGeometry for HyperSphere {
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
        render_spherical(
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
        render_spherical_ray(self, row, col, opts, config, camera_position, write)
    }

    /// `direction` is a spatial direction in the Cartesian view, the north chart's coordinate
    /// directions.
    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        render_spherical_ray_at(self, position, direction, opts, write)
    }
}

/// A spherical closed universe renders like the 3-sphere, from a camera inside the domain.
impl RenderableGeometry for QuotientSpace<HyperSphere> {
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
        self.check_inside("camera position", &from_cartesian_view(&camera_position))?;
        render_spherical(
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
        self.check_inside("camera position", &from_cartesian_view(&camera_position))?;
        render_spherical_ray(self, row, col, opts, config, camera_position, write)
    }

    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        self.check_inside("render_ray_at position", &from_cartesian_view(&position))?;
        render_spherical_ray_at(self, position, direction, opts, write)
    }
}

fn render_spherical<G: Geometry<Chart = StereographicChart>>(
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

fn render_spherical_ray<G: Geometry<Chart = StereographicChart>>(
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

fn render_spherical_ray_at<G: Geometry<Chart = StereographicChart>>(
    geometry: &G,
    position: Point<CartesianChart>,
    direction: FourVector<CartesianChart>,
    opts: GlobalOpts,
    write: &mut dyn Write,
) -> Result<(), RaytracerError> {
    let north = StereographicChart::WithNorthPole;
    let at = StereographicChart::point_from_cartesian(north, &position);
    let spatial = FourVector::new(0.0, direction[1], direction[2], direction[3], at);
    let norm = (-geometry.inner_product(&at, &spatial, &spatial)).sqrt();
    if !(norm.is_finite() && norm > 0.0) {
        return Err(RaytracerError::InvalidConfiguration(
            "render_ray_at direction must have a non-zero finite spatial part.".to_string(),
        ));
    }
    let momentum = FourVector::new(norm, direction[1], direction[2], direction[3], at);
    let position = from_cartesian_view(&position);
    let momentum = north.transition_four_vector(&momentum, position.chart);
    assert_future_directed(
        "HyperSphere render_ray_at momentum",
        geometry,
        &position,
        &momentum,
    )?;

    integrate_and_save_ray(geometry, position, momentum, opts, write)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::cli::App;
    use crate::geometry::spacetimes::hypersphere::unit_embedding;
    use crate::rendering::integration::integrator::StopReason;
    use clap::Parser;
    use nalgebra::Vector4;
    use std::f64::consts::PI;

    const RADIUS: f64 = 1.5;

    fn scene_config() -> RenderConfig {
        toml::from_str(&format!(
            "celestial_temperature = 0.0\n\
             objects = []\n\
             [celestial_texture.BlackBody]\n\
             beaming_exponent = 0.0\n\
             [geometry_type.HyperSphere]\n\
             radius = {RADIUS}\n"
        ))
        .unwrap()
    }

    fn opts(args: &[&str]) -> GlobalOpts {
        let mut all = vec!["gr_raytracer"];
        all.extend_from_slice(args);
        all.push("render");
        App::try_parse_from(all).unwrap().global_opts
    }

    #[test]
    fn camera_positions_in_the_cartesian_view_pick_the_best_chart() {
        let north = from_cartesian_view(&Point::new_cartesian(0.0, 0.3, -1.2, 1.0));
        assert_eq!(north.chart, StereographicChart::WithNorthPole);
        let far = Point::new_cartesian(0.0, 3.0, -1.0, 2.0);
        let south = from_cartesian_view(&far);
        assert_eq!(south.chart, StereographicChart::WithSouthPole);
        assert!((south.to_cartesian().vector - far.vector).norm() < 1e-12);
        // The north pole is the origin of the view, the equator the unit sphere.
        let pole = unit_embedding(&from_cartesian_view(&Point::new_cartesian(
            0.0, 0.0, 0.0, 0.0,
        )));
        assert!((pole - Vector4::new(1.0, 0.0, 0.0, 0.0)).norm() < 1e-15);
        let equator = unit_embedding(&from_cartesian_view(&Point::new_cartesian(
            0.0, 0.0, 1.0, 0.0,
        )));
        assert!((equator - Vector4::new(0.0, 0.0, 1.0, 0.0)).norm() < 1e-15);
    }

    /// The camera works in both charts: its tetrad is orthonormal (`Camera::new` checks it) and
    /// the centre pixel's ray, along the camera's e_z, runs once around a great circle back to
    /// the camera, where the closed-orbit test stops it.
    #[test]
    fn centre_rays_loop_once_around_the_sphere_from_either_chart() {
        let geometry = HyperSphere { radius: RADIUS };
        for camera in [
            Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
            Point::new_cartesian(0.0, 0.2, -0.4, 0.3),
            Point::new_cartesian(0.0, 2.5, 1.0, -0.5),
        ] {
            let scene = create_scene_internal(
                &geometry,
                opts(&["--width=11", "--height=11"]),
                &scene_config(),
                camera,
            )
            .unwrap();
            let ray = scene.camera.get_ray_for(5, 5);
            let (steps, stop) = scene.integrate_ray(&ray).unwrap();
            assert_eq!(stop, Some(StopReason::ClosedOrbitDetected));
            let switches = steps
                .steps
                .windows(2)
                .filter(|pair| pair[0].x.chart != pair[1].x.chart)
                .count();
            assert_eq!(switches, 2, "{camera:?}");

            let last = steps.steps.last().unwrap();
            let overshoot = -last.x[0] / RADIUS - 2.0 * PI;
            assert!((0.0..0.5).contains(&overshoot));
            let start = unit_embedding(&ray.position);
            let distance = (unit_embedding(&last.x) - start).norm();
            assert!(
                (distance - 2.0 * (overshoot / 2.0).sin()).abs() < 1e-6,
                "{camera:?}: {distance} after overshooting by {overshoot}"
            );
        }
    }

    /// The camera at the north pole looks along +z of the Cartesian view.
    #[test]
    fn the_default_view_at_the_north_pole_is_along_z() {
        let geometry = HyperSphere { radius: RADIUS };
        let scene = create_scene_internal(
            &geometry,
            opts(&["--width=11", "--height=11"]),
            &scene_config(),
            Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
        )
        .unwrap();
        let ray = scene.camera.get_ray_for(5, 5);
        let direction = ray.momentum.to_cartesian();
        assert!(direction[1].abs() < 1e-12 && direction[2].abs() < 1e-12);
        assert!(direction[3] > 0.0);
    }

    #[test]
    fn render_ray_at_follows_the_great_circle_from_the_north_into_the_south_chart() {
        let geometry = HyperSphere { radius: RADIUS };
        let position = Point::new_cartesian(0.0, 0.1, 0.0, 0.0);
        let direction = FourVector::new(0.0, 1.0, 0.0, 0.0, position);
        let mut output = Vec::new();
        geometry
            .render_ray_at(
                position,
                direction,
                opts(&["--max-steps=2000"]),
                &mut output,
            )
            .unwrap();
        let csv = String::from_utf8(output).unwrap();
        // The Cartesian view of the ray runs out along +x, through infinity and back in from -x.
        let xs: Vec<f64> = csv
            .lines()
            .skip(1)
            .filter_map(|line| line.split(',').nth(3)?.parse().ok())
            .collect();
        assert!(xs.iter().any(|x| *x > 2.0) && xs.iter().any(|x| *x < -2.0));
    }
}
