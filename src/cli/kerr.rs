use crate::cli::cli::GlobalOpts;
use crate::cli::shared::{
    assert_future_directed, create_scene, integrate_and_save_ray, render, resolve_camera_velocity,
};
use crate::configuration::RenderConfig;
use crate::geometry::atlases::kerr::KerrChart;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::{Geometry, InnerProduct, RenderableGeometry};
use crate::geometry::point::Point;
use crate::geometry::spacetimes::kerr::Kerr;
use crate::rendering::error::RaytracerError;
use crate::rendering::light::color::ToneMappingMethod;
use crate::rendering::raytracer;
use crate::rendering::scene::Scene;
use log::info;
use std::io::Write;

fn create_scene_internal<'a>(
    geometry: &'a Kerr,
    opts: GlobalOpts,
    config: &RenderConfig,
    camera_position: Point<CartesianChart>,
) -> Result<Scene<'a, Kerr>, RaytracerError> {
    let camera_position =
        KerrChart::point_from_cartesian(geometry.kerr_schild_chart(), &camera_position);
    let momentum = resolve_camera_velocity(geometry, &camera_position, &config.camera_velocity)?;
    assert_future_directed(
        "Kerr camera four-velocity",
        geometry,
        &camera_position,
        &momentum,
    )?;
    create_scene(geometry, camera_position, momentum, opts, config.clone())
}

impl RenderableGeometry for Kerr {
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
        let tone_mapping = opts.tone_mapping;
        let exposure = opts.exposure;
        let verify_accuracy = opts.verify_accuracy;
        let scene = create_scene_internal(self, opts, &config, camera_position)?;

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

    fn render_ray(
        &self,
        row: i64,
        col: i64,
        opts: GlobalOpts,
        config: RenderConfig,
        camera_position: Point<CartesianChart>,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        let scene = create_scene_internal(self, opts, &config, camera_position)?;

        let raytracer = raytracer::Raytracer::new(scene, ToneMappingMethod::default(), 1.0);
        let (integrated_ray, stop_reason) = raytracer.integrate_ray_at_point(row, col)?;
        info!("Stop reason: {:?}", stop_reason);
        integrated_ray.save(write)?;
        Ok(())
    }

    fn render_ray_at(
        &self,
        position: Point<CartesianChart>,
        direction: FourVector<CartesianChart>,
        opts: GlobalOpts,
        write: &mut dyn Write,
    ) -> Result<(), RaytracerError> {
        let position = KerrChart::point_from_cartesian(self.kerr_schild_chart(), &position);
        let tetrad = self.get_tetrad_at(&position);
        info!("Tetrad at position {:?}: {}", position, tetrad);

        let space_part =
            tetrad.x * direction[1] + tetrad.y * direction[2] + tetrad.z * direction[3];
        let norm_space_part = self
            .inner_product(&position, &space_part, &space_part)
            .sqrt();

        let momentum = tetrad.t * 1.0
            + tetrad.x * direction[1] / norm_space_part
            + tetrad.y * direction[2] / norm_space_part
            + tetrad.z * direction[3] / norm_space_part;
        assert_future_directed("Kerr render_ray_at momentum", self, &position, &momentum)?;

        integrate_and_save_ray(self, position, momentum, opts, write)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::cli::GlobalOpts;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::point::Point;
    use crate::rendering::light::color::ToneMappingMethod;
    use std::f64::consts::PI;
    use std::io::BufWriter;

    #[test]
    fn test_render_kerr_ray_at() {
        let position = Point::new_cartesian(0.0, 0.0, 4.0, -18.0);
        let direction = FourVector::new(0.0, 0.0, 1.0, 0.0, position);
        let radius = 1.0;
        let a = 0.5;
        let horizon_epsilon = 1e-5;
        let opts = GlobalOpts {
            exposure: 1.0,
            width: 400,
            max_steps: 10,
            max_radius: 20.0,
            step_size: 0.01,
            epsilon: 1e-5,
            height: 400,
            phi: 0.0,
            theta: PI / 2.0,
            psi: PI / 2.0,
            fov: 90.0,
            camera_position: vec![],
            tone_mapping: ToneMappingMethod::Reinhard,
            show_sampling_mask: false,
            sampling_mask_color: crate::rendering::light::color::Color::new(255, 0, 255, 255),
            curved_star_membership: false,
            verify_accuracy: 0,
        };
        let geometry = Kerr::new(radius, a, horizon_epsilon);
        let mut output_buffer = BufWriter::new(Vec::new());
        geometry
            .render_ray_at(position, direction, opts.clone(), &mut output_buffer)
            .expect("Failed to render kerr ray");
        let output = std::str::from_utf8(output_buffer.get_ref()).unwrap();
        let lines = output.split("\n").collect::<Vec<&str>>();

        assert_eq!(
            lines.len(),
            12,
            "Expected 12 lines in output, got {}",
            lines.len()
        );
        assert_eq!(
            lines[0], "i,t,tau,x,y,z",
            "First line does not match expected output"
        );
    }
}
