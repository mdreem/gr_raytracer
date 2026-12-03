use crate::cli::cli::GlobalOpts;
use crate::configuration::{HomeChartConfig, RenderConfig, TextureConfig};
use crate::geometry::atlases::Atlas;
use crate::geometry::atlases::kerr::KerrChart;
use crate::geometry::atlases::poincare_ball::PoincareBallChart;
use crate::geometry::atlases::spherical::SphericalChart;
use crate::geometry::atlases::stereographic::StereographicChart;
use crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData;
use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::coordinates::kerr_schild::KerrSchildData;
use crate::geometry::coordinates::spherical::RotatedSpherical;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::rendering::camera::Camera;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::IntegrationConfiguration;
use crate::rendering::light::color::{CIETristimulus, Color, ToneMappingMethod};
use crate::rendering::light::temperature::{ConstantTemperatureComputer, TemperatureComputer};
use crate::rendering::raytracer;
use crate::rendering::raytracer::accuracy::AccuracyReport;
use crate::rendering::raytracer::shadow_check::ShadowCheckReport;
use crate::rendering::scene::Scene;
use crate::rendering::stars::star_catalog::StarCatalog;
use crate::rendering::texture::{
    BlackBodyMapper, CheckerMapper, TextureData, TextureMapHandle, TextureMapperFactory,
};
use crate::scene_objects::obj::{self, ObjTriangle};
use crate::scene_objects::objects::Objects;
use crate::scene_objects::triangle_validation::{self, DEFAULT_FLATNESS_TOLERANCE};
use crate::scene_objects::triangles::{Triangle, TriangleMesh};
use crate::{configuration, scene_objects};
use log::{debug, info, warn};
use nalgebra::Vector3;
use std::io::Write;
use std::sync::Arc;

fn assert_directed<G: Geometry>(
    context: &str,
    geometry: &G,
    position: &Point<G::Chart>,
    four_vector: &FourVector<G::Chart>,
    expected_sign: f64,
) -> Result<(), RaytracerError> {
    let t = four_vector[0];
    let tetrad_t = geometry.get_tetrad_at(position).t;
    let orientation =
        geometry.signature()[0] * geometry.inner_product(position, &tetrad_t, four_vector);
    if !(t.is_finite() && expected_sign * orientation > 0.0) {
        return Err(RaytracerError::InvalidConfiguration(format!(
            "{} has wrong time orientation (orientation={} with t={}).",
            context, orientation, t
        )));
    }
    Ok(())
}

/// Resolve the camera four-velocity from the scene configuration.
///
/// `Explicit` is normalization-checked here so a bad vector fails as a clear
/// config error rather than an opaque downstream tetrad failure;
/// `StaticObserver`/`Zamo` are normalized by construction.
pub fn resolve_camera_velocity<G: Geometry>(
    geometry: &G,
    position: &Point<G::Chart>,
    config: &configuration::CameraVelocityConfig,
) -> Result<FourVector<G::Chart>, RaytracerError> {
    geometry.validate_camera_position(position)?;
    match config {
        configuration::CameraVelocityConfig::StaticObserver => {
            Ok(geometry.get_stationary_velocity_at(position))
        }
        configuration::CameraVelocityConfig::Zamo => Ok(geometry.get_zamo_velocity_at(position)),
        configuration::CameraVelocityConfig::Explicit { components } => {
            let velocity = FourVector::new(
                components[0],
                components[1],
                components[2],
                components[3],
                *position,
            );
            let norm = geometry.inner_product(position, &velocity, &velocity);
            let expected = geometry.signature()[0];
            if (norm - expected).abs() > 1e-6 {
                return Err(RaytracerError::InvalidConfiguration(format!(
                    "Explicit camera_velocity {:?} is not normalized: u.u = {} (expected {}).",
                    components, norm, expected
                )));
            }
            Ok(velocity)
        }
    }
}

pub fn assert_future_directed<G: Geometry>(
    context: &str,
    geometry: &G,
    position: &Point<G::Chart>,
    four_vector: &FourVector<G::Chart>,
) -> Result<(), RaytracerError> {
    assert_directed(context, geometry, position, four_vector, 1.0)
}

/// What a render produced besides the image, for the `<filename>.render.toml` report.
#[derive(Debug, Clone, Default)]
pub struct RenderReport {
    pub accuracy: Option<AccuracyReport>,
    pub shadow: Option<ShadowCheckReport>,
}

pub fn render<G: Geometry>(
    scene: Scene<G>,
    filename: String,
    tone_mapping: ToneMappingMethod,
    exposure: f64,
    verify_accuracy: usize,
    from_row: Option<u32>,
    from_col: Option<u32>,
    to_row: Option<u32>,
    to_col: Option<u32>,
) -> Result<RenderReport, RaytracerError> {
    if !(exposure.is_finite() && exposure > 0.0) {
        return Err(RaytracerError::InvalidConfiguration(format!(
            "exposure must be a positive finite number, got {exposure}"
        )));
    }
    let raytracer = raytracer::Raytracer::new(scene, tone_mapping, exposure);
    let (from_row, from_col) = (from_row.unwrap_or(0), from_col.unwrap_or(0));
    let to_row = to_row.unwrap_or(raytracer.scene.camera.rows as u32);
    let to_col = to_col.unwrap_or(raytracer.scene.camera.columns as u32);
    let outcome = raytracer.render_section(from_row, from_col, to_row, to_col, filename)?;
    let shadow = raytracer.check_shadow(from_row, from_col, to_row, to_col, &outcome.stop_reasons);
    let accuracy = (verify_accuracy > 0)
        .then(|| {
            raytracer.check_accuracy(
                from_row,
                from_col,
                to_row,
                to_col,
                &outcome.luminance,
                verify_accuracy,
            )
        })
        .transpose()?;
    Ok(RenderReport { accuracy, shadow })
}

/// The same point in the chart of its atlas best suited there, so that e.g. a camera on a
/// spherical chart's polar axis gets a regular tetrad.
pub fn in_best_chart<C: Atlas>(position: &Point<C>) -> Point<C> {
    position
        .chart
        .transition_point(position, position.chart.best_chart(position))
}

pub fn integrate_and_save_ray<G: Geometry>(
    geometry: &G,
    position: Point<G::Chart>,
    momentum: FourVector<G::Chart>,
    opts: GlobalOpts,
    write: &mut dyn Write,
) -> Result<(), RaytracerError> {
    let ray = crate::rendering::ray::Ray::new(0, 0, position, momentum);

    let integration_configuration = IntegrationConfiguration::new(
        opts.max_steps,
        opts.max_radius,
        opts.step_size,
        opts.epsilon,
    );
    let integrator = crate::rendering::integration::integrator::Integrator::new(
        geometry,
        integration_configuration,
    );

    let (integrated_ray, stop_reason) = integrator.integrate(&ray)?;
    log::info!("Stop reason: {:?}", stop_reason);
    integrated_ray.save(write)?;
    Ok(())
}

/// Charts that a scene file can name as an object's home chart.
pub trait NamedChart: GeometryChart {
    /// The chart of this atlas that `config` names, if it has one. `reference` is any chart of
    /// the atlas and supplies its parameters, such as the spin.
    fn named(config: &HomeChartConfig, reference: Self) -> Option<Self>;
    /// The home chart `Automatic` picks for a triangle with this centroid: by default the chart
    /// the integrator uses there.
    fn automatic<G: Geometry<Chart = Self>>(geometry: &G, centroid: &Point<Self>) -> Self {
        geometry.integration_chart(centroid)
    }
}

impl NamedChart for CartesianChart {
    fn named(config: &HomeChartConfig, _reference: Self) -> Option<Self> {
        matches!(config, HomeChartConfig::Cartesian).then_some(CartesianChart::Cartesian)
    }
}

impl NamedChart for SphericalChart {
    fn named(config: &HomeChartConfig, _reference: Self) -> Option<Self> {
        match config {
            HomeChartConfig::Spherical { rotation } => {
                Some(SphericalChart::Rotated(RotatedSpherical {
                    rotation: *rotation,
                }))
            }
            _ => None,
        }
    }
}

impl NamedChart for StereographicChart {
    fn named(config: &HomeChartConfig, _reference: Self) -> Option<Self> {
        match config {
            HomeChartConfig::StereographicNorth => Some(StereographicChart::WithNorthPole),
            HomeChartConfig::StereographicSouth => Some(StereographicChart::WithSouthPole),
            _ => None,
        }
    }

    /// The chart whose origin is nearer, so that the conformal factor is at least 1 over the
    /// triangle and coordinate-flat triangles deviate least from geodesic ones. Unlike the
    /// integrator's choice it does not depend on the chart the camera is in.
    fn automatic<G: Geometry<Chart = Self>>(_geometry: &G, centroid: &Point<Self>) -> Self {
        if centroid.get_spatial_vector_cartesian().norm_squared() <= 1.0 {
            StereographicChart::WithNorthPole
        } else {
            StereographicChart::WithSouthPole
        }
    }
}

/// The Poincare ball is hyperbolic space's only chart, so the automatic home chart is the only
/// one; no configuration names it.
impl NamedChart for PoincareBallChart {
    fn named(_config: &HomeChartConfig, _reference: Self) -> Option<Self> {
        None
    }
}

impl NamedChart for KerrChart {
    fn named(config: &HomeChartConfig, reference: Self) -> Option<Self> {
        let (a, r_s) = match reference {
            KerrChart::BoyerLindquist(BoyerLindquistData { a, r_s })
            | KerrChart::KerrSchild(KerrSchildData { a, r_s }) => (a, r_s),
        };
        match config {
            HomeChartConfig::BoyerLindquist => {
                Some(KerrChart::BoyerLindquist(BoyerLindquistData { a, r_s }))
            }
            HomeChartConfig::KerrSchild => Some(KerrChart::KerrSchild(KerrSchildData { a, r_s })),
            _ => None,
        }
    }
}

/// A configured triangle in its home chart.
fn triangle_from_config<G: Geometry>(
    geometry: &G,
    reference: G::Chart,
    vertices: [(f64, f64, f64); 3],
    uvs: Option<[(f64, f64); 3]>,
    home_chart_config: &HomeChartConfig,
) -> Result<Triangle<G::Chart>, RaytracerError>
where
    G::Chart: NamedChart,
{
    let vertices = vertices.map(|(x, y, z)| Point::new_cartesian(0.0, x, y, z));
    let chart = home_chart(geometry, home_chart_config, reference, &vertices)?;
    let mut triangle = Triangle::new(vertices.map(|v| G::Chart::point_from_cartesian(chart, &v)))
        .map_err(RaytracerError::InvalidConfiguration)?;
    if let Some(uvs) = uvs {
        triangle = triangle.with_uvs(uvs.map(|(u, v)| [u, v]));
    }
    debug!(
        "Adding triangle {:?} in {:?}",
        vertices.map(|v| v.get_spatial_vector_cartesian()),
        chart
    );
    Ok(triangle)
}

/// The material and home chart shared by the triangles of one mesh.
struct TriangleGroup<C: GeometryChart> {
    home_chart: C,
    texture: TextureConfig,
    temperature: f64,
}

/// The triangles of a scene, in configuration order, for validation and then grouping into
/// meshes: those sharing a home chart and a material form one mesh, so that each segment is
/// transitioned into a home chart only once.
struct ConfiguredTriangles<C: GeometryChart> {
    /// Each triangle with its flatness tolerance.
    triangles: Vec<(Triangle<C>, f64)>,
    /// Index into `groups` for each triangle.
    group_of: Vec<usize>,
    groups: Vec<TriangleGroup<C>>,
}

impl<C: GeometryChart> ConfiguredTriangles<C> {
    fn new() -> Self {
        ConfiguredTriangles {
            triangles: Vec::new(),
            group_of: Vec::new(),
            groups: Vec::new(),
        }
    }

    fn push(
        &mut self,
        triangle: Triangle<C>,
        tolerance: f64,
        texture: &TextureConfig,
        temperature: f64,
    ) {
        let chart = triangle.home_chart();
        let group = self.groups.iter().position(|group| {
            group.home_chart == chart
                && group.texture == *texture
                && group.temperature == temperature
        });
        let group = group.unwrap_or_else(|| {
            self.groups.push(TriangleGroup {
                home_chart: chart,
                texture: texture.clone(),
                temperature,
            });
            self.groups.len() - 1
        });
        self.triangles.push((triangle, tolerance));
        self.group_of.push(group);
    }

    /// The meshes: each group with its triangles.
    fn into_meshes(self) -> Vec<(TriangleGroup<C>, Vec<Triangle<C>>)> {
        let mut meshes: Vec<_> = self
            .groups
            .into_iter()
            .map(|group| (group, Vec::new()))
            .collect();
        for ((triangle, _), group) in self.triangles.into_iter().zip(self.group_of) {
            meshes[group].1.push(triangle);
        }
        meshes
    }
}

/// The home chart a triangle's configuration asks for, in `geometry`'s atlas.
fn home_chart<G: Geometry>(
    geometry: &G,
    config: &HomeChartConfig,
    reference: G::Chart,
    vertices: &[Point<CartesianChart>; 3],
) -> Result<G::Chart, RaytracerError>
where
    G::Chart: NamedChart,
{
    match config {
        HomeChartConfig::Automatic => {
            let centroid = (vertices[0].vector + vertices[1].vector + vertices[2].vector) / 3.0;
            let centroid = G::Chart::point_from_cartesian(
                reference,
                &Point::new_from_vector(centroid, CartesianChart::Cartesian),
            );
            Ok(G::Chart::automatic(geometry, &centroid))
        }
        named => G::Chart::named(named, reference).ok_or_else(|| {
            RaytracerError::InvalidConfiguration(format!(
                "Triangle home_chart {named:?} is not a chart of this geometry."
            ))
        }),
    }
}

pub fn create_scene<G: Geometry>(
    geometry: &G,
    camera_position: Point<G::Chart>,
    camera_momentum: FourVector<G::Chart>,
    opts: GlobalOpts,
    config: RenderConfig,
) -> Result<Scene<'_, G>, RaytracerError>
where
    G::Chart: NamedChart,
{
    config
        .adaptive_sampling
        .validate()
        .map_err(RaytracerError::InvalidConfiguration)?;
    if let Some(star_catalog) = &config.star_catalog {
        star_catalog
            .validate()
            .map_err(RaytracerError::InvalidConfiguration)?;
    }
    let adaptive_sampling = config.adaptive_sampling.clone();
    let sampling_mask_color = opts
        .show_sampling_mask
        .then(|| CIETristimulus::from_color(&opts.sampling_mask_color));

    let integration_configuration = IntegrationConfiguration::new(
        opts.max_steps,
        opts.max_radius,
        opts.step_size,
        opts.epsilon,
    );

    let mut texture_mapper_factory = TextureMapperFactory::new();

    let texture_mapper_celestial =
        get_texture_mapper(&mut texture_mapper_factory, config.celestial_texture)?;

    let camera = Camera::new(
        camera_position,
        camera_momentum,
        // The camera's alpha is half the edge-to-edge angle.
        opts.fov.to_radians() / 2.0,
        opts.height,
        opts.width,
        opts.phi,
        opts.theta,
        opts.psi,
        geometry,
    )
    .map_err(RaytracerError::CameraError)?;

    let texture_data = TextureData {
        celestial_map: texture_mapper_celestial,
    };

    // Load the  Gaia star catalogue.
    let (
        star_catalog,
        star_flux_scale,
        winding_spread_threshold,
        max_subdivision_depth,
        curved_star_membership_config,
        magnification_cap_config,
    ) = match config.star_catalog {
        Some(catalog_config) => {
            let sky_rotation = match &catalog_config.rotation {
                Some(rotation) => Some(
                    rotation
                        .rotation()
                        .map_err(RaytracerError::InvalidConfiguration)?,
                ),
                None => None,
            };
            let catalog = StarCatalog::load_parquet_rotated(&catalog_config.path, sky_rotation)
                .map_err(|error| {
                    RaytracerError::InvalidConfiguration(format!(
                        "Failed to load star catalog {:?}: {}",
                        catalog_config.path, error
                    ))
                })?;
            debug!(
                "Loaded {} stars from {}{}",
                catalog.len(),
                catalog_config.path,
                if sky_rotation.is_some() {
                    " (celestial sphere rotated)"
                } else {
                    ""
                }
            );
            (
                Some(catalog),
                catalog_config.flux_scale,
                catalog_config.winding_spread_threshold,
                catalog_config.max_subdivision_depth,
                catalog_config.curved_star_membership,
                catalog_config.magnification_cap,
            )
        }
        None => (None, 1.0, std::f64::consts::PI, 6, false, None),
    };

    let mut objects = Objects::new(geometry);
    let mut configured_triangles = ConfiguredTriangles::new();
    for object in config.objects {
        match object {
            configuration::ObjectsConfig::Sphere {
                radius,
                position,
                texture,
                temperature,
            } => {
                debug!(
                    "Adding sphere with radius: {} at ({},{},{})",
                    radius, position.0, position.1, position.2
                );
                let texture_mapper_sphere =
                    get_texture_mapper(&mut texture_mapper_factory, texture)?;

                warn_if_outside_domain(geometry, camera_position.chart, radius, position);
                let sphere = scene_objects::sphere::Sphere::new(
                    radius,
                    texture_mapper_sphere,
                    Point::new_cartesian(0.0, position.0, position.1, position.2),
                    temperature,
                );
                objects.add_object(Box::new(sphere));
            }
            configuration::ObjectsConfig::Disc {
                inner_radius,
                outer_radius,
                texture,
                temperature,
                flux_scale,
            } => {
                debug!(
                    "Adding disc with inner radius: {}, outer radius: {}",
                    inner_radius, outer_radius
                );
                // Only a BlackBody-textured disc consumes the physical
                // Novikov-Thorne temperature profile; bitmap/checker discs
                // ignore temperature, and the NT calibration does not exist
                // past extremal spin (naked-singularity scenes, a > M).
                let physical_temperature = matches!(texture, TextureConfig::BlackBody { .. });
                let texture_mapper_disc = get_texture_mapper(&mut texture_mapper_factory, texture)?;
                let temperature_computer: Box<dyn TemperatureComputer> = if physical_temperature {
                    geometry.get_temperature_computer(temperature, inner_radius, outer_radius)?
                } else {
                    Box::new(ConstantTemperatureComputer::new(temperature))
                };
                let disc = scene_objects::disc::Disc::new(
                    inner_radius,
                    outer_radius,
                    texture_mapper_disc,
                    temperature_computer,
                    flux_scale,
                );
                objects.add_object(Box::new(disc));
            }
            configuration::ObjectsConfig::VolumetricDisc {
                inner_radius,
                outer_radius,
                texture,
                temperature,
                axis,
                num_octaves,
                perlin_seed,
                max_steps,
                step_size,
                thickness,
                density_multiplier,
                brightness_reference_temperature,
                absorption,
                scattering,
                noise_scale,
                noise_offset,
                flux_scale,
            } => {
                if outer_radius <= inner_radius {
                    return Err(RaytracerError::InvalidConfiguration(format!(
                        "VolumetricDisc requires outer_radius > inner_radius (got outer_radius={}, inner_radius={}).",
                        outer_radius, inner_radius
                    )));
                }
                if thickness <= 0.0 {
                    return Err(RaytracerError::InvalidConfiguration(format!(
                        "VolumetricDisc requires thickness > 0 (got thickness={}).",
                        thickness
                    )));
                }
                if max_steps == 0 {
                    return Err(RaytracerError::InvalidConfiguration(
                        "VolumetricDisc requires max_steps > 0 (got max_steps=0).".to_string(),
                    ));
                }
                if step_size <= 0.0 {
                    return Err(RaytracerError::InvalidConfiguration(format!(
                        "VolumetricDisc requires step_size > 0 (got step_size={}).",
                        step_size
                    )));
                }
                if let Some(reference) = brightness_reference_temperature {
                    if !reference.is_finite() || reference <= 0.0 {
                        return Err(RaytracerError::InvalidConfiguration(format!(
                            "VolumetricDisc requires brightness_reference_temperature to be finite and > 0 when supplied (got {reference})."
                        )));
                    }
                }
                if absorption < 0.0 {
                    return Err(RaytracerError::InvalidConfiguration(format!(
                        "VolumetricDisc requires absorption >= 0 (got absorption={}).",
                        absorption
                    )));
                }
                if scattering < 0.0 {
                    return Err(RaytracerError::InvalidConfiguration(format!(
                        "VolumetricDisc requires scattering >= 0 (got scattering={}).",
                        scattering
                    )));
                }

                debug!(
                    "Adding volumetric disc with inner radius: {}, outer radius: {}",
                    inner_radius, outer_radius
                );
                let physical_temperature = matches!(texture, TextureConfig::BlackBody { .. });
                let texture_mapper_disc = get_texture_mapper(&mut texture_mapper_factory, texture)?;
                let temperature_computer: Box<dyn TemperatureComputer> = if physical_temperature {
                    geometry.get_temperature_computer(temperature, inner_radius, outer_radius)?
                } else {
                    Box::new(ConstantTemperatureComputer::new(temperature))
                };
                let axis = axis
                    .map(|(x, y, z)| Vector3::new(x, y, z))
                    .unwrap_or(Vector3::new(0.0, 0.0, 1.0));
                let disc = scene_objects::volumetric_disc::VolumetricDisc::new(
                    inner_radius,
                    outer_radius,
                    texture_mapper_disc,
                    temperature_computer,
                    axis,
                    num_octaves,
                    perlin_seed.unwrap_or(1),
                    max_steps,
                    step_size,
                    thickness,
                    density_multiplier,
                    brightness_reference_temperature,
                    absorption,
                    scattering,
                    Vector3::new(noise_scale.0, noise_scale.1, noise_scale.2),
                    noise_offset,
                )
                .with_flux_scale(flux_scale);
                objects.add_object(Box::new(disc));
            }
            configuration::ObjectsConfig::Triangle {
                vertices,
                uvs,
                home_chart: home_chart_config,
                texture,
                temperature,
                flatness_tolerance,
            } => {
                let triangle = triangle_from_config(
                    geometry,
                    camera_position.chart,
                    vertices,
                    uvs,
                    &home_chart_config,
                )?;
                configured_triangles.push(
                    triangle,
                    flatness_tolerance.unwrap_or(DEFAULT_FLATNESS_TOLERANCE),
                    &texture,
                    temperature,
                );
            }
            configuration::ObjectsConfig::TriangleMesh {
                path,
                home_chart: home_chart_config,
                texture,
                temperature,
                flatness_tolerance,
            } => {
                let triangles = obj::load(&path).map_err(RaytracerError::InvalidConfiguration)?;
                info!("Loaded {} triangles from {}", triangles.len(), path);
                for (index, ObjTriangle { vertices, uvs }) in triangles.into_iter().enumerate() {
                    let triangle = triangle_from_config(
                        geometry,
                        camera_position.chart,
                        vertices,
                        uvs,
                        &home_chart_config,
                    )
                    .map_err(|e| {
                        RaytracerError::InvalidConfiguration(format!(
                            "triangle {index} of {path:?}: {e}"
                        ))
                    })?;
                    configured_triangles.push(
                        triangle,
                        flatness_tolerance.unwrap_or(DEFAULT_FLATNESS_TOLERANCE),
                        &texture,
                        temperature,
                    );
                }
            }
        }
    }
    let validation = triangle_validation::validate(geometry, &configured_triangles.triangles);
    validation.log();
    for (group, triangles) in configured_triangles.into_meshes() {
        debug!(
            "Adding a mesh of {} triangles in {:?}",
            triangles.len(),
            group.home_chart
        );
        let texture_mapper = get_texture_mapper(&mut texture_mapper_factory, group.texture)?;
        let mesh = TriangleMesh::new(triangles, texture_mapper, group.temperature)
            .map_err(RaytracerError::InvalidConfiguration)?;
        objects.add_object(Box::new(mesh));
    }

    let mut scene = Scene::new(
        integration_configuration,
        objects,
        texture_data,
        geometry,
        camera,
        false,
        config.celestial_temperature,
    )
    .with_sampling_options(adaptive_sampling, sampling_mask_color)
    .with_star_catalog(
        star_catalog,
        star_flux_scale,
        winding_spread_threshold,
        max_subdivision_depth,
    );
    // Enabled by either the per-scene TOML flag or the CLI override.
    scene.curved_star_membership = opts.curved_star_membership || curved_star_membership_config;
    scene.star_magnification_cap = magnification_cap_config.unwrap_or(f64::INFINITY);
    scene.wrap_fade = config.wrap_fade.unwrap_or(1.0);
    Ok(scene)
}

/// In a quotient space, warn if a sphere reaches outside the fundamental domain, checked at 26
/// points of its surface: rays meet copies of it only in the copies of the domain they pass
/// through (see `triangle_validation`).
fn warn_if_outside_domain<G: Geometry>(
    geometry: &G,
    chart: G::Chart,
    radius: f64,
    (x, y, z): (f64, f64, f64),
) {
    let Some(quotient) = geometry.quotient() else {
        return;
    };
    let mut outside: f64 = 0.0;
    for i in -1..=1 {
        for j in -1..=1 {
            for k in -1..=1 {
                let direction = Vector3::new(i as f64, j as f64, k as f64);
                if direction == Vector3::zeros() {
                    continue;
                }
                let p = Vector3::new(x, y, z) + radius * direction.normalize();
                let point = G::Chart::point_from_cartesian(
                    chart,
                    &Point::new_cartesian(0.0, p.x, p.y, p.z),
                );
                outside = outside.max(-quotient.domain().depth(&quotient.embed(&point)));
            }
        }
    }
    if outside > 0.0 {
        warn!(
            "The sphere of radius {radius} at ({x}, {y}, {z}) reaches outside the fundamental \
             domain of the quotient space (by {outside:.3e}); near the domain's edges some of \
             its copies are missed: move it inside"
        );
    }
}

fn get_texture_mapper(
    texture_mapper_factory: &mut TextureMapperFactory,
    texture: TextureConfig,
) -> Result<TextureMapHandle, RaytracerError> {
    let texture_mapper_sphere = match texture {
        TextureConfig::Bitmap {
            beaming_exponent,
            path,
        } => texture_mapper_factory.get_texture_mapper(beaming_exponent, path)?,
        TextureConfig::Checker {
            beaming_exponent,
            width,
            height,
            color1,
            color2,
        } => Arc::new(CheckerMapper::new(
            beaming_exponent,
            width,
            height,
            Color::new(color1.0, color1.1, color1.2, 255),
            Color::new(color2.0, color2.1, color2.2, 255),
        )),
        TextureConfig::BlackBody { beaming_exponent } => {
            Arc::new(BlackBodyMapper::new(beaming_exponent))
        }
    };
    Ok(texture_mapper_sphere)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::geometry::spacetimes::kerr::Kerr;
    use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
    use std::f64::consts::PI;

    #[test]
    fn gr5_optional_reference_parses_builds_and_validates() {
        use crate::cli::cli::App;
        use clap::Parser;
        let template = include_str!("../../scene-definitions/schwarzschild-volumetric-stony.toml");
        for (setting, valid) in [
            ("", true),
            ("900.0", true),
            ("0.0", false),
            ("-1.0", false),
            ("nan", false),
            ("inf", false),
            ("-inf", false),
        ] {
            let replacement = if setting.is_empty() {
                String::new()
            } else {
                format!("brightness_reference_temperature = {setting}")
            };
            let mut config: RenderConfig = toml::from_str(
                &template.replace("brightness_reference_temperature = 900.0", &replacement),
            )
            .unwrap();
            // Avoid the unrelated external sky bitmap when building the scene.
            config.celestial_texture = TextureConfig::BlackBody {
                beaming_exponent: 0.0,
            };
            let serialized = toml::to_string(&config).unwrap();
            if setting.is_empty() {
                assert!(!serialized.contains("brightness_reference_temperature"));
            }
            let geometry = EuclideanSpace::new();
            let camera = Point::new_cartesian(0.0, 20.0, 0.0, 1.0);
            let velocity =
                resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
            let opts = App::try_parse_from(["gr_raytracer", "render"])
                .unwrap()
                .global_opts;
            let result = create_scene(&geometry, camera, velocity, opts, config);
            if valid {
                assert!(result.is_ok(), "setting={setting}");
            } else {
                assert!(
                    matches!(result, Err(RaytracerError::InvalidConfiguration(ref message))
                    if message.contains("brightness_reference_temperature")),
                    "setting={setting}"
                );
            }
        }
    }

    #[test]
    fn gr5_existing_volumetric_scenes_explicitly_keep_artistic_weighting() {
        for (name, expected) in [
            ("kerr-bl-volumetric-stony.toml", 1000.0),
            ("kerr-bl-volumetric-streaky.toml", 1000.0),
            ("kerr-volumetric-stony.toml", 1000.0),
            ("kerr-volumetric-streaky.toml", 1000.0),
            ("schwarzschild-volumetric-dense.toml", 650.0),
            ("schwarzschild-volumetric-stony.toml", 900.0),
            ("schwarzschild-volumetric-streaky.toml", 900.0),
        ] {
            let path = format!("{}/scene-definitions/{name}", env!("CARGO_MANIFEST_DIR"));
            let config: RenderConfig =
                toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            let configuration::ObjectsConfig::VolumetricDisc {
                brightness_reference_temperature,
                ..
            } = config.objects[0]
            else {
                panic!("expected volumetric disc in {name}")
            };
            assert_eq!(brightness_reference_temperature, Some(expected), "{name}");
        }
    }

    fn around(x: f64, y: f64, z: f64) -> [Point<CartesianChart>; 3] {
        [
            Point::new_cartesian(0.0, x + 0.1, y, z),
            Point::new_cartesian(0.0, x, y + 0.1, z),
            Point::new_cartesian(0.0, x, y, z + 0.1),
        ]
    }

    #[test]
    fn automatic_home_charts_are_the_integration_charts_at_the_centroid() {
        let schwarzschild = Schwarzschild::new(2.0, 1e-4);
        let unrotated = SphericalChart::Rotated(RotatedSpherical { rotation: 0.0 });
        let chart = |vertices| {
            home_chart(
                &schwarzschild,
                &HomeChartConfig::Automatic,
                unrotated,
                &vertices,
            )
            .unwrap()
        };
        assert_eq!(chart(around(8.0, 1.0, 0.5)), unrotated);
        // Near the unrotated chart's pole the rotated chart takes over.
        assert_eq!(
            chart(around(0.0, 0.0, 8.0)),
            SphericalChart::Rotated(RotatedSpherical { rotation: 90.0 })
        );

        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let bl = KerrChart::BoyerLindquist(BoyerLindquistData { a: 0.5, r_s: 1.0 });
        let automatic = home_chart(
            &kerr,
            &HomeChartConfig::Automatic,
            bl,
            &around(5.0, 0.0, 0.0),
        );
        assert_eq!(automatic.unwrap(), kerr.kerr_schild_chart());
    }

    /// On the 3-sphere the automatic home chart is the one whose origin is nearer the centroid,
    /// whatever chart the camera is in; the stereographic charts can be named too.
    #[test]
    fn three_sphere_home_charts() {
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        use StereographicChart::{WithNorthPole, WithSouthPole};
        let geometry = HyperSphere { radius: 2.0 };
        let chart = |config, reference, vertices| {
            home_chart(&geometry, config, reference, &vertices).unwrap()
        };
        for reference in [WithNorthPole, WithSouthPole] {
            let automatic = &HomeChartConfig::Automatic;
            assert_eq!(
                chart(automatic, reference, around(0.5, 0.3, 0.2)),
                WithNorthPole
            );
            assert_eq!(
                chart(automatic, reference, around(0.9, 0.4, 0.2)),
                WithSouthPole
            );
            assert_eq!(
                chart(automatic, reference, around(5.0, -1.0, 0.2)),
                WithSouthPole
            );
            let north = &HomeChartConfig::StereographicNorth;
            let south = &HomeChartConfig::StereographicSouth;
            assert_eq!(
                chart(north, reference, around(5.0, 0.0, 0.0)),
                WithNorthPole
            );
            assert_eq!(
                chart(south, reference, around(0.1, 0.0, 0.0)),
                WithSouthPole
            );
        }
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let stereographic = HomeChartConfig::StereographicNorth;
        let vertices = around(5.0, 0.0, 0.0);
        assert!(home_chart(&kerr, &stereographic, kerr.kerr_schild_chart(), &vertices).is_err());
        let spherical = HomeChartConfig::Spherical { rotation: 0.0 };
        assert!(home_chart(&geometry, &spherical, WithNorthPole, &vertices).is_err());
    }

    #[test]
    fn named_home_charts_must_belong_to_the_geometry() {
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let vertices = around(5.0, 0.0, 0.0);
        let bl = home_chart(
            &kerr,
            &HomeChartConfig::BoyerLindquist,
            kerr.kerr_schild_chart(),
            &vertices,
        );
        assert_eq!(
            bl.unwrap(),
            KerrChart::BoyerLindquist(BoyerLindquistData { a: 0.5, r_s: 1.0 })
        );
        let rotated = HomeChartConfig::Spherical { rotation: 90.0 };
        assert!(home_chart(&kerr, &rotated, kerr.kerr_schild_chart(), &vertices).is_err());

        let euclidean = EuclideanSpace::new();
        let cartesian = CartesianChart::Cartesian;
        assert!(
            home_chart(
                &euclidean,
                &HomeChartConfig::Cartesian,
                cartesian,
                &vertices
            )
            .is_ok()
        );
        assert!(home_chart(&euclidean, &rotated, cartesian, &vertices).is_err());
    }

    /// A mesh file's triangles are grouped by home chart like configured triangles: on the
    /// 3-sphere the automatic charts split it into a north and a south mesh.
    #[test]
    fn mesh_files_build_and_split_by_home_chart() {
        use crate::cli::cli::App;
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        use clap::Parser;
        let path = std::env::temp_dir().join(format!("s3-mesh-{}.obj", std::process::id()));
        std::fs::write(
            &path,
            "v 0.1 0 0\nv 0 0.1 0\nv 0 0 0.1\nv 3 0 0\nv 0 3 0\nv 0 0 3\n\
             vt 0 0\nvt 1 0\nvt 0 1\nf 1/1 2/2 3/3\nf 4/1 5/2 6/3\n",
        )
        .unwrap();
        let scene = |path: &str| -> RenderConfig {
            toml::from_str(&format!(
                "celestial_temperature = 0.0\n\
                 [celestial_texture.BlackBody]\n\
                 beaming_exponent = 0.0\n\
                 [geometry_type.HyperSphere]\n\
                 radius = 1.0\n\
                 [[objects]]\n\
                 [objects.TriangleMesh]\n\
                 path = {path:?}\n\
                 temperature = 0.0\n\
                 [objects.TriangleMesh.texture.Checker]\n\
                 beaming_exponent = 0.0\n\
                 width = 1.0\n\
                 height = 1.0\n\
                 color1 = [255, 255, 255]\n\
                 color2 = [0, 0, 0]\n"
            ))
            .unwrap()
        };
        let geometry = HyperSphere { radius: 1.0 };
        let camera = Point::new(0.0, 0.0, 0.0, 0.0, StereographicChart::WithNorthPole);
        let velocity = crate::geometry::geometry::SupportQuantities::get_stationary_velocity_at(
            &geometry, &camera,
        );
        let opts = App::try_parse_from(["gr_raytracer", "--width=4", "--height=4", "render"])
            .unwrap()
            .global_opts;
        let config = scene(path.to_str().unwrap());
        assert!(create_scene(&geometry, camera, velocity, opts.clone(), config).is_ok());

        let mut configured = ConfiguredTriangles::new();
        let texture = TextureConfig::default();
        for triangle in obj::load(path.to_str().unwrap()).unwrap() {
            let triangle = triangle_from_config(
                &geometry,
                camera.chart,
                triangle.vertices,
                triangle.uvs,
                &HomeChartConfig::Automatic,
            )
            .unwrap();
            configured.push(triangle, DEFAULT_FLATNESS_TOLERANCE, &texture, 0.0);
        }
        let meshes = configured.into_meshes();
        assert_eq!(meshes.len(), 2);
        assert_eq!(meshes[0].0.home_chart, StereographicChart::WithNorthPole);
        assert_eq!(meshes[1].0.home_chart, StereographicChart::WithSouthPole);
        std::fs::remove_file(&path).unwrap();

        let missing = create_scene(&geometry, camera, velocity, opts, scene("no/such/mesh.obj"));
        let Err(RaytracerError::InvalidConfiguration(message)) = missing else {
            panic!("a missing mesh file must fail the scene");
        };
        assert!(message.contains("no/such/mesh.obj"), "{message}");
    }

    /// The 600-cell scene builds, with a stand-in for its generated mesh.
    #[test]
    fn the_600_cell_scene_builds() {
        use crate::cli::cli::App;
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        use clap::Parser;
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/scene-definitions/s3-600-cell.toml"
        );
        let mut config: RenderConfig =
            toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        assert!(matches!(
            config.geometry_type,
            configuration::GeometryType::HyperSphere { radius: 1.0 }
        ));
        let stand_in = std::env::temp_dir().join(format!("600-cell-{}.obj", std::process::id()));
        std::fs::write(&stand_in, "v 0.1 0 0\nv 0 0.1 0\nv 0 0 0.1\nf 1 2 3\n").unwrap();
        match &mut config.objects[..] {
            [configuration::ObjectsConfig::TriangleMesh { path, .. }] => {
                assert_eq!(path, "data/600-cell.obj");
                *path = stand_in.to_str().unwrap().to_string();
            }
            _ => panic!("expected one TriangleMesh"),
        }
        let geometry = HyperSphere { radius: 1.0 };
        let camera = Point::new(0.0, 0.0, 0.0, 0.0, StereographicChart::WithNorthPole);
        let velocity =
            resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
        let opts = App::try_parse_from(["gr_raytracer", "render"])
            .unwrap()
            .global_opts;
        // Texture paths are relative to the repository root, where cargo runs the tests.
        let scene = create_scene(&geometry, camera, velocity, opts, config);
        std::fs::remove_file(&stand_in).unwrap();
        assert!(scene.is_ok());
    }

    /// The self-portrait scene builds from its committed meshes, and every triangle passes the
    /// checks: small triangles near the north pole are close to geodesic.
    #[test]
    fn the_self_portrait_scene_builds_and_validates_cleanly() {
        use crate::cli::cli::App;
        use crate::geometry::spacetimes::hypersphere::HyperSphere;
        use clap::Parser;
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/scene-definitions/s3-self-portrait.toml"
        );
        let config: RenderConfig = toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let geometry = HyperSphere { radius: 1.0 };
        let camera = Point::new(0.0, 0.0, 0.0, 0.0, StereographicChart::WithNorthPole);
        let mut triangles = Vec::new();
        for object in &config.objects {
            let configuration::ObjectsConfig::TriangleMesh {
                path, home_chart, ..
            } = object
            else {
                panic!("expected only meshes");
            };
            for t in obj::load(path).unwrap() {
                let triangle =
                    triangle_from_config(&geometry, camera.chart, t.vertices, t.uvs, home_chart)
                        .unwrap();
                assert_eq!(triangle.home_chart(), StereographicChart::WithNorthPole);
                triangles.push((triangle, DEFAULT_FLATNESS_TOLERANCE));
            }
        }
        let validation = triangle_validation::validate(&geometry, &triangles);
        assert!(!validation.has_warnings(), "{validation:?}");

        let velocity =
            resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
        let opts = App::try_parse_from(["gr_raytracer", "render"])
            .unwrap()
            .global_opts;
        assert!(create_scene(&geometry, camera, velocity, opts, config).is_ok());
    }

    /// The flat self-portrait scenes build from their committed meshes, and every triangle passes
    /// the checks, inside the cube in particular.
    #[test]
    fn the_flat_self_portrait_scenes_build_and_validate_cleanly() {
        use crate::cli::cli::App;
        use crate::geometry::geometry::RenderableGeometry;
        use clap::Parser;
        for (file, kind) in [
            (
                "three-torus-self-portrait.toml",
                configuration::FlatQuotientKind::ThreeTorus,
            ),
            (
                "half-turn-self-portrait.toml",
                configuration::FlatQuotientKind::HalfTurn,
            ),
        ] {
            let path = format!("{}/scene-definitions/{file}", env!("CARGO_MANIFEST_DIR"));
            let config: RenderConfig =
                toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            let configuration::GeometryType::FlatQuotient {
                kind: configured,
                size,
                centre,
                max_distance,
            } = config.geometry_type
            else {
                panic!("{file}: expected a FlatQuotient");
            };
            assert_eq!(configured, kind);
            let geometry = crate::geometry::quotient::QuotientSpace::flat(
                kind,
                size,
                Vector3::new(centre.0, centre.1, centre.2),
                max_distance.unwrap_or(8.0 * size),
            );
            let mut triangles = Vec::new();
            for object in &config.objects {
                let configuration::ObjectsConfig::TriangleMesh {
                    path, home_chart, ..
                } = object
                else {
                    panic!("expected only meshes");
                };
                for t in obj::load(path).unwrap() {
                    let triangle = triangle_from_config(
                        &geometry,
                        CartesianChart::Cartesian,
                        t.vertices,
                        t.uvs,
                        home_chart,
                    )
                    .unwrap();
                    triangles.push((triangle, DEFAULT_FLATNESS_TOLERANCE));
                }
            }
            let validation = triangle_validation::validate(&geometry, &triangles);
            assert!(!validation.has_warnings(), "{file}: {validation:?}");

            let camera = Point::new_cartesian(0.0, 0.0, 0.0, 0.0);
            let velocity =
                resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
            let opts = App::try_parse_from(["gr_raytracer", "render"])
                .unwrap()
                .global_opts;
            assert!(
                create_scene(&geometry, camera, velocity, opts.clone(), config.clone()).is_ok()
            );
            // The camera must be in the cube.
            let outside = Point::new_cartesian(0.0, 0.0, 3.5, 0.0);
            let mut sink = Vec::new();
            assert!(
                geometry
                    .render_ray(0, 0, opts, config, outside, &mut sink)
                    .is_err()
            );
        }
    }

    /// The Poincare self-portrait builds from its committed meshes, and every triangle passes
    /// the checks, inside the dodecahedron in particular; a camera outside it is refused.
    #[test]
    fn the_poincare_self_portrait_builds_and_validates_cleanly() {
        use crate::cli::cli::App;
        use crate::geometry::geometry::RenderableGeometry;
        use clap::Parser;
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/scene-definitions/poincare-self-portrait.toml"
        );
        let config: RenderConfig = toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let configuration::GeometryType::SphericalQuotient {
            kind: configuration::SphericalQuotientKind::PoincareDodecahedral,
            radius,
            max_distance,
        } = config.geometry_type
        else {
            panic!("expected the Poincare dodecahedral space");
        };
        let geometry = crate::geometry::quotient::QuotientSpace::spherical(
            configuration::SphericalQuotientKind::PoincareDodecahedral,
            radius,
            max_distance,
        );
        assert!((geometry.max_distance - PI * radius).abs() < 1e-12);
        let camera = Point::new(0.0, 0.0, 0.0, 0.0, StereographicChart::WithNorthPole);
        let mut triangles = Vec::new();
        for object in &config.objects {
            let configuration::ObjectsConfig::TriangleMesh {
                path, home_chart, ..
            } = object
            else {
                panic!("expected only meshes");
            };
            for t in obj::load(path).unwrap() {
                let triangle =
                    triangle_from_config(&geometry, camera.chart, t.vertices, t.uvs, home_chart)
                        .unwrap();
                assert_eq!(triangle.home_chart(), StereographicChart::WithNorthPole);
                triangles.push((triangle, DEFAULT_FLATNESS_TOLERANCE));
            }
        }
        let validation = triangle_validation::validate(&geometry, &triangles);
        assert!(!validation.has_warnings(), "{validation:?}");

        let velocity =
            resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
        let opts = App::try_parse_from(["gr_raytracer", "render"])
            .unwrap()
            .global_opts;
        assert!(create_scene(&geometry, camera, velocity, opts.clone(), config.clone()).is_ok());
        // 0.4 in the Cartesian view is 0.76 R from the north pole, beyond the dodecahedron.
        let outside = Point::new_cartesian(0.0, 0.0, 0.0, 0.4);
        let mut sink = Vec::new();
        assert!(
            geometry
                .render_ray(0, 0, opts, config, outside, &mut sink)
                .is_err()
        );
    }

    /// The hyperbolic scenes build from their committed meshes; every triangle of the
    /// Seifert-Weber scene lies inside the dodecahedron, and the camera must too.
    #[test]
    fn the_hyperbolic_scenes_build_and_validate_cleanly() {
        use crate::cli::cli::App;
        use crate::geometry::geometry::RenderableGeometry;
        use crate::geometry::spacetimes::hyperbolic::Hyperbolic;
        use clap::Parser;
        let load = |file: &str| -> RenderConfig {
            let path = format!("{}/scene-definitions/{file}", env!("CARGO_MANIFEST_DIR"));
            toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
        };
        let opts = App::try_parse_from(["gr_raytracer", "render"])
            .unwrap()
            .global_opts;
        let triangles_of = |config: &RenderConfig| -> Vec<Triangle<PoincareBallChart>> {
            let mut triangles = Vec::new();
            for object in &config.objects {
                let configuration::ObjectsConfig::TriangleMesh {
                    path, home_chart, ..
                } = object
                else {
                    panic!("expected only meshes");
                };
                for t in obj::load(path).unwrap() {
                    let geometry = Hyperbolic {
                        radius: 1.0,
                        escape_distance: 20.0,
                    };
                    triangles.push(
                        triangle_from_config(
                            &geometry,
                            PoincareBallChart::Ball,
                            t.vertices,
                            t.uvs,
                            home_chart,
                        )
                        .unwrap(),
                    );
                }
            }
            triangles
        };

        let config = load("hyperbolic-planets.toml");
        let configuration::GeometryType::Hyperbolic { radius, .. } = config.geometry_type else {
            panic!("expected plain hyperbolic space");
        };
        let geometry = Hyperbolic {
            radius,
            escape_distance: 20.0,
        };
        assert!(triangles_of(&config).len() > 40_000);
        let camera = Point::new(0.0, 0.0, 0.0, 0.0, PoincareBallChart::Ball);
        let velocity =
            resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
        assert!(create_scene(&geometry, camera, velocity, opts.clone(), config).is_ok());

        let config = load("seifert-weber-self-portrait.toml");
        let configuration::GeometryType::HyperbolicQuotient {
            kind,
            radius,
            max_distance,
        } = config.geometry_type
        else {
            panic!("expected a hyperbolic quotient");
        };
        let geometry =
            crate::geometry::quotient::QuotientSpace::hyperbolic(kind, radius, max_distance);
        let triangles: Vec<_> = triangles_of(&config)
            .into_iter()
            .map(|t| (t, DEFAULT_FLATNESS_TOLERANCE))
            .collect();
        let validation = triangle_validation::validate(&geometry, &triangles);
        assert!(!validation.has_warnings(), "{validation:?}");
        let camera = Point::new(0.0, 0.0, -0.393344, 0.0, PoincareBallChart::Ball);
        let velocity =
            resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
        assert!(create_scene(&geometry, camera, velocity, opts.clone(), config.clone()).is_ok());
        // 0.6 in the ball is 1.39 R from the centre, beyond the face facing +z.
        let outside = Point::new_cartesian(0.0, 0.0, 0.0, 0.6);
        let mut sink = Vec::new();
        assert!(
            geometry
                .render_ray(0, 0, opts, config, outside, &mut sink)
                .is_err()
        );
    }

    /// The character sheet builds from its committed meshes, every triangle passing the checks.
    #[test]
    fn the_character_sheet_builds_and_validates_cleanly() {
        use crate::cli::cli::App;
        use clap::Parser;
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/scene-definitions/character-sheet.toml"
        );
        let config: RenderConfig = toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        assert_eq!(config.geometry_type, configuration::GeometryType::Euclidean);
        let geometry = EuclideanSpace::new();
        let mut triangles = Vec::new();
        for object in &config.objects {
            let configuration::ObjectsConfig::TriangleMesh {
                path, home_chart, ..
            } = object
            else {
                panic!("expected only meshes");
            };
            for t in obj::load(path).unwrap() {
                let triangle = triangle_from_config(
                    &geometry,
                    CartesianChart::Cartesian,
                    t.vertices,
                    t.uvs,
                    home_chart,
                )
                .unwrap();
                triangles.push((triangle, DEFAULT_FLATNESS_TOLERANCE));
            }
        }
        assert_eq!(config.objects.len(), 6);
        let validation = triangle_validation::validate(&geometry, &triangles);
        assert!(!validation.has_warnings(), "{validation:?}");
        let camera = Point::new_cartesian(0.0, 0.0001, 0.0, 1.45);
        let velocity =
            resolve_camera_velocity(&geometry, &camera, &config.camera_velocity).unwrap();
        let opts = App::try_parse_from(["gr_raytracer", "render"])
            .unwrap()
            .global_opts;
        assert!(create_scene(&geometry, camera, velocity, opts, config).is_ok());
    }

    /// The example scene builds: its triangles get their home charts and textures.
    #[test]
    fn the_triangle_example_scene_builds() {
        use crate::cli::cli::App;
        use clap::Parser;
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/scene-definitions/kerr-triangles.toml"
        );
        let config: RenderConfig = toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let opts = App::try_parse_from(["gr_raytracer", "render"])
            .unwrap()
            .global_opts;
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let camera = KerrChart::point_from_cartesian(
            kerr.kerr_schild_chart(),
            &Point::new_cartesian(0.0, -10.0, 0.0, -0.5),
        );
        let velocity = resolve_camera_velocity(&kerr, &camera, &config.camera_velocity).unwrap();
        // Texture paths are relative to the repository root, where cargo runs the tests.
        assert!(create_scene(&kerr, camera, velocity, opts, config).is_ok());
    }

    /// The example scene's triangles pass every check.
    #[test]
    fn the_triangle_example_scene_validates_cleanly() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/scene-definitions/kerr-triangles.toml"
        );
        let config: RenderConfig = toml::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let kerr = Kerr::new(1.0, 0.5, 1e-4);
        let triangles: Vec<_> = config
            .objects
            .into_iter()
            .filter_map(|object| match object {
                configuration::ObjectsConfig::Triangle {
                    vertices,
                    uvs,
                    home_chart,
                    flatness_tolerance,
                    ..
                } => Some((
                    triangle_from_config(
                        &kerr,
                        kerr.kerr_schild_chart(),
                        vertices,
                        uvs,
                        &home_chart,
                    )
                    .unwrap(),
                    flatness_tolerance.unwrap_or(DEFAULT_FLATNESS_TOLERANCE),
                )),
                _ => None,
            })
            .collect();
        assert_eq!(triangles.len(), 3);
        for (triangle, _) in &triangles {
            println!("{:?}", triangle_validation::measure(&kerr, triangle));
        }
        let validation = triangle_validation::validate(&kerr, &triangles);
        assert!(!validation.has_warnings(), "{validation:?}");
    }
}
