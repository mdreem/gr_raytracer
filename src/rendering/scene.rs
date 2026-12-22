use crate::configuration::AdaptiveSamplingConfig;
use crate::geometry::coordinates::chart::Chart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::geometry::Geometry;
use crate::rendering::camera::Camera;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::StopReason::{
    CelestialSphereReached, HorizonReached,
};
use crate::rendering::integration::integrator::{
    IntegrationConfiguration, Integrator, Step, StopReason,
};
use crate::rendering::light::color::CIETristimulus;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::light::redshift::RedshiftComputer;
use crate::rendering::ray::{IntegratedRay, Ray};
use crate::rendering::stars::star_catalog::StarCatalog;
use crate::rendering::texture::{BlackBodyMapper, TemperatureData, TextureData, UVCoordinates};
use crate::scene_objects::objects::Objects;
use log::{error, trace};
use nalgebra::Vector3;
use std::f64::consts::PI;
use std::fs::File;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RaySample<C: Chart> {
    pub color: Radiance,
    pub ray_class: RayClass,
    /// Why the integration of `ray` stopped, independent of any object it
    /// crossed (`ray_class` reads `Hit` for those).
    pub stop_reason: Option<StopReason>,
    pub accumulated_angular_distance: f64,
    pub ray: Ray<C>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EscapeInfo {
    /// Coordinates on the celestial sphere.
    pub x: f64,
    pub y: f64,
    pub z: f64,
    /// Frequency ratio g = nu_obs / nu_emit for a stationary emitter at
    /// infinity (the star) as seen by this camera, along this ray. 1.0 means
    /// no shift. Used by the star gather to tint (T_obs = g * T) and boost
    /// (flux * g^4) each star. Same value the celestial texture is given.
    pub redshift: f64,
}

impl EscapeInfo {
    pub fn to_vec(&self) -> Vector3<f64> {
        Vector3::new(self.x, self.y, self.z)
    }
}

/// Surviving foreground transmittance at or below which a foreground hit is
/// treated as opaque to the background star layer (matches `VolumetricDisc`'s
/// raymarch early-exit threshold).
const OPAQUE_TRANSMITTANCE_THRESHOLD: f64 = 1e-5;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RayClass {
    Escaped(EscapeInfo),
    Captured,
    /// Foreground object crossed `object_hit_opacity_threshold`.
    /// Carries the background `EscapeInfo` when the ray still reached the
    /// celestial sphere with surviving transmittance (e.g. a semi-transparent
    /// volumetric disc), or `None` when opaque or captured behind the object.
    Hit(Option<EscapeInfo>),
}

impl RayClass {
    /// Escape direction and redshift on the celestial sphere when background
    /// light can reach the observer along this ray (either unoccluded or
    /// through a semi-transparent foreground).
    pub fn escape_info(self) -> Option<EscapeInfo> {
        match self {
            RayClass::Escaped(info) | RayClass::Hit(Some(info)) => Some(info),
            RayClass::Captured | RayClass::Hit(None) => None,
        }
    }
}

#[cfg(test)]
impl RayClass {
    pub fn escaped(self) -> Option<EscapeInfo> {
        self.escape_info()
    }
}

pub struct Scene<'a, G: Geometry> {
    pub integrator: Integrator<'a, G>,
    objects: Objects<'a, G>,
    texture_data: TextureData,
    pub geometry: &'a G,
    pub camera: Camera<G::Chart>,
    save_ray_data: bool,
    redshift_computer: RedshiftComputer<'a, G>,
    celestial_temperature: f64,
    pub adaptive_sampling: AdaptiveSamplingConfig,
    pub sampling_mask_color: Option<CIETristimulus>,
    /// Optional point-source star catalogue gathered on escaped rays.
    /// `None` falls back to the celestial texture alone.
    pub star_catalog: Option<StarCatalog>,
    /// Linear flux multiplier applied to catalogue stars.
    pub star_flux_scale: f64,
    /// Winding spread (radians) above which a traced star tube is subdivided.
    pub winding_spread_threshold: f64,
    /// Maximum recursive subdivision depth for a star tube.
    pub max_subdivision_depth: usize,
    /// Gather stars against a curved (arc-following) tube boundary instead of
    /// the flat-quad corners. Experimental; fills lensed-ring gaps.
    pub curved_star_membership: bool,
    /// Upper bound on a tube's lensing magnification `A/B`. Near a caustic the
    /// footprint `B` collapses and the ratio blows up (resolution-dependent
    /// fireflies at the ring); clamping bounds it. `f64::INFINITY` = unbounded.
    pub star_magnification_cap: f64,
    /// Blackbody colour LUT for re-tinting stars at their redshifted
    /// temperature `g * T` in the gather. Present iff a star catalogue is.
    pub star_blackbody: Option<BlackBodyMapper>,
    /// In a quotient space, the factor by which a hit's light is dimmed for each wall of the
    /// fundamental domain the ray crossed to reach it; 1 leaves every copy as bright.
    pub wrap_fade: f64,
}

fn compute_accumulated_angular_distance<C: CartesianConvertible>(steps: &[Step<C>]) -> f64 {
    let mut angular_distance = 0.0;
    let mut prev: Option<Vector3<f64>> = None;
    for step in steps {
        let r = step.x.get_spatial_vector_cartesian();
        let n = r.norm();
        if n < 1e-9 {
            continue; // skip degenerate points
        }
        let r_hat = r / n;
        if let Some(p) = prev {
            // atan2 of the cross and dot products: acos of the dot product alone loses half
            // the digits for the small angles between neighbouring steps.
            angular_distance += p.cross(&r_hat).norm().atan2(p.dot(&r_hat));
        }
        prev = Some(r_hat);
    }
    angular_distance
}

impl<'a, G: Geometry> Scene<'a, G> {
    pub fn new(
        integration_configuration: IntegrationConfiguration,
        objects: Objects<'a, G>,
        texture_data: TextureData,
        geometry: &'a G,
        camera: Camera<G::Chart>,
        save_ray_data: bool,
        celestial_temperature: f64,
    ) -> Scene<'a, G> {
        let integrator = Integrator::new(geometry, integration_configuration);

        Scene {
            integrator,
            objects,
            texture_data,
            geometry,
            camera,
            save_ray_data,
            redshift_computer: RedshiftComputer::new(geometry),
            celestial_temperature,
            adaptive_sampling: Default::default(),
            sampling_mask_color: None,
            star_catalog: None,
            star_flux_scale: 1.0,
            winding_spread_threshold: std::f64::consts::PI,
            max_subdivision_depth: 6,
            curved_star_membership: false,
            star_magnification_cap: f64::INFINITY,
            star_blackbody: None,
            wrap_fade: 1.0,
        }
    }

    /// Attach an optional point-source star catalogue and its tube-tracing
    /// parameters (flux scale, winding subdivision threshold, depth cap).
    pub fn with_star_catalog(
        mut self,
        star_catalog: Option<StarCatalog>,
        star_flux_scale: f64,
        winding_spread_threshold: f64,
        max_subdivision_depth: usize,
    ) -> Self {
        // A physically exact LUT (beaming_exponent 0): the star gather imposes
        // its own g^4 boost, so no extra artistic beaming here.
        self.star_blackbody = star_catalog.as_ref().map(|_| BlackBodyMapper::new(0.0));
        self.star_catalog = star_catalog;
        self.star_flux_scale = star_flux_scale;
        self.winding_spread_threshold = winding_spread_threshold;
        self.max_subdivision_depth = max_subdivision_depth;
        self
    }

    pub fn with_sampling_options(
        mut self,
        adaptive_sampling: AdaptiveSamplingConfig,
        sampling_mask_color: Option<CIETristimulus>,
    ) -> Self {
        self.adaptive_sampling = adaptive_sampling;
        self.sampling_mask_color = sampling_mask_color;
        self
    }

    pub fn integrate_ray(
        &self,
        ray: &Ray<G::Chart>,
    ) -> Result<(IntegratedRay<G::Chart>, Option<StopReason>), RaytracerError> {
        self.integrator.integrate(ray)
    }

    pub fn color_of_ray(&self, ray: &Ray<G::Chart>) -> Result<RaySample<G::Chart>, RaytracerError> {
        self.color_of_ray_with(&self.integrator, ray)
    }

    /// `color_of_ray` with the geodesic traced by `integrator` instead of the
    /// scene's own, e.g. a tighter-tolerance reference.
    pub fn color_of_ray_with(
        &self,
        integrator: &Integrator<'a, G>,
        ray: &Ray<G::Chart>,
    ) -> Result<RaySample<G::Chart>, RaytracerError> {
        trace!("Tracing ray at ({}|{})", ray.row, ray.col);
        let m_s = self
            .geometry
            .inner_product(&ray.position, &ray.momentum, &ray.momentum);
        if !m_s.abs().lt(&1e-10) {
            error!(
                "Ray at ({}|{}) does not fulfill light-like condition: {}",
                ray.row, ray.col, m_s
            );
        }

        let (steps, stop_reason) = integrator.integrate(ray)?;

        if self.save_ray_data {
            let mut file = File::create(format!("ray-{}-{}.csv", ray.row, ray.col))
                .map_err(RaytracerError::IoError)?;
            steps.save(&mut file)?;
        }

        let velocity = self.camera.velocity;
        let frequency = self
            .redshift_computer
            .get_ray_frequency_data(ray, &velocity);

        let mut object_transmittance = 1.0;
        let mut intersections = Vec::new();
        let mut walls_crossed = 0;
        for (window_index, step_window) in steps.steps.windows(2).enumerate() {
            let last_step = &step_window[0];
            let step = &step_window[1];

            let remaining_steps = &steps.steps[window_index..];
            for (intersection_color, walls) in
                self.objects
                    .intersections(last_step, step, &frequency, remaining_steps)?
            {
                let intersection_color = if self.wrap_fade == 1.0 {
                    intersection_color
                } else {
                    intersection_color.faded(self.wrap_fade.powi((walls_crossed + walls) as i32))
                };
                intersections.push(intersection_color);
                object_transmittance *= intersection_color.transmittance;
            }
            walls_crossed += step.walls.len();
        }
        let last_step = steps.steps.last().ok_or(RaytracerError::IntegrationError(
            crate::rendering::integration::integrator::IntegrationError::NoStepsProduced,
        ))?;

        let mut ray_class;
        if let Some(reason) = stop_reason {
            match reason {
                HorizonReached => {
                    intersections.push(Radiance::BLACK);
                    ray_class = RayClass::Captured;
                }
                CelestialSphereReached => {
                    let uv = self.get_uv_coordinates(last_step);
                    let redshift = self
                        .redshift_computer
                        .compute_redshift(last_step, frequency.observer_energy);

                    // If no star catalog is provided, we still want to sample the celestial sphere texture.
                    // Otherwise, the star catalog will provide the color information for the celestial sphere.
                    if self.star_catalog.is_none() {
                        intersections.push(Radiance::from_straight(
                            self.texture_data.celestial_map.color_at_uv(
                                &uv,
                                &TemperatureData {
                                    redshift,
                                    temperature: self.celestial_temperature,
                                },
                            )?,
                        ));
                    }

                    // Take asymptotic travel direction (momentum) that spans the end of the tube.
                    let escape_direction =
                        last_step.p.to_cartesian().get_spatial_vector().normalize();
                    ray_class = RayClass::Escaped(EscapeInfo {
                        x: escape_direction[0],
                        y: escape_direction[1],
                        z: escape_direction[2],
                        redshift,
                    });
                }
                StopReason::CoordinateIsNan => {
                    error!(
                        "Ray hit NaN coordinates: {:?} with {} steps.",
                        ray,
                        steps.len()
                    );
                    // Degenerate ray: default to Captured so a no-hit NaN reads
                    // as shadow (avoids spurious mask edges). Any emission
                    // accumulated before the NaN is still blended over black
                    // below, as in the horizon case, and the opacity override
                    // reclassifies it to Hit if it did hit the disc.
                    ray_class = RayClass::Captured;
                }
                StopReason::ClosedOrbitDetected => {
                    intersections.push(Radiance::BLACK);
                    ray_class = RayClass::Captured;
                }
            };
        } else {
            error!(
                "Ray did not hit anything: {:?} at {:?} with {} steps.",
                ray,
                steps.iter().last(),
                steps.len()
            );
            // No terminal event: default to Captured (see the NaN case above).
            ray_class = RayClass::Captured;
        }
        // Preserve foreground light and transmittance independently so the
        // catalogue background can be composed later without reweighting emission.
        let mut result = Radiance::TRANSPARENT;

        for color in intersections.iter().rev() {
            result = color.over(result)
        }

        let object_opacity = 1.0 - object_transmittance;
        if object_opacity >= self.adaptive_sampling.object_hit_opacity_threshold {
            // Keep background escape info for semi-transparent foregrounds so
            // starlight is smoothly attenuated by `color.transmittance` rather
            // than dropping abruptly to zero at `object_hit_opacity_threshold`.
            let background_escape = match ray_class {
                RayClass::Escaped(info)
                    if object_transmittance > OPAQUE_TRANSMITTANCE_THRESHOLD =>
                {
                    Some(info)
                }
                _ => None,
            };
            ray_class = RayClass::Hit(background_escape);
        }

        let accumulated_angular_distance = compute_accumulated_angular_distance(&steps.steps);

        Ok(RaySample {
            color: result,
            ray_class,
            stop_reason,
            accumulated_angular_distance,
            ray: ray.clone(),
        })
    }

    fn get_uv_coordinates(&self, step_far: &Step<G::Chart>) -> UVCoordinates {
        let (theta, phi) = sky_angles(self.geometry, step_far);

        let u = (PI + phi) / (2.0 * PI);
        let v = theta / PI;
        UVCoordinates { u: 1.0 - u, v }
    }
}

/// Colatitude and azimuth at which an escaped ray samples the celestial sphere: the direction it
/// travels where the sky is at infinity (see `Geometry::sky_at_infinity`), else the point where
/// it crossed the sphere.
fn sky_angles<G: Geometry>(geometry: &G, step_far: &Step<G::Chart>) -> (f64, f64) {
    if geometry.sky_at_infinity() {
        let direction = step_far.p.to_cartesian().get_spatial_vector().normalize();
        if direction.iter().all(|c| c.is_finite()) {
            return (
                direction[2].clamp(-1.0, 1.0).acos(),
                direction[1].atan2(direction[0]),
            );
        }
    }
    let point_on_celestial_sphere = step_far.x.get_as_spherical();
    (point_on_celestial_sphere[1], point_on_celestial_sphere[2])
}

#[cfg(test)]
pub mod test_scene {
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::geometry::Geometry;
    use crate::geometry::point::Point;
    use crate::rendering::camera::Camera;
    use crate::rendering::error::RaytracerError;
    use crate::rendering::light::color::{Color, srgb_to_xyz};
    use crate::rendering::scene::{IntegrationConfiguration, Scene, TextureData};
    use crate::rendering::texture::CheckerMapper;
    use crate::scene_objects;
    use std::f64::consts::PI;
    use std::sync::Arc;

    pub const CELESTIAL_SPHERE_RADIUS: f64 = 10000.0;

    pub fn create_scene<G: Geometry>(
        center_sphere_radius: f64,
        center_disk_inner_radius: f64,
        center_disk_outer_radius: f64,
        geometry: &G,
        camera_position: Point<G::Chart>,
        camera_velocity: FourVector<G::Chart>,
    ) -> Result<Scene<'_, G>, RaytracerError> {
        let camera = Camera::new(
            camera_position,
            camera_velocity,
            PI / 4.0,
            500,
            500,
            0.0,
            0.0,
            0.0,
            geometry,
        )
        .unwrap();

        create_scene_with_camera(
            center_sphere_radius,
            center_disk_inner_radius,
            center_disk_outer_radius,
            geometry,
            camera,
            1e-12,
        )
    }

    pub fn create_scene_with_camera<G: Geometry>(
        center_sphere_radius: f64,
        center_disk_inner_radius: f64,
        center_disk_outer_radius: f64,
        geometry: &G,
        camera: Camera<G::Chart>,
        epsilon: f64,
    ) -> Result<Scene<'_, G>, RaytracerError> {
        let texture_mapper_celestial = Arc::new(CheckerMapper::new(
            0.0,
            100.0,
            100.0,
            Color::new(0, 255, 0, 255),
            Color::new(0, 100, 0, 255),
        ));
        println!(
            "color celestial 1: {:?}",
            srgb_to_xyz(&Color::new(0, 255, 0, 255))
        );
        println!(
            "color celestial 2: {:?}",
            srgb_to_xyz(&Color::new(0, 100, 0, 255))
        );
        let texture_mapper_disk = Arc::new(CheckerMapper::new(
            0.0,
            200.0,
            10.0,
            Color::new(0, 0, 255, 255),
            Color::new(0, 0, 100, 255),
        ));
        println!(
            "color disk 1: {:?}",
            srgb_to_xyz(&Color::new(0, 0, 255, 255))
        );
        println!(
            "color disk 2: {:?}",
            srgb_to_xyz(&Color::new(0, 0, 100, 255))
        );
        let texture_mapper_sphere = Arc::new(CheckerMapper::new(
            0.0,
            10.0,
            10.0,
            Color::new(255, 0, 0, 255),
            Color::new(100, 0, 0, 255),
        ));
        println!(
            "color sphere 1: {:?}",
            srgb_to_xyz(&Color::new(255, 0, 0, 255))
        );
        println!(
            "color sphere 2: {:?}",
            srgb_to_xyz(&Color::new(100, 0, 0, 255))
        );

        let integration_configuration =
            IntegrationConfiguration::new(30000, CELESTIAL_SPHERE_RADIUS, 0.001, epsilon);

        let texture_data = TextureData {
            celestial_map: texture_mapper_celestial,
        };
        let mut objects = scene_objects::objects::Objects::new(geometry);
        objects.add_object(Box::new(scene_objects::sphere::Sphere::new(
            center_sphere_radius,
            texture_mapper_sphere,
            Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
            0.0,
        )));
        objects.add_object(Box::new(scene_objects::disc::Disc::new(
            center_disk_inner_radius,
            center_disk_outer_radius,
            texture_mapper_disk,
            geometry.get_temperature_computer(
                0.0,
                center_disk_inner_radius,
                center_disk_outer_radius,
            )?,
            1.0,
        )));

        let scene = Scene::new(
            integration_configuration,
            objects,
            texture_data,
            geometry,
            camera,
            false,
            0.0,
        );
        Ok(scene)
    }
}

#[cfg(test)]
mod tests {
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::point::Point;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::geometry::spacetimes::euclidean_spherical::EuclideanSpaceSpherical;
    use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
    use crate::geometry::spherical_coordinates_helper::cartesian_to_spherical;
    use crate::rendering::camera::Camera;
    use crate::rendering::light::color::CIETristimulus;
    use crate::rendering::scene::test_scene::create_scene_with_camera;
    use crate::rendering::scene::{RayClass, Scene};
    use std::f64::consts::PI;

    const CELESTIAL_SPHERE_COLOR_2: CIETristimulus = CIETristimulus {
        x: 0.3575761,
        y: 0.7151522,
        z: 0.119192,
        alpha: 1.0,
    };

    const SPHERE_COLOR_2: CIETristimulus = CIETristimulus {
        x: 0.4124564,
        y: 0.2126729,
        z: 0.0193339,
        alpha: 1.0,
    };

    // The other checker cell (pure green in XYZ); the future-directed
    // observers below mirror the camera frame relative to the old
    // past-directed test setup, so their center ray lands one cell over.
    const SPHERE_COLOR_1: CIETristimulus = CIETristimulus {
        x: 0.3575761,
        y: 0.7151522,
        z: 0.1191920,
        alpha: 1.0,
    };

    macro_rules! assert_approx_eq_cie_tristimulus {
        ($x: expr_2021, $y: expr_2021, $e: expr_2021) => {
            approx::assert_abs_diff_eq!($x.x, $y.x, epsilon = $e);
            approx::assert_abs_diff_eq!($x.y, $y.y, epsilon = $e);
            approx::assert_abs_diff_eq!($x.z, $y.z, epsilon = $e);
            approx::assert_abs_diff_eq!($x.opacity(), $y.alpha, epsilon = $e);
        };
    }

    #[test]
    fn test_color_of_ray_hits_sphere() {
        let camera = Camera::new(
            Point::new_cartesian(0.0, 10.0, 0.0, 0.0),
            FourVector::new(
                1.0,
                0.0,
                0.0,
                0.0,
                Point::new_cartesian(0.0, 10.0, 0.0, 0.0),
            ),
            PI / 2.0,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &EuclideanSpace::new(),
        )
        .unwrap();
        let space = EuclideanSpace::new();
        let scene = create_scene_with_camera(2.0, 0.2, 0.3, &space, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(5, 5);
        let sample = scene.color_of_ray(&ray).unwrap();

        assert_eq!(sample.ray_class, RayClass::Hit(None));
        assert_approx_eq_cie_tristimulus!(sample.color, SPHERE_COLOR_2, 1e-6);
    }

    #[test]
    fn test_color_of_ray_hits_sphere_spherical() {
        // Slightly off the polar axis: exactly on it the camera tetrad is degenerate (the image
        // orientation flips with the sign of rounding errors) and the center ray hits the
        // sphere's texture pole, where the checker cell is undefined.
        let position = cartesian_to_spherical(&Point::new_cartesian(0.0, 0.0, 0.5, -10.0));
        let camera = Camera::new(
            position,
            FourVector::new(1.0, 0.0, 0.0, 0.0, position),
            PI / 2.0,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &EuclideanSpaceSpherical::new(),
        )
        .unwrap();
        let space = EuclideanSpaceSpherical::new();
        let scene = create_scene_with_camera(2.0, 0.2, 0.3, &space, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(5, 5);
        let color = scene.color_of_ray(&ray).unwrap().color;

        assert_approx_eq_cie_tristimulus!(
            color,
            CIETristimulus::new(
                0.052562486896837575,
                0.0271025410675224,
                0.002463867369774764,
                1.0,
            ),
            1e-6
        );
    }

    #[test]
    fn test_color_of_ray_hits_sphere_schwarzschild() {
        let position = Point::new_spherical(0.0, 10.0, PI / 2.0, 0.0);
        let radius = 1.0;
        let r = position[1];
        let a = 1.0 - radius / r;
        // Future-directed freely falling observer (t component positive).
        // A past-directed velocity produces a nonphysical frequency ratio,
        // which apply_beaming rejects.
        let velocity = FourVector::new(1.0 / a, -(radius / r).sqrt(), 0.0, 0.0, position);

        let geometry = Schwarzschild::new(radius, 1e-4);

        let camera = Camera::new(
            position,
            velocity,
            PI / 2.0,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &geometry,
        )
        .unwrap();
        let scene = create_scene_with_camera(2.0, 3.0, 4.0, &geometry, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(5, 5);
        let color = scene.color_of_ray(&ray).unwrap().color;

        assert_approx_eq_cie_tristimulus!(color, SPHERE_COLOR_1, 1e-6);
    }

    #[test]
    fn test_color_of_ray_hits_sphere_schwarzschild_stationary_observer() {
        let position = Point::new_spherical(0.0, 10.0, PI / 2.0, 0.0);
        let radius = 1.0;
        let sphere_radius = 2.0;
        let r = position[1];
        let a = 1.0 - radius / r;
        // Future-directed stationary observer (see note in the test above).
        let velocity = FourVector::new(a.sqrt().recip(), 0.0, 0.0, 0.0, position);

        let geometry = Schwarzschild::new(radius, 1e-4);

        let camera = Camera::new(
            position,
            velocity,
            PI / 2.0,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &geometry,
        )
        .unwrap();
        let scene =
            create_scene_with_camera(sphere_radius, 3.0, 4.0, &geometry, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(5, 5);
        let color = scene.color_of_ray(&ray).unwrap().color;
        assert_approx_eq_cie_tristimulus!(color, SPHERE_COLOR_1, 1e-6);
    }

    #[test]
    fn test_color_of_ray_misses_sphere() {
        let camera = Camera::new(
            Point::new_cartesian(0.0, 10.0, 0.0, 0.0),
            FourVector::new(
                1.0,
                0.0,
                0.0,
                0.0,
                Point::new_cartesian(0.0, 10.0, 0.0, 0.0),
            ),
            PI / 2.0,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &EuclideanSpace::new(),
        )
        .unwrap();
        let space = EuclideanSpace::new();
        let scene: Scene<EuclideanSpace> =
            create_scene_with_camera(2.0, 0.2, 0.3, &space, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(0, 0);
        let sample = scene.color_of_ray(&ray).unwrap();

        assert!(matches!(sample.ray_class, RayClass::Escaped(_)));
        assert_approx_eq_cie_tristimulus!(sample.color, CELESTIAL_SPHERE_COLOR_2, 1e-6);
    }

    #[test]
    fn test_color_of_ray_misses_sphere_schwarzschild() {
        let position = cartesian_to_spherical(&Point::new_cartesian(0.0, 10.0, 0.0, 0.0));
        let radius = 2.0;
        let r = position[1];
        let a = 1.0 - radius / r;
        let velocity = FourVector::new(1.0 / a, -(radius / r).sqrt(), 0.0, 0.0, position); // we have a freely falling observer here.

        let camera = Camera::new(
            position,
            velocity,
            PI / 2.0,
            11,
            11,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &Schwarzschild::new(radius, 1e-4),
        )
        .unwrap();
        let space = Schwarzschild::new(radius, 1e-4);
        let scene = create_scene_with_camera(2.0, 3.0, 4.0, &space, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(0, 0);
        let color = scene.color_of_ray(&ray).unwrap().color;

        // The camera is freely falling, so the aberration of the traced
        // (past-directed, physically arriving) photon differs from the old
        // outbound convention and the corner ray lands on the neighbouring
        // celestial checker cell.
        assert_approx_eq_cie_tristimulus!(color, CELESTIAL_SPHERE_COLOR_2, 1e-6);
    }

    #[test]
    fn test_color_of_ray_hits_horizon_schwarzschild() {
        let camera_position = cartesian_to_spherical(&Point::new_cartesian(0.0, -10.0, 0.0, 0.0));

        let radius = 1.0;
        let r = camera_position[1];
        let a = 1.0 - radius / r;
        let momentum = FourVector::new(-1.0 / a.sqrt(), 0.0, 0.0, 0.0, camera_position);

        let camera = Camera::new(
            camera_position,
            momentum,
            PI / 2.0,
            11,
            11,
            PI / 2.0,
            0.0,
            PI / 2.0,
            &Schwarzschild::new(radius, 1e-4),
        )
        .unwrap();
        let space = Schwarzschild::new(radius, 1e-4);
        let scene = create_scene_with_camera(0.5, 3.0, 4.0, &space, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(5, 5);
        let sample = scene.color_of_ray(&ray).unwrap();

        assert_eq!(sample.ray_class, RayClass::Captured);
        assert_eq!(
            sample.color,
            crate::rendering::light::radiance::Radiance::BLACK
        );
    }

    #[test]
    fn test_intersects_with_disk() {
        let camera = Camera::new(
            Point::new_cartesian(0.0, 7.0, 0.0, 0.8),
            FourVector::new(1.0, 0.0, 0.0, 0.0, Point::new_cartesian(0.0, 7.0, 0.0, 0.8)),
            PI / 4.0,
            101,
            101,
            0.0,
            0.0,
            0.0,
            &EuclideanSpace::new(),
        )
        .unwrap();
        let space = EuclideanSpace::new();
        let scene: Scene<EuclideanSpace> =
            create_scene_with_camera(1.0, 2.0, 7.0, &space, camera, 1e-12).unwrap();

        let ray = scene.camera.get_ray_for(0, 51);
        let color = scene.color_of_ray(&ray).unwrap().color;

        assert_approx_eq_cie_tristimulus!(
            color,
            CIETristimulus::new(
                0.022994536463607135,
                0.009197814585442854,
                0.12110455021248553,
                1.0
            ),
            1e-6
        );
    }

    struct ConstantAlphaTexture {
        color: CIETristimulus,
    }

    impl crate::rendering::texture::TextureMap for ConstantAlphaTexture {
        fn color_at_uv(
            &self,
            _: &crate::rendering::texture::UVCoordinates,
            _: &crate::rendering::texture::TemperatureData,
        ) -> Result<CIETristimulus, crate::rendering::error::RaytracerError> {
            Ok(self.color)
        }
    }

    #[test]
    fn translucent_hit_preserves_escape_info_until_opaque_or_captured() {
        use crate::rendering::integration::integrator::IntegrationConfiguration;
        use crate::rendering::texture::TextureData;
        use crate::scene_objects::objects::Objects;
        use crate::scene_objects::sphere::Sphere;
        use std::sync::Arc;

        // 1. Semi-transparent foreground (opacity 0.6 >= default 0.5 threshold)
        //    in Euclidean space: still reaches the celestial sphere, so `Hit`
        //    must retain its `EscapeInfo`.
        let space = EuclideanSpace::new();
        let pos = Point::new_cartesian(0.0, 10.0, 0.0, 0.0);
        let vel = FourVector::new(1.0, 0.0, 0.0, 0.0, pos);
        let camera = Camera::new(pos, vel, PI / 2.0, 11, 11, 0.0, 0.0, 0.0, &space).unwrap();
        let mut objects = Objects::new(&space);
        objects.add_object(Box::new(Sphere::new(
            2.0,
            Arc::new(ConstantAlphaTexture {
                // Two sphere surface crossings (entry + exit): per-hit alpha a
                // gives combined opacity 1 - (1 - a)^2. Choose a = 0.4 -> combined
                // opacity = 0.64 >= 0.5, transmittance = 0.36 > 1e-5.
                color: CIETristimulus::new(0.5, 0.25, 0.1, 0.4),
            }),
            Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
            0.0,
        )));
        let scene = Scene::new(
            IntegrationConfiguration::new(1000, 100.0, 0.05, 1e-8),
            objects,
            TextureData {
                celestial_map: Arc::new(ConstantAlphaTexture {
                    color: CIETristimulus::new(0.0, 0.0, 0.0, 1.0),
                }),
            },
            &space,
            camera,
            false,
            0.0,
        );
        let sample = scene.color_of_ray(&scene.camera.get_ray_for(5, 5)).unwrap();
        assert!(
            matches!(sample.ray_class, RayClass::Hit(Some(_))),
            "semi-transparent hit should retain background escape info, got {:?}",
            sample.ray_class
        );

        // 2. Same semi-transparent shell around a Schwarzschild horizon: the
        //    ray is captured behind the shell, so `Hit` must carry `None`.
        let bh = Schwarzschild::new(1.0, 1e-4);
        let bh_pos = Point::new_spherical(0.0, 10.0, PI / 2.0, 0.0);
        let a = 1.0 - 1.0 / bh_pos[1];
        let bh_vel = FourVector::new(1.0 / a.sqrt(), 0.0, 0.0, 0.0, bh_pos);
        let bh_camera = Camera::new(bh_pos, bh_vel, PI / 2.0, 11, 11, 0.0, PI, 0.0, &bh).unwrap();
        let mut bh_objects = Objects::new(&bh);
        bh_objects.add_object(Box::new(Sphere::new(
            2.0,
            Arc::new(ConstantAlphaTexture {
                color: CIETristimulus::new(0.5, 0.25, 0.1, 0.6),
            }),
            Point::new_cartesian(0.0, 0.0, 0.0, 0.0),
            0.0,
        )));
        let bh_scene = Scene::new(
            IntegrationConfiguration::new(10000, 100.0, 0.01, 1e-9),
            bh_objects,
            TextureData {
                celestial_map: Arc::new(ConstantAlphaTexture {
                    color: CIETristimulus::new(0.0, 0.0, 0.0, 1.0),
                }),
            },
            &bh,
            bh_camera,
            false,
            0.0,
        );
        let bh_sample = bh_scene
            .color_of_ray(&bh_scene.camera.get_ray_for(5, 5))
            .unwrap();
        assert_eq!(
            bh_sample.stop_reason,
            Some(crate::rendering::integration::integrator::StopReason::HorizonReached)
        );
        assert_eq!(bh_sample.ray_class, RayClass::Hit(None));
    }

    /// Where the sky is at infinity, an escaped ray samples it in the direction it travels. That
    /// is within (impact parameter) / (sphere radius) of the point where it crosses the sphere,
    /// but does not move with the sphere's radius, while that point does. Flat space keeps the
    /// point on the sphere.
    #[test]
    fn the_sky_is_sampled_in_the_escape_direction_where_it_is_at_infinity() {
        use crate::geometry::geometry::SupportQuantities;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use crate::rendering::scene::sky_angles;

        let space = Schwarzschild::new(2.0, 1e-4);
        let position = cartesian_to_spherical(&Point::new_cartesian(0.0, 30.0, 0.0, 4.0));
        let velocity = space.get_stationary_velocity_at(&position);
        let camera = Camera::new(
            position,
            velocity,
            PI / 2.0,
            11,
            11,
            0.0,
            PI / 2.0,
            0.3,
            &space,
        )
        .unwrap();
        let ray = camera.get_ray_for(1, 2);
        let unit = |(theta, phi): (f64, f64)| {
            nalgebra::Vector3::new(
                theta.sin() * phi.cos(),
                theta.sin() * phi.sin(),
                theta.cos(),
            )
        };
        let end_at = |radius: f64| {
            let integrator = Integrator::new(
                &space,
                IntegrationConfiguration::new(20_000, radius, 0.01, 1e-12),
            );
            let (path, _) = integrator.integrate(&ray).unwrap();
            path.steps.last().unwrap().clone()
        };
        let (near, far) = (end_at(2_000.0), end_at(200_000.0));
        let (sky_near, sky_far) = (
            unit(sky_angles(&space, &near)),
            unit(sky_angles(&space, &far)),
        );
        let point = |step: &crate::rendering::integration::integrator::Step<_>| {
            let spherical = step.x.get_as_spherical();
            unit((spherical[1], spherical[2]))
        };
        // The direction has converged at the nearer sphere; the crossing point has not.
        assert!((sky_near - sky_far).norm() < 1e-5);
        assert!((point(&near) - point(&far)).norm() > 1e-3);
        // Far out the two agree.
        assert!((sky_far - point(&far)).norm() < 1e-3);

        let flat = EuclideanSpace::new();
        let x = Point::new_cartesian(0.0, 3.0, 4.0, 12.0);
        let step = crate::rendering::integration::integrator::Step {
            x,
            p: FourVector::new(1.0, 1.0, 0.0, 0.0, x),
            t: 0.0,
            step: 0,
            walls: crate::geometry::quotient::Walls::NONE,
        };
        let (theta, phi) = sky_angles(&flat, &step);
        assert!(
            (unit((theta, phi)) - nalgebra::Vector3::new(3.0, 4.0, 12.0) / 13.0).norm() < 1e-12
        );
    }

    /// The same rays through the same scene in the two Kerr geometries, whose solvers, charts
    /// and parameters differ (separated equations in Mino time with a chart switch near the
    /// axis; a Hamiltonian in Kerr-Schild coordinates): the colours must agree. The disc reaches
    /// from outside the ISCO to near the horizon, so its hits cover gas on circular orbits,
    /// whose redshift comes from the ray's conserved quantities, and plunging gas, whose
    /// redshift needs the momentum at the hit.
    #[test]
    fn both_kerr_geometries_render_the_same_colours() {
        use crate::geometry::atlases::Atlas;
        use crate::geometry::atlases::kerr::KerrChart;
        use crate::geometry::coordinates::conversion::CartesianConvertible;
        use crate::geometry::geometry::{Geometry, SupportQuantities};
        use crate::geometry::spacetimes::kerr::Kerr;
        use crate::geometry::spacetimes::kerr_bl::KerrBL;
        use crate::rendering::integration::integrator::IntegrationConfiguration;
        use crate::rendering::light::color::Color;
        use crate::rendering::light::temperature::ConstantTemperatureComputer;
        use crate::rendering::ray::Ray;
        use crate::rendering::texture::{BlackBodyMapper, CheckerMapper, TextureData};
        use crate::scene_objects::disc::Disc;
        use crate::scene_objects::objects::Objects;
        use std::sync::Arc;

        fn scene<G: Geometry>(geometry: &G, camera: Camera<G::Chart>) -> Scene<'_, G> {
            let sky = Arc::new(CheckerMapper::new(
                0.0,
                7.0,
                7.0,
                Color::new(0, 255, 0, 255),
                Color::new(0, 100, 0, 255),
            ));
            let mut objects = Objects::new(geometry);
            objects.add_object(Box::new(Disc::new(
                1.6,
                12.0,
                Arc::new(BlackBodyMapper::new(0.0)),
                Box::new(ConstantTemperatureComputer::new(6000.0)),
                1.0,
            )));
            Scene::new(
                IntegrationConfiguration::new(30_000, 2_000.0, 0.001, 1e-11),
                objects,
                TextureData { celestial_map: sky },
                geometry,
                camera,
                false,
                5000.0,
            )
        }

        let (r_s, a) = (2.0, 0.9);
        let (bl, ks) = (KerrBL::new(r_s, a, 1e-4), Kerr::new(r_s, a, 1e-4));
        let ks_chart = ks.kerr_schild_chart();
        let position = KerrChart::point_from_cartesian(
            bl.boyer_lindquist_chart(),
            &Point::new_cartesian(0.0, -20.0, 3.0, 9.0),
        );
        let ks_position = position.chart.transition_point(&position, ks_chart);
        let n = 9;
        let bl_scene = scene(
            &bl,
            Camera::new(
                position,
                bl.get_zamo_velocity_at(&position),
                0.6,
                n,
                n,
                0.0,
                -PI,
                0.0,
                &bl,
            )
            .unwrap(),
        );
        let ks_scene = scene(
            &ks,
            Camera::new(
                ks_position,
                ks.get_zamo_velocity_at(&ks_position),
                0.6,
                n,
                n,
                0.0,
                -PI,
                0.0,
                &ks,
            )
            .unwrap(),
        );

        let (mut hits, mut inside_isco) = (0, 0);
        for (row, col) in (0..n).flat_map(|row| (0..n).map(move |col| (row, col))) {
            let ray = bl_scene.camera.get_ray_for(row, col);
            let ks_ray = Ray::new(
                row,
                col,
                ks_position,
                ray.momentum
                    .at
                    .chart
                    .transition_four_vector(&ray.momentum, ks_chart),
            );
            let (bl_sample, ks_sample) = (
                bl_scene.color_of_ray(&ray).unwrap(),
                ks_scene.color_of_ray(&ks_ray).unwrap(),
            );
            assert_eq!(
                std::mem::discriminant(&bl_sample.ray_class),
                std::mem::discriminant(&ks_sample.ray_class),
                "pixel ({row}, {col})"
            );
            if matches!(bl_sample.ray_class, RayClass::Hit(_)) {
                hits += 1;
                // The hottest pixels: gas deep in the plunging region is redshifted away.
                if bl_sample.stop_reason
                    == Some(crate::rendering::integration::integrator::StopReason::HorizonReached)
                {
                    inside_isco += 1;
                }
            }
            let (x, y) = (bl_sample.color, ks_sample.color);
            let difference = (x.x - y.x).abs() + (x.y - y.y).abs() + (x.z - y.z).abs();
            let scale = x.y.abs() + y.y.abs();
            assert!(
                difference <= 2e-4 * scale,
                "pixel ({row}, {col}): {x:?} vs {y:?}"
            );
        }
        assert!(hits >= 15, "{hits} rays hit the disc");
        assert!(inside_isco >= 1, "{inside_isco} hits behind which the ray fell in");
    }
}
