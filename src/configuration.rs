use serde::{Deserialize, Serialize};

/// A scene file.
#[derive(Deserialize, Serialize, Default, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub struct RenderConfig {
    /// The spacetime or space the scene is in.
    pub geometry_type: GeometryType,
    /// The objects in the scene. An empty list is `objects = []`.
    pub objects: Vec<ObjectsConfig>,
    /// The texture of the celestial sphere, the background.
    pub celestial_texture: TextureConfig,
    /// Temperature of the background in Kelvin, for a `BlackBody` texture.
    pub celestial_temperature: f64,
    /// Which observer the camera is boosted to. Defaults to the static
    /// (Killing) observer so all geometries behave identically; use `Zamo`
    /// for close-in or ergosphere cameras (static observers do not exist
    /// there), or `Explicit` to pin a four-velocity in the geometry's native
    /// chart coordinates.
    #[serde(default)]
    pub camera_velocity: CameraVelocityConfig,
    /// Adaptive supersampling quality and edge-detection controls.
    #[serde(default)]
    pub adaptive_sampling: AdaptiveSamplingConfig,
    /// Optional Gaia DR3 star catalogue rendered as point sources on the
    /// celestial sphere. It is downloaded by scripts/gaia/download.py.
    /// When omitted, only `celestial_texture` is used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub star_catalog: Option<StarCatalogConfig>,
    /// In a quotient space (`FlatQuotient`, `SphericalQuotient`, `HyperbolicQuotient`), dim
    /// each copy of an object by this factor for every wall of the fundamental domain the ray
    /// crossed to reach it: the copy n walls away is seen at `wrap_fade`^n of its brightness,
    /// as opaque as ever. Unset or 1: every copy as bright.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wrap_fade: Option<f64>,
}

/// Stars as point sources, from a catalogue.
#[derive(Deserialize, Serialize, Debug, PartialEq, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub struct StarCatalogConfig {
    /// Path to the Parquet catalogue produced by `scripts/gaia/download.py`.
    pub path: String,
    /// Linear multiplier applied to each star's summed flux before it is
    /// written to the celestial sphere. Raise it to make the star field
    /// brighter relative to the tone-mapping exposure.
    #[serde(default = "default_star_flux_scale")]
    pub flux_scale: f64,
    /// Winding spread (in radians) across a traced tube's four corners above
    /// which the tube is subdivided before gathering stars. A tube whose
    /// corners have wound past this much relative angle straddles a caustic
    /// (photon ring), where the solid-angle magnification is unreliable, so it
    /// is split into four sub-tubes instead. Defaults to π.
    #[serde(default = "default_winding_spread_threshold")]
    pub winding_spread_threshold: f64,
    /// Maximum number of subdivision levels for a tube near the photon ring
    /// (0 disables subdivision, 1 permits one split). Each split traces five
    /// shared samples and creates four children; at most `4^depth` leaves.
    /// At the limit, escaped tubes use their finite area ratio and mixed
    /// tubes retain the corner-`a` fallback. Invalid areas or failed child
    /// rays are reported as render errors.
    #[serde(default = "default_max_subdivision_depth")]
    pub max_subdivision_depth: usize,
    /// Gather stars against a curved, arc-following tube boundary instead of
    /// the flat-quad corners, which fills gaps in the lensed star ring. Costs
    /// more near the critical curve, so it is opt-in for ring-heavy scenes. The
    /// `--curved-star-membership` CLI flag forces it on regardless of this.
    #[serde(default)]
    pub curved_star_membership: bool,
    /// Optional upper bound on a tube's lensing magnification `A/B`. Near a
    /// caustic (the photon/Einstein ring) the footprint collapses and the ratio
    /// blows up into resolution-dependent fireflies; a cap bounds it. Omit for
    /// no cap.
    #[serde(default)]
    pub magnification_cap: Option<f64>,
    /// Optional rigid rotation of the celestial sphere, so which patch of the
    /// catalogue sits behind the hole stops being dictated by where the camera
    /// has to stand. Without it, camera position fixes both the inclination to
    /// the spin axis and the sky behind, which are unrelated choices.
    #[serde(default)]
    pub rotation: Option<SkyRotationConfig>,
}

/// The rotation that carries catalogue direction `from` onto scene direction
/// `to`, taking the shortest path. Both are read as vectors and normalised, so
/// any scale works; `to` is typically the direction the camera looks along.
#[derive(Deserialize, Serialize, Debug, PartialEq, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub struct SkyRotationConfig {
    /// Direction in the catalogue.
    pub from: [f64; 3],
    /// Direction in the scene.
    pub to: [f64; 3],
}

impl SkyRotationConfig {
    /// The rotation itself, or an error naming why the pair cannot define one:
    /// a non-finite or zero-length vector, or an exactly antipodal pair, which
    /// leaves the rotation axis undetermined.
    pub fn rotation(&self) -> Result<nalgebra::Rotation3<f64>, String> {
        let from = Self::unit(&self.from, "from")?;
        let to = Self::unit(&self.to, "to")?;
        nalgebra::Rotation3::rotation_between(&from, &to).ok_or_else(|| {
            format!(
                "star_catalog.rotation cannot map {:?} onto {:?}: the directions are antipodal,                  which leaves the rotation axis undetermined. Nudge either one off the axis.",
                self.from, self.to
            )
        })
    }

    fn unit(v: &[f64; 3], name: &str) -> Result<nalgebra::Vector3<f64>, String> {
        let vector = nalgebra::Vector3::new(v[0], v[1], v[2]);
        if !vector.iter().all(|c| c.is_finite()) {
            return Err(format!(
                "star_catalog.rotation.{name} must be finite (got {v:?})"
            ));
        }
        vector
            .try_normalize(0.0)
            .ok_or_else(|| format!("star_catalog.rotation.{name} must not be the zero vector"))
    }
}

impl StarCatalogConfig {
    /// Reject parameter values that would silently corrupt the render: a
    /// non-finite or negative flux, a non-positive winding threshold, or a cap
    /// that is not strictly positive (a cap of 0 zeroes every tube's ratio and
    /// drops all stars).
    pub fn validate(&self) -> Result<(), String> {
        if !self.flux_scale.is_finite() || self.flux_scale < 0.0 {
            return Err(format!(
                "star_catalog.flux_scale must be finite and non-negative (got {})",
                self.flux_scale
            ));
        }
        if !self.winding_spread_threshold.is_finite() || self.winding_spread_threshold <= 0.0 {
            return Err(format!(
                "star_catalog.winding_spread_threshold must be finite and positive (got {})",
                self.winding_spread_threshold
            ));
        }
        if let Some(cap) = self.magnification_cap
            && (!cap.is_finite() || cap <= 0.0)
        {
            return Err(format!(
                "star_catalog.magnification_cap must be finite and positive (got {cap})"
            ));
        }
        if let Some(rotation) = &self.rotation {
            rotation.rotation()?;
        }
        Ok(())
    }
}

fn default_star_flux_scale() -> f64 {
    1.0
}

fn default_winding_spread_threshold() -> f64 {
    std::f64::consts::PI
}

fn default_max_subdivision_depth() -> usize {
    6
}

/// Extra rays for pixels that differ from their neighbours.
#[derive(Deserialize, Serialize, Clone, Debug, PartialEq)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
#[serde(default)]
pub struct AdaptiveSamplingConfig {
    /// Whether pixels are supersampled at all.
    pub enabled: bool,
    /// Number of strata along each pixel axis. The number of additional rays
    /// for a selected pixel is `samples_per_axis.pow(2)`.
    pub samples_per_axis: usize,
    /// Relative luminance difference to a neighbour from which a pixel is supersampled.
    pub luminance_contrast_threshold: f64,
    /// Opacity difference to a neighbour from which a pixel is supersampled.
    pub opacity_contrast_threshold: f64,
    /// Linear CIE Y floor below which contrast alone does not trigger sampling.
    /// `None` (the default) derives it per frame as a small fraction of the
    /// 99th-percentile luminance, so it tracks the disc brightness without a
    /// scene-specific constant. The derived value is section-relative, so a
    /// cropped section render is not byte-identical to the full frame there;
    /// set an explicit value for fully deterministic crops.
    pub minimum_luminance: Option<f64>,
    /// Accumulated object opacity required to classify a ray as an object hit.
    pub object_hit_opacity_threshold: f64,
    /// When true (default), pairs of `Escaped` (background / see-through) rays
    /// are never supersampled on contrast alone. This skips the high-frequency
    /// star field. Set false to also anti-alias a bright semi-transparent disc,
    /// at the cost of supersampling bright background stars too.
    pub exclude_background_contrast: bool,
}

impl Default for AdaptiveSamplingConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            samples_per_axis: 4,
            luminance_contrast_threshold: 0.15,
            opacity_contrast_threshold: 0.1,
            minimum_luminance: None,
            object_hit_opacity_threshold: 0.5,
            exclude_background_contrast: true,
        }
    }
}

impl AdaptiveSamplingConfig {
    pub fn validate(&self) -> Result<(), String> {
        if self.samples_per_axis == 0 {
            return Err("adaptive_sampling.samples_per_axis must be greater than zero".to_string());
        }
        for (name, value) in [
            (
                "luminance_contrast_threshold",
                self.luminance_contrast_threshold,
            ),
            (
                "opacity_contrast_threshold",
                self.opacity_contrast_threshold,
            ),
            (
                "object_hit_opacity_threshold",
                self.object_hit_opacity_threshold,
            ),
        ] {
            if !value.is_finite() || !(0.0..=1.0).contains(&value) {
                return Err(format!(
                    "adaptive_sampling.{name} must be finite and between 0 and 1 (got {value})"
                ));
            }
        }
        if let Some(value) = self.minimum_luminance
            && (!value.is_finite() || value < 0.0)
        {
            return Err(format!(
                "adaptive_sampling.minimum_luminance must be finite and non-negative (got {value})"
            ));
        }
        Ok(())
    }
}

/// The observer whose view is rendered.
#[derive(Deserialize, Serialize, Default, Debug, PartialEq, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum CameraVelocityConfig {
    /// Static (Killing) observer: at rest relative to infinity. Not defined
    /// inside the ergosphere of a spinning hole.
    #[default]
    StaticObserver,
    /// Zero angular momentum observer (locally non-rotating frame):
    /// co-rotates with frame dragging, exists everywhere outside the horizon.
    Zamo,
    /// Explicit four-velocity components in the geometry's native chart.
    /// Must be future-directed and normalized (u.u = +/-1 per signature).
    Explicit { components: [f64; 4] },
}

/// The spacetimes and spaces.
#[derive(Deserialize, Serialize, Default, Debug, PartialEq, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum GeometryType {
    #[default]
    /// Flat space in Cartesian coordinates.
    Euclidean,
    /// Flat space in spherical coordinates.
    EuclideanSpherical,
    /// A black hole without spin.
    Schwarzschild {
        /// Schwarzschild radius 2M; the unit of length is free.
        radius: f64,
        /// A ray counts as captured at this distance outside the horizon.
        horizon_epsilon: f64,
    },
    /// A spinning black hole in Kerr-Schild coordinates, which go through the horizon.
    Kerr {
        /// Schwarzschild radius 2M; the unit of length is free.
        radius: f64,
        /// Spin a = J/M, a length like `radius`: extremal at `radius` / 2, a naked singularity beyond.
        a: f64,
        /// A ray counts as captured at this distance outside the horizon.
        horizon_epsilon: f64,
    },
    /// A spinning black hole in Boyer-Lindquist coordinates, faster than `Kerr` outside the horizon.
    KerrBL {
        /// Schwarzschild radius 2M; the unit of length is free.
        radius: f64,
        /// Spin a = J/M, a length like `radius`: extremal at `radius` / 2, a naked singularity beyond.
        a: f64,
        /// A ray counts as captured at this distance outside the horizon.
        horizon_epsilon: f64,
    },
    /// The static closed universe R x S^3 of radius `radius`. The Cartesian view (camera
    /// position, triangle vertices) is the north stereographic chart in units of the radius:
    /// the origin is the north pole, the unit sphere the equator, the south pole at infinity.
    HyperSphere {
        radius: f64,
    },
    /// A flat closed universe: the cube of side `size` centred at `centre` (default the origin)
    /// with opposite faces glued, by translation or, for the z faces, as `kind` says (see
    /// `FlatQuotientKind`). The camera must be inside the cube, and objects should be: each is
    /// seen in every copy of the cube. Rays travel `max_distance` (default eight cube sides),
    /// up to the end of the integration step that gets there; one that has hit nothing by then
    /// shows black.
    FlatQuotient {
        kind: FlatQuotientKind,
        size: f64,
        #[serde(default)]
        centre: (f64, f64, f64),
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_distance: Option<f64>,
    },
    /// A spherical closed universe: R x S^3 of radius `radius`, as `HyperSphere`, modulo the
    /// finite group of unit quaternions `kind` names (see `SphericalQuotientKind`), acting by left
    /// multiplication. The fundamental domain is the group's Dirichlet domain about the north
    /// pole, the origin of the Cartesian view; the camera must be inside it, and objects should
    /// be. Rays travel `max_distance`, by default as far as needed before every ray repeats:
    /// pi R (half a great circle) if the group contains -1, as I*, Q8 and L(p, 1) for even p
    /// do, else 2 pi R.
    SphericalQuotient {
        kind: SphericalQuotientKind,
        radius: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_distance: Option<f64>,
    },
    /// The static open universe R x H^3, hyperbolic space of curvature radius `radius`. The
    /// Cartesian view (camera position, triangle vertices) is the Poincare ball: the unit ball,
    /// its boundary the sphere at infinity, the point at distance d from the origin in direction n
    /// at tanh(d / 2R) n. Rays escape once they are `escape_distance` (default 20, in units of R;
    /// it replaces --max-radius) from the origin and show the celestial texture in the direction
    /// of the point at infinity they head for.
    Hyperbolic {
        radius: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        escape_distance: Option<f64>,
    },
    /// A hyperbolic closed universe: R x H^3 of radius `radius`, as `Hyperbolic`, modulo the
    /// group `kind` names (see `HyperbolicQuotientKind`); the fundamental domain is a polyhedron
    /// around the origin of the Cartesian view, the camera must be inside it, and objects should
    /// be. Rays travel `max_distance` (default 12 R: copies shrink and neighbouring rays separate
    /// like e^d, so farther the image is sub-pixel and no longer converges); one that has hit
    /// nothing by then shows black.
    HyperbolicQuotient {
        kind: HyperbolicQuotientKind,
        radius: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_distance: Option<f64>,
    },
}

/// Cube sides a ray in a `FlatQuotient` travels by default.
const DEFAULT_FLAT_QUOTIENT_DISTANCE: f64 = 8.0;

use crate::geometry::geometry::RenderableGeometry;
use crate::geometry::quotient::QuotientSpace;
use crate::geometry::spacetimes::euclidean::EuclideanSpace;
use crate::geometry::spacetimes::euclidean_spherical::EuclideanSpaceSpherical;
pub use crate::geometry::spacetimes::flat_quotient::FlatQuotientKind;
use crate::geometry::spacetimes::hyperbolic::{DEFAULT_ESCAPE_DISTANCE, Hyperbolic};
pub use crate::geometry::spacetimes::hyperbolic_quotient::HyperbolicQuotientKind;
use crate::geometry::spacetimes::hypersphere::HyperSphere;
use crate::geometry::spacetimes::kerr::Kerr;
use crate::geometry::spacetimes::kerr_bl::KerrBL;
use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
pub use crate::geometry::spacetimes::spherical_quotient::SphericalQuotientKind;

impl GeometryType {
    pub fn get_renderable_geometry(&self) -> Box<dyn RenderableGeometry> {
        match self {
            GeometryType::Euclidean => Box::new(EuclideanSpace::new()),
            GeometryType::EuclideanSpherical => Box::new(EuclideanSpaceSpherical::new()),
            GeometryType::Schwarzschild {
                radius,
                horizon_epsilon,
            } => Box::new(Schwarzschild::new(*radius, *horizon_epsilon)),
            GeometryType::Kerr {
                radius,
                a,
                horizon_epsilon,
            } => Box::new(Kerr::new(*radius, *a, *horizon_epsilon)),
            GeometryType::KerrBL {
                radius,
                a,
                horizon_epsilon,
            } => Box::new(KerrBL::new(*radius, *a, *horizon_epsilon)),
            GeometryType::HyperSphere { radius } => Box::new(HyperSphere { radius: *radius }),
            GeometryType::FlatQuotient {
                kind,
                size,
                centre,
                max_distance,
            } => Box::new(QuotientSpace::flat(
                *kind,
                *size,
                nalgebra::Vector3::new(centre.0, centre.1, centre.2),
                max_distance.unwrap_or(DEFAULT_FLAT_QUOTIENT_DISTANCE * size),
            )),
            GeometryType::SphericalQuotient {
                kind,
                radius,
                max_distance,
            } => Box::new(QuotientSpace::spherical(*kind, *radius, *max_distance)),
            GeometryType::Hyperbolic {
                radius,
                escape_distance,
            } => Box::new(Hyperbolic {
                radius: *radius,
                escape_distance: escape_distance.unwrap_or(DEFAULT_ESCAPE_DISTANCE),
            }),
            GeometryType::HyperbolicQuotient {
                kind,
                radius,
                max_distance,
            } => Box::new(QuotientSpace::hyperbolic(*kind, *radius, *max_distance)),
        }
    }
}

/// The colour of a surface.
#[derive(Deserialize, Serialize, Debug, PartialEq, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum TextureConfig {
    /// An image file.
    Bitmap {
        /// Exponent of the redshift that scales the brightness; 0 leaves the texture as it is.
        beaming_exponent: f64,
        /// Path of the image, relative to the working directory.
        path: String,
    },
    /// A checkerboard.
    Checker {
        /// Exponent of the redshift that scales the brightness; 0 leaves the texture as it is.
        beaming_exponent: f64,
        /// Number of cells across the texture.
        width: f64,
        /// Number of cells down the texture.
        height: f64,
        /// Red, green and blue of the first colour, 0 to 255.
        color1: (u8, u8, u8),
        /// Red, green and blue of the second colour, 0 to 255.
        color2: (u8, u8, u8),
    },
    /// The colour of a black body at the object's temperature, shifted by the redshift.
    BlackBody {
        /// Further exponent of the redshift on top of the physical brightness; 0 is physical.
        beaming_exponent: f64,
    },
}

impl Default for TextureConfig {
    fn default() -> Self {
        TextureConfig::BlackBody {
            beaming_exponent: 0.0,
        }
    }
}

fn default_disc_flux_scale() -> f64 {
    1.0
}

/// The chart a triangle is defined in: its vertices, given in the Cartesian view, span a
/// coordinate-flat triangle in that chart. Prefer Cartesian-like charts (Cartesian, Kerr-Schild)
/// where the geometry has one; in polar charts keep triangles small compared with r.
#[derive(Deserialize, Serialize, Default, Debug, PartialEq, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum HomeChartConfig {
    /// The chart the integrator uses at the triangle's centroid: the geometry's own chart, or for
    /// rotated spherical atlases the rotation that keeps the triangle away from the poles. On the
    /// 3-sphere the stereographic chart whose origin is nearer: north inside the unit sphere of
    /// the Cartesian view (the equator), south outside.
    #[default]
    Automatic,
    Cartesian,
    /// Spherical coordinates whose frame is rotated by `rotation` degrees about the x-axis.
    Spherical {
        rotation: f64,
    },
    BoyerLindquist,
    KerrSchild,
    /// Stereographic coordinates of the 3-sphere centred on the north pole, the Cartesian view.
    StereographicNorth,
    /// Stereographic coordinates centred on the south pole, the inversion of the north ones.
    StereographicSouth,
}

/// The objects.
#[derive(Deserialize, Serialize, Debug, Clone)]
#[cfg_attr(test, derive(schemars::JsonSchema))]
pub enum ObjectsConfig {
    /// A sphere at rest.
    Sphere {
        radius: f64,
        /// Centre in the Cartesian view.
        position: (f64, f64, f64),
        texture: TextureConfig,
        /// Temperature in Kelvin, for a `BlackBody` texture.
        temperature: f64,
    },
    /// A thin disc in the equatorial plane, its gas on circular orbits.
    Disc {
        /// Inner radius. With a `BlackBody` texture the disc is dark inside the innermost stable
        /// circular orbit.
        inner_radius: f64,
        outer_radius: f64,
        texture: TextureConfig,
        /// Highest temperature of the disc in Kelvin, for a `BlackBody` texture.
        temperature: f64,
        /// Multiplier on the emitted light, to match a star field's brightness.
        #[serde(default = "default_disc_flux_scale")]
        flux_scale: f64,
    },
    /// A disc of glowing, absorbing gas with noise in its density.
    VolumetricDisc {
        inner_radius: f64,
        outer_radius: f64,
        texture: TextureConfig,
        /// Highest temperature of the disc in Kelvin, for a `BlackBody` texture.
        temperature: f64,
        /// Axis of the disc; by default the z-axis.
        axis: Option<(f64, f64, f64)>,
        /// Octaves of the density noise; those too fine for `step_size` are left out.
        num_octaves: usize,
        /// Seed of the density noise.
        perlin_seed: Option<u32>,
        /// Not used any more, but still required.
        max_steps: usize,
        /// Distance between samples along the ray.
        step_size: f64,
        /// Scale height of the gas, which thins out as a Gaussian.
        thickness: f64,
        /// Multiplier on the density.
        density_multiplier: f64,
        /// Optional artistic (T / T_ref)^4 emission weighting. Omit for physical emission.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        brightness_reference_temperature: Option<f64>,
        /// Absorption per unit of density and length.
        absorption: f64,
        /// Scattering out of the ray per unit of density and length.
        scattering: f64,
        /// Scale of the noise in each direction: larger is finer.
        noise_scale: (f64, f64, f64),
        /// Added to the noise before it is cut off at zero: larger leaves fewer gaps.
        noise_offset: f64,
        /// Multiplier on the emitted light, to match a star field's brightness.
        #[serde(default = "default_disc_flux_scale")]
        flux_scale: f64,
    },
    /// A static, two-sided triangle, flat in its home chart.
    ///
    /// Scene setup checks every triangle once and warns (never fails) when it deviates from
    /// the triangle flat in the Cartesian view by more than `flatness_tolerance` relative to its
    /// distance from the origin (on the 3-sphere: from the geodesic triangle, relative to the
    /// radius; seams between triangles in different home charts open by about
    /// that much), has a vertex near a pole of its home chart, spans more than pi/2 in azimuth,
    /// reaches inside the horizon or touches a naked singular disc.
    Triangle {
        /// Vertices in the Cartesian view.
        vertices: [(f64, f64, f64); 3],
        /// Texture coordinates of the vertices; by default (0, 0), (1, 0) and (0, 1).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        uvs: Option<[(f64, f64); 3]>,
        #[serde(default)]
        home_chart: HomeChartConfig,
        texture: TextureConfig,
        temperature: f64,
        /// Bound on the relative flatness deviation before scene setup warns; default 1e-4.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        flatness_tolerance: Option<f64>,
    },
    /// The triangles of a Wavefront OBJ file (`v`, `vt` and `f` lines; polygons are split into
    /// fans), each one like a `Triangle` with that home chart and material: vertices in the
    /// Cartesian view, texture coordinates from `vt` where every corner of a face has one.
    /// Scene setup checks them like configured triangles and warns once per check.
    TriangleMesh {
        /// Path of the OBJ file, relative to the working directory.
        path: String,
        #[serde(default)]
        home_chart: HomeChartConfig,
        texture: TextureConfig,
        temperature: f64,
        /// Bound on the relative flatness deviation before scene setup warns; default 1e-4.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        flatness_tolerance: Option<f64>,
    },
}

impl Default for ObjectsConfig {
    fn default() -> Self {
        ObjectsConfig::Sphere {
            radius: 1.0,
            position: (0.0, 0.0, 0.0),
            texture: TextureConfig::default(),
            temperature: 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::configuration::{
        AdaptiveSamplingConfig, GeometryType, HomeChartConfig, ObjectsConfig, RenderConfig,
        SphericalQuotientKind, TextureConfig,
    };

    #[test]
    fn adaptive_sampling_partial_config_uses_defaults() {
        let config: AdaptiveSamplingConfig = toml::from_str("samples_per_axis = 2").unwrap();
        assert_eq!(
            config,
            AdaptiveSamplingConfig {
                samples_per_axis: 2,
                ..Default::default()
            }
        );
        config.validate().unwrap();
    }

    #[test]
    fn adaptive_sampling_accepts_boundary_values() {
        AdaptiveSamplingConfig {
            luminance_contrast_threshold: 0.0,
            opacity_contrast_threshold: 1.0,
            minimum_luminance: Some(0.0),
            object_hit_opacity_threshold: 1.0,
            ..Default::default()
        }
        .validate()
        .unwrap();
    }

    #[test]
    fn adaptive_sampling_rejects_invalid_values() {
        let invalid_configs = [
            AdaptiveSamplingConfig {
                samples_per_axis: 0,
                ..Default::default()
            },
            AdaptiveSamplingConfig {
                luminance_contrast_threshold: -0.1,
                ..Default::default()
            },
            AdaptiveSamplingConfig {
                luminance_contrast_threshold: f64::NAN,
                ..Default::default()
            },
            AdaptiveSamplingConfig {
                opacity_contrast_threshold: 1.1,
                ..Default::default()
            },
            AdaptiveSamplingConfig {
                object_hit_opacity_threshold: f64::INFINITY,
                ..Default::default()
            },
            AdaptiveSamplingConfig {
                minimum_luminance: Some(-0.1),
                ..Default::default()
            },
            AdaptiveSamplingConfig {
                minimum_luminance: Some(f64::INFINITY),
                ..Default::default()
            },
        ];

        for config in invalid_configs {
            assert!(config.validate().is_err(), "accepted {config:?}");
        }
    }

    #[test]
    fn test_serialize() {
        let config = RenderConfig {
            celestial_texture: TextureConfig::Bitmap {
                beaming_exponent: 3.0,
                path: String::from("resources/celestial_sphere.png"),
            },
            celestial_temperature: 1500.0,
            geometry_type: GeometryType::Schwarzschild {
                radius: 2.0,
                horizon_epsilon: 1e-4,
            },
            camera_velocity: Default::default(),
            adaptive_sampling: Default::default(),
            star_catalog: None,
            wrap_fade: None,
            objects: vec![
                ObjectsConfig::Sphere {
                    radius: 1.0,
                    position: (1.1, 2.2, 3.3),
                    texture: TextureConfig::Bitmap {
                        beaming_exponent: 3.0,
                        path: String::from("resources/sphere.png"),
                    },
                    temperature: 4500.0,
                },
                ObjectsConfig::Disc {
                    inner_radius: 1.0,
                    outer_radius: 3.0,
                    texture: TextureConfig::Checker {
                        beaming_exponent: 3.0,
                        width: 0.5,
                        height: 0.5,
                        color1: (255, 0, 0),
                        color2: (0, 0, 255),
                    },
                    temperature: 5500.0,
                    flux_scale: 1.0,
                },
                ObjectsConfig::Sphere {
                    radius: 0.5,
                    position: (4.4, 5.5, 6.6),
                    texture: TextureConfig::BlackBody {
                        beaming_exponent: 3.0,
                    },
                    temperature: 6500.0,
                },
                ObjectsConfig::Triangle {
                    vertices: [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)],
                    uvs: Some([(0.0, 0.0), (2.0, 0.0), (0.0, 2.0)]),
                    home_chart: HomeChartConfig::Spherical { rotation: 90.0 },
                    texture: TextureConfig::BlackBody {
                        beaming_exponent: 0.0,
                    },
                    temperature: 3000.0,
                    flatness_tolerance: Some(1e-3),
                },
                ObjectsConfig::Triangle {
                    vertices: [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)],
                    uvs: None,
                    home_chart: HomeChartConfig::KerrSchild,
                    texture: TextureConfig::BlackBody {
                        beaming_exponent: 0.0,
                    },
                    temperature: 3000.0,
                    flatness_tolerance: None,
                },
            ],
        };

        let config_str = toml::to_string(&config).expect("RenderConfig must be serialisable");

        // Round-trip via string: deserialising and re-serialising must produce
        // an identical TOML representation. RenderConfig and ObjectsConfig do
        // not derive PartialEq, so we compare the canonical TOML form rather
        // than the structs directly.
        let round_tripped: RenderConfig =
            toml::from_str(&config_str).expect("serialised RenderConfig must deserialise");
        let round_tripped_str =
            toml::to_string(&round_tripped).expect("round-tripped RenderConfig must reserialise");
        assert_eq!(config_str, round_tripped_str);
    }

    #[test]
    fn test_deserialize() {
        let toml_str = r#"
            celestial_temperature = 1500.0

            [celestial_texture.Bitmap]
            beaming_exponent = 3.0
            path = "resources/celestial_sphere.png"

            [geometry_type.Schwarzschild]
            radius = 2.0
            horizon_epsilon = 1e-4

            [[objects]]

            [objects.Sphere]
            radius = 1.0
            position = [1.1, 2.2, 3.3]
            temperature = 5500.0

            [objects.Sphere.texture.Bitmap]
            beaming_exponent = 3.0
            path = "resources/sphere.png"

            [[objects]]

            [objects.Disc]
            inner_radius = 1.0
            outer_radius = 3.0
            temperature = 6500.0

            [objects.Disc.texture.Checker]
            beaming_exponent = 3.0
            width = 0.5
            height = 0.5
            color1 = [255, 0, 0]
            color2 = [0, 0, 255]
        "#;

        let config: RenderConfig = toml::from_str(toml_str).unwrap();
        assert_eq!(
            config.celestial_texture,
            TextureConfig::Bitmap {
                beaming_exponent: 3.0,
                path: String::from("resources/celestial_sphere.png"),
            }
        );
        assert_eq!(config.celestial_temperature, 1500.0);

        assert_eq!(
            config.geometry_type,
            GeometryType::Schwarzschild {
                radius: 2.0,
                horizon_epsilon: 1e-4,
            }
        );
        assert_eq!(config.objects.len(), 2);
        if let ObjectsConfig::Sphere {
            radius,
            position,
            texture,
            temperature,
        } = &config.objects[0]
        {
            assert_eq!(*radius, 1.0);
            assert_eq!(position.0, 1.1);
            assert_eq!(position.1, 2.2);
            assert_eq!(position.2, 3.3);
            assert_eq!(
                texture,
                &TextureConfig::Bitmap {
                    beaming_exponent: 3.0,
                    path: String::from("resources/sphere.png"),
                }
            );
            assert_eq!(*temperature, 5500.0);
        } else {
            panic!("Expected first object to be a Sphere");
        }

        if let ObjectsConfig::Disc {
            inner_radius,
            outer_radius,
            texture: _,
            temperature,
            ..
        } = &config.objects[1]
        {
            assert_eq!(*inner_radius, 1.0);
            assert_eq!(*outer_radius, 3.0);
            assert_eq!(*temperature, 6500.0);
        } else {
            panic!("Expected second object to be a Disc");
        }
    }

    #[test]
    fn triangle_config_parses_with_and_without_options() {
        let triangle = |options: &str| {
            let toml_str = format!(
                r#"
                [Triangle]
                vertices = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
                temperature = 3000.0
                {options}

                [Triangle.texture.BlackBody]
                beaming_exponent = 0.0
                "#
            );
            match toml::from_str(&toml_str).unwrap() {
                ObjectsConfig::Triangle {
                    vertices,
                    uvs,
                    home_chart,
                    ..
                } => (vertices, uvs, home_chart),
                _ => panic!("Expected a Triangle"),
            }
        };

        let (vertices, uvs, home_chart) = triangle("");
        assert_eq!(vertices[2], (0.0, 0.0, 1.0));
        assert_eq!(uvs, None);
        assert_eq!(home_chart, HomeChartConfig::Automatic);

        let (_, uvs, home_chart) = triangle(
            r#"uvs = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]]
               home_chart = { Spherical = { rotation = 90.0 } }"#,
        );
        assert_eq!(uvs, Some([(0.0, 0.0), (2.0, 0.0), (0.0, 2.0)]));
        assert_eq!(home_chart, HomeChartConfig::Spherical { rotation: 90.0 });

        let (_, _, home_chart) = triangle(r#"home_chart = "BoyerLindquist""#);
        assert_eq!(home_chart, HomeChartConfig::BoyerLindquist);
    }

    #[test]
    fn spherical_quotient_kinds_parse() {
        let geometry = |kind: &str| -> GeometryType {
            toml::from_str::<std::collections::HashMap<String, GeometryType>>(&format!(
                "[geometry.SphericalQuotient]\nkind = {kind}\nradius = 2.0\n"
            ))
            .unwrap()
            .remove("geometry")
            .unwrap()
        };
        assert_eq!(
            geometry("\"PoincareDodecahedral\""),
            GeometryType::SphericalQuotient {
                kind: SphericalQuotientKind::PoincareDodecahedral,
                radius: 2.0,
                max_distance: None,
            }
        );
        assert_eq!(
            geometry("{ Lens = { p = 5 } }"),
            GeometryType::SphericalQuotient {
                kind: SphericalQuotientKind::Lens { p: 5 },
                radius: 2.0,
                max_distance: None,
            }
        );
    }

    /// Every scene definition shipped with the repository must parse.
    #[test]
    fn all_scene_definitions_parse() {
        fn toml_files(dir: &std::path::Path, files: &mut Vec<std::path::PathBuf>) {
            for entry in std::fs::read_dir(dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    toml_files(&path, files);
                } else if path.extension().is_some_and(|e| e == "toml") {
                    files.push(path);
                }
            }
        }
        let mut files = Vec::new();
        toml_files(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scene-definitions"),
            &mut files,
        );
        assert!(files.iter().any(|f| f.ends_with("kerr-triangles.toml")));
        for file in files {
            let content = std::fs::read_to_string(&file).unwrap();
            if let Err(error) = toml::from_str::<RenderConfig>(&content) {
                panic!("{} does not parse: {error}", file.display());
            }
        }
    }
}
