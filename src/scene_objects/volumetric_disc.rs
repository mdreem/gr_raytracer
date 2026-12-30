use crate::geometry::coordinates::cartesian::CartesianChart;
use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::light::redshift::RayFrequencyData;
use crate::rendering::light::temperature::TemperatureComputer;
use crate::rendering::texture::{TextureMapHandle, UVCoordinates};
use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};
use crate::scene_objects::volumetric_disc::CylinderIntersection::{
    NoIntersection, OneIntersection, Parallel, TwoIntersections,
};
use log::{error, trace};
use nalgebra::Vector3;
use noise::{NoiseFn, Perlin};

const MIN_INTERSECTION_T: f64 = 1e-9;
const CAPTURE_HEIGHT_FACTOR: f64 = 3.0;
/// Stop marching once accumulated transparency drops below this: everything
/// farther along the ray is occluded. The residual error is bounded by
/// transparency times the radiance behind it; this is an HDR renderer, so
/// radiance is unbounded (boosted inner-disc regions reach ~1e5 linear) and
/// the threshold is chosen conservatively small rather than the classic 1e-3.
const TRANSPARENCY_EARLY_EXIT: f64 = 1e-5;
/// Frequency of the fbm's first octave; each further octave doubles it.
const FBM_BASE_FREQUENCY: f64 = 4.0;
/// Logarithmic spiral phase shear (`phi + SPIRAL_SHEAR * ln(r)`). Decouples
/// constant-azimuth rays from fixed points on the Perlin `(cos phi, sin phi)`
/// circle so polar views do not exhibit radial Perlin lattice spokes, while
/// preserving exact 2*pi periodicity at every radius.
const SPIRAL_SHEAR: f64 = 2.0;
/// Per-octave irrational rotation angle (golden angle, radians) applied to the
/// `(cos phi, sin phi)` plane in `fbm4` so no azimuth aligns with Perlin
/// integer lattice hyperplanes across octaves.
const GOLDEN_ANGLE_RAD: f64 = 2.399_963_229_728_653;
/// Non-integer 4D translation applied per octave in `fbm4` so coordinate planes
/// such as `z = 0` and `phi = 0, pi/2` do not repeatedly land on Perlin zeros.
const OCTAVE_OFFSETS: [f64; 4] = [13.7, 29.3, 47.1, 71.9];

/// Fbm octaves that stay below `nyquist` when one world unit maps to
/// `noise_scale` noise units. Octave `i` sits at
/// `FBM_BASE_FREQUENCY * 2^i * noise_scale` features per world unit; dropping
/// the finer ones keeps the density field the same at any image resolution.
fn resolvable_octaves(noise_scale: f64, nyquist: f64, max_octaves: usize) -> usize {
    let base_frequency = FBM_BASE_FREQUENCY * noise_scale.abs();
    if base_frequency <= 0.0 {
        return max_octaves;
    }
    let doublings = nyquist / base_frequency;
    if doublings < 1.0 {
        0
    } else {
        (doublings.log2().floor() as usize + 1).min(max_octaves)
    }
}

/// Converts the gas-frame extinction into optical depth per unit marched
/// coordinate distance: `dtau = chi_0 * nu_0 * dlambda`, with `nu_0` the
/// gas-frame frequency and `lambda` the affine parameter. Both scale together
/// with the photon momentum's normalisation, so the result does not depend on
/// the camera. Approaching gas ends up thinner than its rest-frame opacity,
/// receding gas thicker; a static emitter seen by a static camera gives 1.
///
/// See https://arxiv.org/abs/astro-ph/0406401 equations (10) and (13).
fn opacity_frame_factor_for(emitter_energy: f64, affine_per_length: f64) -> f64 {
    let factor = emitter_energy.abs() * affine_per_length;
    if factor > 0.0 && factor.is_finite() {
        factor
    } else {
        1.0
    }
}

/// d(lambda)/ds over one step window: the affine parameter the photon covers
/// per unit of the coordinate length the march walks. `Step::t` is the
/// solver's own integration parameter, which is not the affine parameter on
/// every geometry (KerrBL integrates in Mino time, where dlambda = Sigma dMino),
/// so it is rescaled by `step_parameter_scale`, averaged over the window's ends.
fn affine_per_length<C: GeometryChart>(
    geometry: &dyn Geometry<Chart = C>,
    from: &Step<C>,
    to: &Step<C>,
) -> f64 {
    let segment_length =
        (to.x.get_spatial_vector_cartesian() - from.x.get_spatial_vector_cartesian()).norm();
    if segment_length <= 0.0 {
        return 0.0;
    }
    let scale =
        0.5 * (geometry.step_parameter_scale(&from.x) + geometry.step_parameter_scale(&to.x));
    (to.t - from.t).abs() * scale / segment_length
}

pub struct VolumetricDisc {
    center_disk_inner_radius: f64,
    center_disk_outer_radius: f64,
    texture_mapper: TextureMapHandle,
    temperature_computer: Box<dyn TemperatureComputer>,
    axis: Vector3<f64>,
    e1: Vector3<f64>,
    e2: Vector3<f64>,
    perlin: Perlin,
    num_octaves: usize,
    step_size: f64,
    thickness: f64,
    density_multiplier: f64,
    brightness_reference_temperature: Option<f64>,
    absorption: f64,
    scattering: f64,
    noise_scale: Vector3<f64>,
    noise_offset: f64,
    /// Linear multiplier on emitted light only (opacity/extinction untouched),
    /// so the disc can be dialed into a star field's brightness range. Defaults
    /// to 1.0; set via `with_flux_scale`.
    flux_scale: f64,
}

struct SegmentState {
    distance_accumulated: f64,
    radiance: Radiance,
}

#[derive(PartialEq)]
enum RaymarchResult {
    Continue,
    AlreadyOpaque,
}

impl VolumetricDisc {
    pub fn new(
        center_disk_inner_radius: f64,
        center_disk_outer_radius: f64,
        texture_mapper: TextureMapHandle,
        temperature_computer: Box<dyn TemperatureComputer>,
        axis: Vector3<f64>,
        num_octaves: usize,
        perlin_seed: u32,
        // Retained for configuration compatibility; the march is bounded
        // by the ray's step slice, not by a step budget.
        _max_steps: usize,
        step_size: f64,
        thickness: f64,
        density_multiplier: f64,
        brightness_reference_temperature: Option<f64>,
        absorption: f64,
        scattering: f64,
        noise_scale: Vector3<f64>,
        noise_offset: f64,
    ) -> Self {
        let axis = if axis.norm_squared() <= f64::EPSILON {
            Vector3::new(0.0, 0.0, 1.0)
        } else {
            axis.normalize()
        };
        let e1 = if axis.x.abs() > 0.9 {
            Vector3::new(0.0, 1.0, 0.0)
        } else {
            Vector3::new(1.0, 0.0, 0.0)
        }
        .cross(&axis)
        .normalize();
        let e2 = axis.cross(&e1).normalize();

        Self {
            center_disk_inner_radius,
            center_disk_outer_radius,
            texture_mapper,
            temperature_computer,
            axis,
            e1,
            e2,
            perlin: Perlin::new(perlin_seed),
            num_octaves,
            step_size,
            thickness,
            density_multiplier,
            brightness_reference_temperature,
            absorption,
            scattering,
            noise_scale,
            noise_offset,
            flux_scale: 1.0,
        }
    }

    /// Scale the emitted light (not the opacity), so the disc can be dimmed
    /// into a star field's brightness range for a single-exposure render.
    pub fn with_flux_scale(mut self, flux_scale: f64) -> Self {
        self.flux_scale = flux_scale;
        self
    }

    /// Cheap bounding test for whether a point is inside the disc's support region.
    fn is_inside_disc(&self, p: &Vector3<f64>) -> bool {
        let h = p.dot(&self.axis).abs();
        let r = p.cross(&self.axis).norm();

        if r <= self.center_disk_inner_radius || r >= self.center_disk_outer_radius {
            return false;
        }

        let vertical_falloff = self.compute_vertical_falloff(h);
        vertical_falloff >= 0.001
    }

    // Smooth vertical falloff (Gaussian) using thickness as sigma
    fn compute_vertical_falloff(&self, h: f64) -> f64 {
        (-(h / self.thickness).powi(2)).exp()
    }

    fn compute_density(&self, p: &Vector3<f64>) -> f64 {
        if !self.is_inside_disc(p) {
            return 0.0;
        }

        let z_local = p.dot(&self.axis);
        let h = z_local.abs();
        let r = p.cross(&self.axis).norm();

        // Part of the density profile, not only of the support test above.
        let vertical_falloff = self.compute_vertical_falloff(h);

        // Radial base density (inverse power law)
        let radial_base = (self.center_disk_inner_radius / r).powf(1.5);

        // Smooth radial boundaries
        let mut boundary_falloff = 1.0;
        boundary_falloff *= (-1.0 / (self.center_disk_outer_radius - r).powi(2).max(0.0001)).exp();
        boundary_falloff *= (-1.0 / (r - self.center_disk_inner_radius).powi(2).max(0.0001)).exp();

        // Periodic Cylindrical 4D Noise Mapping: (r, cos phi_sheared, sin phi_sheared, z)
        // removes the phi-seam, vertical curtain extrusion, and radial Perlin
        // lattice spokes (the logarithmic spiral shear sweeps the azimuthal
        // circle smoothly across lattice cells as r varies, and signed z lets
        // clouds cross the equatorial plane without a mirror crease).
        let x_local = p.dot(&self.e1);
        let y_local = p.dot(&self.e2);
        let phi = y_local.atan2(x_local);
        let phi_sheared = phi + SPIRAL_SHEAR * r.max(1e-6).ln();

        // Map sheared phi to a circle in noise space to ensure 2*pi continuity
        let noise_phi_x = phi_sheared.cos() * self.noise_scale.y;
        let noise_phi_y = phi_sheared.sin() * self.noise_scale.y;

        // Band-limit the noise to what the ray march can sample: octaves finer
        // than two step sizes turn into sample-position-dependent aliasing that
        // shifts with the image resolution. Cap against the finest spatial axis
        // (radial or vertical) so neither aliases against the march step.
        let nyquist = 1.0 / (2.0 * self.step_size);
        let max_spatial_scale = self.noise_scale.x.abs().max(self.noise_scale.z.abs());
        let octaves = resolvable_octaves(max_spatial_scale, nyquist, self.num_octaves);

        let noise_p = [
            r * self.noise_scale.x,
            noise_phi_x,
            noise_phi_y,
            z_local * self.noise_scale.z,
        ];
        let n = self.fbm4(noise_p, 0.5, octaves);

        let n = (n + self.noise_offset).max(0.0) * self.density_multiplier;

        n * radial_base * vertical_falloff * boundary_falloff
    }

    fn get_uv(&self, p: &Vector3<f64>) -> UVCoordinates {
        let x = p.dot(&self.e1);
        let y = p.dot(&self.e2);
        let rr = (x * x + y * y).sqrt();

        let phi = y.atan2(x);
        let r = (rr - self.center_disk_inner_radius)
            / (self.center_disk_outer_radius - self.center_disk_inner_radius);

        let u = 0.5 + 0.5 * r * phi.cos();
        let v = 0.5 + 0.5 * r * phi.sin();
        UVCoordinates { u, v }
    }

    fn raymarch<C: GeometryChart>(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        frequency: &RayFrequencyData,
        remaining_steps: &[Step<C>],
    ) -> Result<Radiance, RaytracerError> {
        let first = remaining_steps
            .first()
            .expect("raymarch requires the fired step window");
        trace!("Start raymarching at {:?} ", first);
        let mut segment_state = SegmentState {
            distance_accumulated: 0.0,
            radiance: Radiance::TRANSPARENT,
        };

        // If the first point is outside of the disc it is an entering ray, otherwise it is an exiting ray.
        let is_entering =
            !self.is_inside_bounding_cylinder(&first.x.get_spatial_vector_cartesian());
        if !is_entering {
            // TODO: a camera INSIDE the gas also starts inside the cylinder
            // and is suppressed here; supporting that case needs the window
            // index (entry-guard exception for the ray's first window).
            trace!("Ray is exiting the disc, skipping raymarching.");
            return Ok(Radiance::TRANSPARENT);
        }

        // One call owns exactly one gas episode: it ends at the first
        // inside-to-outside transition of the bounding cylinder, not only at
        // a fully non-overlapping window. Otherwise a hole narrower than the
        // local window spacing (every window starts inside or crosses a
        // wall) would let this call march the far-side episode that the
        // scene's re-entry firing marches again (double counting).
        let mut entered_gas = false;
        for steps in remaining_steps.windows(2) {
            let from = &steps[0].x.get_spatial_vector_cartesian();
            let to = &steps[1].x.get_spatial_vector_cartesian();

            let crosses_boundary = self.intersects_internal(&steps[0].x, &steps[1].x).is_some();
            let overlaps = self.is_inside_bounding_cylinder(from) || crosses_boundary;

            // If the segment does not intersect the disc, we can skip it entirely.
            if !overlaps {
                break;
            }

            // Pairing dlambda/ds with the gas-frame frequency keeps the optical
            // depth invariant, so a moving camera cannot change how opaque
            // static gas looks.
            let affine_per_length = affine_per_length(geometry, &steps[0], &steps[1]);

            let chart = steps[0].x.chart;
            let result = self.raymarch_segment(
                from,
                to,
                geometry,
                frequency,
                affine_per_length,
                &mut segment_state,
                chart,
            )?;

            if result == RaymarchResult::AlreadyOpaque {
                break;
            }

            let end_inside = self.is_inside_bounding_cylinder(to);
            if !end_inside && (entered_gas || crosses_boundary) {
                // The ray has left the volume: episode over. A later
                // re-entry fires its own call (entry guard lets it through,
                // since it starts outside).
                break;
            }
            entered_gas |= end_inside;
        }

        trace!("  resulting radiance: {:?}", segment_state.radiance);
        Ok(segment_state.radiance)
    }

    fn march_constant_step<C: GeometryChart>(
        &self,
        p: &Vector3<f64>,
        geometry: &dyn Geometry<Chart = C>,
        frequency: &RayFrequencyData,
        affine_per_length: f64,
        segment_state: &mut SegmentState,
        chart: C,
    ) -> Result<(), RaytracerError> {
        let sigma_a = self.absorption;
        let sigma_s = self.scattering;
        let step_size = self.step_size;
        let density = self.compute_density(p);

        if density > 0.0 {
            let sigma_t = sigma_a + sigma_s;
            let mut texture_density = 1.0;
            let mut source = Vector3::zeros();
            let mut opacity_frame_factor = 1.0;

            // Per-sample redshift from the ray's conserved (p_t, p_phi)
            // and the local circular-orbit Killing coefficients:
            // u.p = u^t p_t + u^phi p_phi, exact at every sample with no
            // parallel transport.
            // Where no timelike circular orbit exists the gas is
            // unphysical anyway: it still attenuates (below) but emits
            // nothing.
            let sample_position =
                C::point_from_cartesian(chart, &Point::new_cartesian(0.0, p[0], p[1], p[2]));
            if let Ok(coefficients) = geometry.circular_orbit_killing_coefficients(&sample_position)
            {
                let emitter_energy =
                    coefficients.u_t * frequency.p_t + coefficients.u_phi * frequency.p_phi;
                let redshift = frequency.observer_energy / emitter_energy;
                opacity_frame_factor = opacity_frame_factor_for(emitter_energy, affine_per_length);

                let r_dist = p.cross(&self.axis).norm();
                let temperature = self.temperature_computer.compute_temperature(r_dist)?;
                let uv = self.get_uv(p);
                let light_color = self.texture_mapper.color_at_uv(
                    &uv,
                    &crate::rendering::texture::TemperatureData {
                        temperature,
                        redshift,
                    },
                )?;

                // The mapper already supplies physical radiance. Extra temperature
                // weighting is artistic and only applied when explicitly configured.
                let intensity_factor = self
                    .brightness_reference_temperature
                    .map_or(1.0, |reference| (temperature / reference).powi(4));
                // In a volume, texture alpha is a local density mask, not an
                // extra surface opacity. It scales extinction and emission
                // together; alpha=0 leaves no gas interaction in this cell.
                texture_density = light_color.alpha.clamp(0.0, 1.0);
                if sigma_t > 0.0 {
                    source = light_color.as_vector()
                        * (sigma_a / sigma_t)
                        * intensity_factor
                        * self.flux_scale;
                }
            } else {
                // No timelike circular orbit here: unphysical gas; it
                // attenuates (below) but emits nothing.
                trace!("  no timelike circular orbit at {:?}; emission skipped", p);
            }

            let tau_cell = step_size * density * texture_density * sigma_t * opacity_frame_factor;
            let cell_transmittance = (-tau_cell).exp();
            // Kirchhoff source integrated across the cell. exp_m1 avoids
            // cancellation in optically thin gas. over() supplies only the
            // transmittance of preceding cells, never this cell's opacity twice.
            let emission = source * -(-tau_cell).exp_m1();
            segment_state.radiance = segment_state.radiance.over(Radiance::new(
                emission.x,
                emission.y,
                emission.z,
                cell_transmittance,
            ));
        }
        Ok(())
    }

    // Constant-step marching with per-cell Beer-Lambert transmittance; the
    // basic pattern follows the classic tutorial treatment
    // (https://www.scratchapixel.com/lessons/3d-basic-rendering/volume-rendering-for-developers/ray-marching-get-it-right.html),
    // but the emission is the thermal GRRT source term described in
    // march_constant_step. The march walks the ray's geodesic step windows:
    // step sizes do not align with the segment boundaries, so the sampling
    // phase (distance_accumulated) carries across segments to keep one
    // uniform comb along the whole episode.
    fn raymarch_segment<C: GeometryChart>(
        &self,
        from: &Vector3<f64>,
        to: &Vector3<f64>,
        geometry: &dyn Geometry<Chart = C>,
        frequency: &RayFrequencyData,
        affine_per_length: f64,
        segment_state: &mut SegmentState,
        chart: C,
    ) -> Result<RaymarchResult, RaytracerError> {
        let segment = to - from;
        let segment_length = segment.norm();
        let direction = segment / segment_length;

        // Start the distance at the accumulated distance from the previous segment.
        let mut dist = segment_state.distance_accumulated;

        while dist < segment_length {
            let p = from + direction * dist;

            self.march_constant_step(
                &p,
                geometry,
                frequency,
                affine_per_length,
                segment_state,
                chart,
            )?;

            if segment_state.radiance.transmittance <= TRANSPARENCY_EARLY_EXIT {
                return Ok(RaymarchResult::AlreadyOpaque);
            }

            dist += self.step_size;
        }

        // Store the remaining distance that was not processed in this segment for the next segment.
        segment_state.distance_accumulated = dist - segment_length;

        Ok(RaymarchResult::Continue)
    }

    fn fbm4(&self, x: [f64; 4], h: f64, octaves: usize) -> f64 {
        let g = (-h).exp2();
        let mut frequency = FBM_BASE_FREQUENCY;
        let mut amplitude = 1.0;
        let mut t = 0.0;

        for octave in 0..octaves {
            let angle = (octave as f64) * GOLDEN_ANGLE_RAD;
            let (sin_a, cos_a) = angle.sin_cos();
            let rot_phi_x = x[1] * cos_a - x[2] * sin_a;
            let rot_phi_y = x[1] * sin_a + x[2] * cos_a;
            let k = (octave + 1) as f64;
            t += amplitude
                * self.noise4([
                    x[0] * frequency + k * OCTAVE_OFFSETS[0],
                    rot_phi_x * frequency + k * OCTAVE_OFFSETS[1],
                    rot_phi_y * frequency + k * OCTAVE_OFFSETS[2],
                    x[3] * frequency + k * OCTAVE_OFFSETS[3],
                ]);
            frequency *= 2.0;
            amplitude *= g;
        }
        t
    }

    fn noise4(&self, p: [f64; 4]) -> f64 {
        self.perlin.get(p)
    }

    fn intersects_clipped_cylinder(
        &self,
        from: &Vector3<f64>,
        to: &Vector3<f64>,
        radius: f64,
        axis: &Vector3<f64>,
        half_height: f64,
    ) -> CylinderIntersection {
        let segment_vector = to - from;
        let segment_length = segment_vector.norm();

        if segment_length < 1e-12 {
            return NoIntersection;
        }
        let d = segment_vector / segment_length;

        let v = from.cross(axis);
        let w = d.cross(axis);

        let a = w.dot(&w);
        let b = 2.0 * v.dot(&w);
        let c = v.dot(&v) - radius * radius;

        if a < 1e-10 {
            if v.norm_squared() > radius * radius {
                return NoIntersection;
            }
            return Parallel;
        }

        let discriminant = b * b - 4.0 * a * c;
        if discriminant < 0.0 {
            return NoIntersection;
        }

        let sqrt_disc = discriminant.sqrt();
        let t1_dist = (-b - sqrt_disc) / (2.0 * a);
        let t2_dist = (-b + sqrt_disc) / (2.0 * a);

        let mut hits = Vec::new();
        for dist in [t1_dist, t2_dist] {
            let t = dist / segment_length;
            if (0.0..=1.0).contains(&t) {
                let p = from + t * (to - from);
                if p.dot(axis).abs() <= half_height {
                    hits.push(t);
                }
            }
        }

        if hits.is_empty() {
            return NoIntersection;
        }
        if hits.len() == 1 {
            return OneIntersection(hits[0]);
        }
        TwoIntersections(hits[0].min(hits[1]), hits[0].max(hits[1]))
    }

    fn intersects_cap(
        &self,
        from: &Vector3<f64>,
        to: &Vector3<f64>,
        radius: f64,
        axis: &Vector3<f64>,
        pos: f64,
    ) -> Option<f64> {
        let segment_vector = to - from;
        let segment_length = segment_vector.norm();
        if segment_length < 1e-12 {
            return None;
        }
        let n = segment_vector / segment_length;

        let denom = n.dot(axis);
        if denom.abs() < 1e-10 {
            return None;
        }

        let t = (pos - from.dot(axis)) / segment_vector.dot(axis);

        if !(0.0..=1.0).contains(&t) {
            return None;
        }

        let p = from + t * segment_vector;
        let radial_dist_sq = p.cross(axis).norm_squared();
        if radial_dist_sq > radius * radius {
            return None;
        }

        Some(t)
    }

    fn intersects_cylinder(
        &self,
        from: &Vector3<f64>,
        to: &Vector3<f64>,
        inner_radius: f64,
        outer_radius: f64,
        axis: &Vector3<f64>,
    ) -> CylinderIntersection {
        let mut hits = Vec::new();
        let dir = to - from;

        // Use 3.0 * thickness to capture the Gaussian tail
        let capture_height = self.thickness * CAPTURE_HEIGHT_FACTOR;

        // Check Outer Tube
        match self.intersects_clipped_cylinder(from, to, outer_radius, axis, capture_height) {
            OneIntersection(t) => hits.push(t),
            TwoIntersections(t1, t2) => {
                hits.push(t1);
                hits.push(t2);
            }
            _ => {}
        }
        // Check Inner Tube
        match self.intersects_clipped_cylinder(from, to, inner_radius, axis, capture_height) {
            OneIntersection(t) => hits.push(t),
            TwoIntersections(t1, t2) => {
                hits.push(t1);
                hits.push(t2);
            }
            _ => {}
        }
        // Check Caps
        for pos in [capture_height, -capture_height] {
            if let Some(t) = self.intersects_cap(from, to, outer_radius, axis, pos) {
                let p = from + t * dir;
                let r_sq = p.cross(axis).norm_squared();
                if r_sq >= inner_radius * inner_radius {
                    hits.push(t);
                }
            }
        }

        hits.sort_by(|a, b| a.total_cmp(b));

        if hits.is_empty() {
            NoIntersection
        } else if hits.len() == 1 {
            OneIntersection(hits[0])
        } else {
            TwoIntersections(hits[0], hits[1])
        }
    }

    fn is_inside_bounding_cylinder(&self, p: &Vector3<f64>) -> bool {
        let h = p.dot(&self.axis).abs();
        let r = p.cross(&self.axis).norm();
        h <= self.thickness * CAPTURE_HEIGHT_FACTOR
            && r > self.center_disk_inner_radius
            && r < self.center_disk_outer_radius
    }
}

#[derive(Debug)]
pub enum CylinderIntersection {
    NoIntersection,
    Parallel,
    OneIntersection(f64),
    TwoIntersections(f64, f64),
}

impl VolumetricDisc {
    // The volume boundary is deliberately a Cartesian cylinder (the disc is a
    // stylized visual model); it does not need the metric radial coordinate.
    fn intersects_internal<C: CartesianConvertible>(
        &self,
        y_start: &Point<C>,
        y_end: &Point<C>,
    ) -> Option<Intersection<CartesianChart>> {
        let y_start_spatial = y_start.get_spatial_vector_cartesian();
        let y_end_spatial = y_end.get_spatial_vector_cartesian();

        let direction = y_end_spatial - y_start_spatial;

        let cylinder_intersection = self.intersects_cylinder(
            &y_start_spatial,
            &y_end_spatial,
            self.center_disk_inner_radius,
            self.center_disk_outer_radius,
            &self.axis,
        );

        match &cylinder_intersection {
            NoIntersection => {}
            _ => {
                trace!(
                    "VolumetricDisc: Cylinder intersection result: {:?}",
                    cylinder_intersection
                );
            }
        }

        let t = match cylinder_intersection {
            NoIntersection => return None,
            Parallel => return None,
            OneIntersection(t) => {
                if t > MIN_INTERSECTION_T {
                    t
                } else {
                    return None;
                }
            }
            TwoIntersections(t1, t2) => {
                if t1 > MIN_INTERSECTION_T {
                    t1
                } else if t2 > MIN_INTERSECTION_T {
                    t2
                } else {
                    return None;
                }
            }
        };

        let intersection_point = y_start_spatial + t * direction;

        if !(0.0..=1.0).contains(&t) {
            error!("VolumetricDisc: Intersection t={} out of bounds.", t);
            return None;
        }

        trace!(
            "VolumetricDisc intersection at t = {}, point = {:?} with distance {}",
            t,
            intersection_point,
            intersection_point.norm()
        );

        let uv = self.get_uv(&intersection_point);

        Some(Intersection {
            uv,
            intersection_point: Point::new_cartesian(
                0.0,
                intersection_point[0],
                intersection_point[1],
                intersection_point[2],
            ),
            s: t,
        })
    }
}

impl<C: GeometryChart> Hittable<C> for VolumetricDisc {
    fn intersects(
        &self,
        segment: &Segment<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>> {
        let intersection = self.intersects_internal(&segment.start.x, &segment.end.x)?;
        Some(Intersection {
            uv: intersection.uv,
            intersection_point: C::point_from_cartesian(
                segment.start.x.chart,
                &intersection.intersection_point,
            ),
            s: intersection.s,
        })
    }

    fn bounding_radius(&self, _geometry: &dyn Geometry<Chart = C>) -> Option<f64> {
        let half_height = self.thickness * CAPTURE_HEIGHT_FACTOR;
        Some(self.center_disk_outer_radius.hypot(half_height))
    }

    fn color_at_uv(
        &self,
        color_computation_data: &ColorComputationData<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Result<Radiance, RaytracerError> {
        self.raymarch(
            geometry,
            &color_computation_data.frequency,
            color_computation_data.remaining_steps,
        )
    }

    // The raymarch computes redshift and temperature PER SAMPLE from the
    // conserved ray quantities; the per-intersection values built from these
    // two queries are never read for volumetric hits. Returning fixed values
    // also removes a spurious per-pixel failure path: the real queries error
    // near the hole (NoCircularOrbitPossible below the photon orbit,
    // BelowRISCO from the temperature LUT) for entry crossings at the inner
    // wall, aborting whole pixels for values nobody consumes.
    fn energy_of_emitter(
        &self,
        _geometry: &dyn Geometry<Chart = C>,
        _step: &Step<C>,
    ) -> Result<f64, RaytracerError> {
        Ok(1.0)
    }

    fn temperature_of_emitter(
        &self,
        _point: &Point<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Result<f64, RaytracerError> {
        Ok(1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::quotient::Walls;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::rendering::light::color::{CIETristimulus, Color};
    use crate::rendering::texture::{CheckerMapper, TemperatureData, TextureMap};
    use approx::assert_abs_diff_eq;
    use std::sync::Arc;

    #[test]
    fn optical_depth_tracks_the_gas_frame_frequency() {
        // dtau = chi_0 * nu_0 * dlambda: twice the gas-frame frequency over the
        // same marched distance is twice the optical depth.
        assert_abs_diff_eq!(opacity_frame_factor_for(2.0, 1.0), 2.0, epsilon = 1e-12);
        assert_abs_diff_eq!(opacity_frame_factor_for(1.0, 0.5), 0.5, epsilon = 1e-12);
        // The sign convention of the inner product must not leak through.
        assert_abs_diff_eq!(opacity_frame_factor_for(-2.0, 1.0), 2.0, epsilon = 1e-12);
    }

    #[test]
    fn rescaling_the_photon_momentum_leaves_the_optical_depth_alone() {
        // A boosted camera scales nu_0 by d and the affine parameter by 1/d,
        // so the product, and with it how opaque the gas looks, is unchanged.
        let reference = opacity_frame_factor_for(3.0, 0.25);
        for d in [0.5, 2.0, 10.0] {
            assert_abs_diff_eq!(
                opacity_frame_factor_for(3.0 * d, 0.25 / d),
                reference,
                epsilon = 1e-12
            );
        }
    }

    #[test]
    fn degenerate_inputs_leave_the_opacity_alone() {
        for (nu, dl) in [
            (0.0, 1.0),
            (1.0, 0.0),
            (f64::NAN, 1.0),
            (f64::INFINITY, 1.0),
        ] {
            assert_abs_diff_eq!(opacity_frame_factor_for(nu, dl), 1.0, epsilon = 1e-12);
        }
    }

    #[test]
    fn affine_per_length_converts_mino_time_to_the_affine_parameter() {
        use crate::geometry::spacetimes::kerr_bl::KerrBL;
        // KerrBL's Step::t is Mino time, so a step of dMino covers
        // dlambda = Sigma * dMino of affine parameter. Without the rescale the
        // optical depth would shrink by 1/Sigma, about 1/r^2 in the disc plane,
        // turning the outer disc nearly transparent.
        let (a, r_s) = (0.499, 1.0);
        let geometry = KerrBL::new(r_s, a, 1e-4);
        let theta = std::f64::consts::FRAC_PI_2;
        let mk = |r: f64, t: f64| {
            let x = Point::new_boyer_lindquist(a, r_s, 0.0, r, theta, 0.0);
            Step {
                x,
                p: FourVector::new(1.0, 1.0, 0.0, 0.0, x),
                t,
                step: 0,
                walls: Walls::NONE,
            }
        };
        let (from, to) = (mk(10.0, 0.0), mk(10.5, 0.003));
        let length =
            (to.x.get_spatial_vector_cartesian() - from.x.get_spatial_vector_cartesian()).norm();
        let mean_sigma = 0.5 * (10.0_f64.powi(2) + 10.5_f64.powi(2));

        assert_abs_diff_eq!(
            affine_per_length(&geometry, &from, &to),
            0.003 * mean_sigma / length,
            epsilon = 1e-12
        );
    }

    #[test]
    fn affine_per_length_is_plain_ratio_for_affine_solvers() {
        let geometry = EuclideanSpace::new();
        let mut steps = straight_steps(Vector3::new(1.0, 0.0, 0.0), Vector3::new(3.0, 0.0, 0.0));
        steps[1].t = 0.5;
        assert_abs_diff_eq!(
            affine_per_length(&geometry, &steps[0], &steps[1]),
            0.25,
            epsilon = 1e-12
        );
    }

    fn unit_frequency() -> RayFrequencyData {
        RayFrequencyData {
            observer_energy: 1.0,
            p_t: 1.0,
            p_phi: 0.0,
        }
    }

    #[test]
    fn octave_band_limit_depends_only_on_step_and_scale() {
        let nyquist = 100.0;
        // Scale 60 puts even octave 0 (freq 240) past Nyquist: nothing resolves.
        assert_eq!(resolvable_octaves(60.0, nyquist, 8), 0);
        // Scale 1.5 keeps octaves 0..=4 (top freq 96 < 100), then the request caps.
        assert_eq!(resolvable_octaves(1.5, nyquist, 8), 5);
        assert_eq!(resolvable_octaves(1.5, nyquist, 3), 3);
        assert!(resolvable_octaves(1.5, 400.0, 8) > resolvable_octaves(1.5, 100.0, 8));
        // A vanishing scale carries no detail, so every requested octave is safe.
        assert_eq!(resolvable_octaves(0.0, nyquist, 8), 8);
    }

    struct DummyTemperatureComputer;

    impl TemperatureComputer for DummyTemperatureComputer {
        fn compute_temperature(&self, _r: f64) -> Result<f64, RaytracerError> {
            Ok(1000.0)
        }
    }

    struct FixedTextureMap {
        color: CIETristimulus,
    }

    impl TextureMap for FixedTextureMap {
        fn color_at_uv(
            &self,
            _uv: &UVCoordinates,
            _temperature_data: &TemperatureData,
        ) -> Result<CIETristimulus, RaytracerError> {
            Ok(self.color)
        }
    }

    fn create_disc() -> VolumetricDisc {
        VolumetricDisc::new(
            1.0,
            3.0,
            Arc::new(CheckerMapper::new(
                3.0,
                5.0,
                5.0,
                Color::new(255, 0, 0, 255),
                Color::new(0, 0, 255, 255),
            )),
            Box::new(DummyTemperatureComputer),
            Vector3::new(0.0, 0.0, 1.0),
            4,
            42,
            500,
            0.01,
            0.5,
            10.0,
            Some(1000.0),
            0.2,
            0.2,
            Vector3::new(1.0, 1.0, 1.0),
            1.0,
        )
    }

    #[test]
    fn gr5_default_planck_emission_and_explicit_artistic_weighting() {
        use crate::configuration::{ObjectsConfig, RenderConfig};
        use crate::rendering::light::temperature::ConstantTemperatureComputer;
        use crate::rendering::texture::BlackBodyMapper;
        use approx::assert_relative_eq;

        // Exercise the actual omitted-field configuration default.
        let scene = include_str!("../../scene-definitions/schwarzschild-volumetric-stony.toml")
            .lines()
            .filter(|line| !line.starts_with("brightness_reference_temperature ="))
            .collect::<Vec<_>>()
            .join("\n");
        let config: RenderConfig = toml::from_str(&scene).unwrap();
        let ObjectsConfig::VolumetricDisc {
            brightness_reference_temperature: default_reference,
            ..
        } = config.objects[0]
        else {
            panic!("expected volumetric disc")
        };
        assert_eq!(default_reference, None);
        let mapper = Arc::new(BlackBodyMapper::new(0.0));
        let geometry = EuclideanSpace::new();
        let p = Vector3::new(2.0, 0.0, 0.0);
        for temperature in [3000.0_f64, 6000.0] {
            for redshift in [0.7, 1.0, 1.4] {
                for reference in [default_reference, Some(2000.0)] {
                    let mut disc = create_disc();
                    disc.brightness_reference_temperature = reference;
                    disc.texture_mapper = mapper.clone();
                    disc.temperature_computer =
                        Box::new(ConstantTemperatureComputer::new(temperature));
                    disc.absorption = 0.4;
                    disc.scattering = 0.2;
                    disc.flux_scale = 2.5;
                    disc.step_size = 0.25;
                    let mut frequency = unit_frequency();
                    frequency.observer_energy = redshift; // static Euclidean emitter energy = 1
                    let mut state = SegmentState {
                        distance_accumulated: 0.0,
                        radiance: Radiance::TRANSPARENT,
                    };
                    // Fixed-position samples hold density/T/g constant and still
                    // exercise production cell transfer and front-to-back composition.
                    for _ in 0..4 {
                        disc.march_constant_step(
                            &p,
                            &geometry,
                            &frequency,
                            1.0,
                            &mut state,
                            CartesianChart::Cartesian,
                        )
                        .unwrap();
                    }
                    let sigma_t = disc.absorption + disc.scattering;
                    let tau = disc.compute_density(&p) * sigma_t;
                    assert!(tau > 0.0);
                    let planck = mapper
                        .color_at_uv(
                            &disc.get_uv(&p),
                            &TemperatureData {
                                temperature,
                                redshift,
                            },
                        )
                        .unwrap()
                        .as_vector();
                    let artistic_factor = if reference.is_some() {
                        (temperature / 2000.0).powi(4)
                    } else {
                        1.0
                    };
                    let expected = planck
                        * (disc.absorption / sigma_t)
                        * -(-tau).exp_m1()
                        * 2.5
                        * artistic_factor;
                    assert_relative_eq!(state.radiance.as_vector(), expected, max_relative = 1e-12);
                    assert_relative_eq!(
                        state.radiance.transmittance,
                        (-tau).exp(),
                        max_relative = 1e-12
                    );
                }
            }
        }
    }

    #[test]
    fn marched_uniform_cells_match_analytic_transfer_and_step_refinement() {
        let geometry = EuclideanSpace::new();
        let p = Vector3::new(2.0, 0.0, 0.0);
        // Sampling at a fixed point isolates a genuinely uniform medium while
        // exercising the production density, source, and cell integration code.
        for mask in [0.0, 0.25, 0.7, 1.0] {
            for cells in [1, 4, 64] {
                let mut disc = create_disc();
                disc.absorption = 0.4;
                disc.scattering = 0.0;
                disc.step_size = 1.0 / cells as f64;
                disc.texture_mapper = Arc::new(FixedTextureMap {
                    color: CIETristimulus::new(2.0, 1.0, 0.5, mask),
                });
                let mut state = SegmentState {
                    distance_accumulated: 0.0,
                    radiance: Radiance::TRANSPARENT,
                };
                for _ in 0..cells {
                    disc.march_constant_step(
                        &p,
                        &geometry,
                        &unit_frequency(),
                        1.0,
                        &mut state,
                        CartesianChart::Cartesian,
                    )
                    .unwrap();
                }
                let tau = disc.compute_density(&p) * disc.absorption * mask;
                let expected_light = Vector3::new(2.0, 1.0, 0.5) * -(-tau).exp_m1();
                assert_abs_diff_eq!(state.radiance.transmittance, (-tau).exp(), epsilon = 1e-13);
                assert_abs_diff_eq!(state.radiance.as_vector(), expected_light, epsilon = 1e-13);
                for background in [Radiance::BLACK, Radiance::new(4.0, 6.0, 8.0, 0.0)] {
                    assert_abs_diff_eq!(
                        state.radiance.over(background).as_vector(),
                        expected_light + (-tau).exp() * background.as_vector(),
                        epsilon = 1e-12
                    );
                }
                if mask == 0.0 {
                    assert_eq!(state.radiance, Radiance::TRANSPARENT);
                }
            }
        }
    }

    #[test]
    fn marched_volume_is_not_attenuated_by_its_own_opacity_again() {
        let mut disc = create_disc();
        disc.absorption = 0.4;
        disc.scattering = 0.0;
        disc.texture_mapper = Arc::new(FixedTextureMap {
            color: CIETristimulus::new(1.0, 1.0, 1.0, 1.0),
        });
        let steps = straight_steps(Vector3::new(0.2, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));
        let volume = disc
            .raymarch(&EuclideanSpace::new(), &unit_frequency(), &steps)
            .unwrap();
        assert!(volume.opacity() > 0.01 && volume.opacity() < 0.9);
        assert_abs_diff_eq!(volume.y, volume.opacity(), epsilon = 1e-13);
        assert_abs_diff_eq!(
            volume.over(Radiance::BLACK).y,
            volume.opacity(),
            epsilon = 1e-13
        );
        assert_eq!(volume.over(Radiance::TRANSPARENT), volume);
    }

    #[test]
    fn test_volumetric_disc_intersection_exists() {
        let disc = create_disc();
        let y_start = Point::new_cartesian(0.0, 0.5, 0.0, 0.0);
        let y_end = Point::new_cartesian(0.0, 1.5, 0.0, 0.0);

        assert!(disc.intersects_internal(&y_start, &y_end).is_some());
    }

    #[test]
    fn test_volumetric_disc_intersection_miss_above_caps() {
        let disc = create_disc();
        let y_start = Point::new_cartesian(0.0, 1.5, 0.0, 2.0);
        let y_end = Point::new_cartesian(0.0, 2.5, 0.0, 2.0);

        assert!(disc.intersects_internal(&y_start, &y_end).is_none());
    }

    #[test]
    fn test_volumetric_disc_density_inside_and_outside() {
        let disc = create_disc();

        let inside = Vector3::new(2.0, 0.0, 0.0);
        let outside_radial = Vector3::new(0.2, 0.0, 0.0);
        let outside_vertical = Vector3::new(2.0, 0.0, 2.0);

        assert!(disc.compute_density(&inside) > 0.0);
        assert_eq!(disc.compute_density(&outside_radial), 0.0);
        assert_eq!(disc.compute_density(&outside_vertical), 0.0);
    }

    /// Two-point straight step slice mimicking a fired entry window: starts
    /// outside the bounding cylinder (inner hole) and crosses the gas.
    fn straight_steps(from: Vector3<f64>, to: Vector3<f64>) -> Vec<Step<CartesianChart>> {
        let mk = |v: &Vector3<f64>| Step {
            x: Point::new_cartesian(0.0, v[0], v[1], v[2]),
            p: FourVector::new(
                1.0,
                1.0,
                0.0,
                0.0,
                Point::new_cartesian(0.0, v[0], v[1], v[2]),
            ),
            t: 0.0,
            step: 0,
            walls: Walls::NONE,
        };
        vec![mk(&from), mk(&to)]
    }

    #[test]
    fn test_volumetric_disc_raymarch_produces_opacity() {
        let disc = create_disc();
        let steps = straight_steps(Vector3::new(0.2, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));

        let color = disc
            .raymarch(&EuclideanSpace::new(), &unit_frequency(), &steps)
            .expect("raymarch should succeed");

        assert!(color.opacity() > 0.0);
        assert!(color.opacity() <= 1.0);
    }

    /// Kirchhoff's law: a purely scattering medium (sigma_a = 0) redirects
    /// light but cannot create thermal photons; it must attenuate (alpha > 0)
    /// while emitting nothing.
    #[test]
    fn test_pure_scattering_gas_attenuates_but_does_not_emit() {
        let disc = VolumetricDisc::new(
            1.0,
            3.0,
            Arc::new(FixedTextureMap {
                color: CIETristimulus::new(2.0, 1.0, 0.5, 0.7),
            }),
            Box::new(DummyTemperatureComputer),
            Vector3::new(0.0, 0.0, 1.0),
            4,
            42,
            500,
            0.01,
            0.5,
            10.0,
            Some(1000.0),
            0.0, // absorption: none
            0.4, // scattering only
            Vector3::new(1.0, 1.0, 1.0),
            1.0,
        );
        let steps = straight_steps(Vector3::new(0.2, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));

        let color = disc
            .raymarch(&EuclideanSpace::new(), &unit_frequency(), &steps)
            .expect("raymarch should succeed");

        assert_eq!(color.x, 0.0);
        assert_eq!(color.y, 0.0);
        assert_eq!(color.z, 0.0);
        assert!(color.opacity() > 0.0);
    }

    /// Fully transparent coefficients (sigma_a = sigma_s = 0) must yield no
    /// interaction at all, not NaN from 0/0 in the source-function weight.
    #[test]
    fn test_zero_coefficients_yield_no_interaction() {
        let disc = VolumetricDisc::new(
            1.0,
            3.0,
            Arc::new(FixedTextureMap {
                color: CIETristimulus::new(2.0, 1.0, 0.5, 0.7),
            }),
            Box::new(DummyTemperatureComputer),
            Vector3::new(0.0, 0.0, 1.0),
            4,
            42,
            500,
            0.01,
            0.5,
            10.0,
            Some(1000.0),
            0.0,
            0.0,
            Vector3::new(1.0, 1.0, 1.0),
            1.0,
        );
        let steps = straight_steps(Vector3::new(0.2, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));

        let color = disc
            .raymarch(&EuclideanSpace::new(), &unit_frequency(), &steps)
            .expect("raymarch should succeed");

        assert!(color.x.is_finite() && color.x == 0.0);
        assert_eq!(color.opacity(), 0.0);
    }

    /// Segmentation invariance: marching the same straight path as ONE
    /// window must equal marching it split into MANY windows with
    /// boundaries deliberately misaligned to the step size. This pins the
    /// phase carry-over (distance_accumulated): if a segment boundary ever
    /// reset or double-counted the sampling comb, the results diverge.
    #[test]
    fn test_raymarch_segmentation_invariance() {
        let disc = VolumetricDisc::new(
            1.0,
            3.0,
            Arc::new(FixedTextureMap {
                color: CIETristimulus::new(2.0, 1.0, 0.5, 0.7),
            }),
            Box::new(DummyTemperatureComputer),
            Vector3::new(0.0, 0.0, 1.0),
            4,
            42,
            500,
            0.01,
            0.5,
            10.0,
            Some(1000.0),
            0.2,
            0.2,
            Vector3::new(1.0, 1.0, 1.0),
            1.0,
        );

        let one = straight_steps(Vector3::new(0.2, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));

        // Same path cut at odd places; the first window still contains the
        // entry crossing (as a fired window would), later cuts fall inside
        // the gas and one straddles the outer wall.
        let xs = [0.2, 1.35, 2.1, 2.8005, 3.4, 5.0];
        let many: Vec<Step<CartesianChart>> = xs
            .iter()
            .map(|x| Step {
                x: Point::new_cartesian(0.0, *x, 0.0, 0.0),
                p: FourVector::new(1.0, 1.0, 0.0, 0.0, Point::new_cartesian(0.0, *x, 0.0, 0.0)),
                t: 0.0,
                step: 0,
                walls: Walls::NONE,
            })
            .collect();

        let geometry = EuclideanSpace::new();
        let a = disc
            .raymarch(&geometry, &unit_frequency(), &one)
            .expect("single-window raymarch should succeed");
        let b = disc
            .raymarch(&geometry, &unit_frequency(), &many)
            .expect("multi-window raymarch should succeed");

        assert_abs_diff_eq!(a.x, b.x, epsilon = 1e-9);
        assert_abs_diff_eq!(a.y, b.y, epsilon = 1e-9);
        assert_abs_diff_eq!(a.z, b.z, epsilon = 1e-9);
        assert_abs_diff_eq!(a.opacity(), b.opacity(), epsilon = 1e-9);
    }

    /// Entry guard: a call whose slice starts INSIDE the bounding cylinder
    /// is an exit/interior firing; a previous entry call already owns that
    /// episode, so this call must contribute nothing (double-count guard).
    #[test]
    fn test_exit_firing_is_suppressed() {
        let disc = create_disc();
        // (2,0,0) lies inside the gas annulus (1 < r < 3, h = 0).
        let steps = straight_steps(Vector3::new(2.0, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));

        let color = disc
            .raymarch(&EuclideanSpace::new(), &unit_frequency(), &steps)
            .expect("raymarch should succeed");

        assert_eq!(color.x, 0.0);
        assert_eq!(color.y, 0.0);
        assert_eq!(color.z, 0.0);
        assert_eq!(color.opacity(), 0.0);
    }

    /// Episode protocol: a chord through the inner hole crosses the gas
    /// twice. One call owns exactly the FIRST episode (the driver breaks in
    /// the hole), and the re-entry is handled by a fresh call on the tail,
    /// mirroring the scene's re-firing on the re-entry crossing.
    #[test]
    fn test_one_episode_per_call_with_reentry() {
        let disc = create_disc();
        let mk = |x: f64| Step {
            x: Point::new_cartesian(0.0, x, 0.5, 0.0),
            p: FourVector::new(1.0, 1.0, 0.0, 0.0, Point::new_cartesian(0.0, x, 0.5, 0.0)),
            t: 0.0,
            step: 0,
            walls: Walls::NONE,
        };
        // Chord at y = 0.5: gas episodes at |x| in ~(0.866, 2.958); the
        // window (-0.5 -> 0.5) lies wholly in the inner hole.
        let full: Vec<Step<CartesianChart>> = [-5.0, -2.0, -0.5, 0.5, 2.0, 5.0]
            .map(mk)
            .into_iter()
            .collect();
        let episode1: Vec<Step<CartesianChart>> =
            [-5.0, -2.0, -0.5, 0.5].map(mk).into_iter().collect();
        let episode2: Vec<Step<CartesianChart>> = [0.5, 2.0, 5.0].map(mk).into_iter().collect();

        let geometry = EuclideanSpace::new();
        let a = disc
            .raymarch(&geometry, &unit_frequency(), &full)
            .expect("full-slice raymarch should succeed");
        let b = disc
            .raymarch(&geometry, &unit_frequency(), &episode1)
            .expect("episode-1 raymarch should succeed");
        let c = disc
            .raymarch(&geometry, &unit_frequency(), &episode2)
            .expect("episode-2 raymarch should succeed");

        // The full slice accumulates ONLY episode 1 (break in the hole).
        assert_eq!(a.x, b.x);
        assert_eq!(a.y, b.y);
        assert_eq!(a.opacity(), b.opacity());
        // The re-entry call (starting outside, in the hole) marches episode 2.
        assert!(c.opacity() > 0.0);
    }

    /// If the inner hole is narrower than the local window spacing, no window
    /// lies wholly outside the volume: each one starts in gas or crosses a
    /// wall. The call must still end at the first
    /// inside-to-outside transition; otherwise it marches the far-side
    /// episode that the re-entry firing marches again (double counting).
    #[test]
    fn test_narrow_hole_does_not_double_count_far_episode() {
        let disc = create_disc();
        let mk = |x: f64| Step {
            x: Point::new_cartesian(0.0, x, 0.5, 0.0),
            p: FourVector::new(1.0, 1.0, 0.0, 0.0, Point::new_cartesian(0.0, x, 0.5, 0.0)),
            t: 0.0,
            step: 0,
            walls: Walls::NONE,
        };
        // Chord at y = 0.5: gas at |x| in ~(0.866, 2.958). The cut at -0.7
        // (r ~ 0.86) is the only point in the hole; the window (-0.7 -> 0.9)
        // crosses back INTO gas, so no window is fully outside.
        let full: Vec<Step<CartesianChart>> = [-5.0, -2.0, -0.7, 0.9, 2.0, 5.0]
            .map(mk)
            .into_iter()
            .collect();
        let episode1: Vec<Step<CartesianChart>> = [-5.0, -2.0, -0.7].map(mk).into_iter().collect();
        let reentry: Vec<Step<CartesianChart>> =
            [-0.7, 0.9, 2.0, 5.0].map(mk).into_iter().collect();

        let geometry = EuclideanSpace::new();
        let a = disc
            .raymarch(&geometry, &unit_frequency(), &full)
            .expect("full-slice raymarch should succeed");
        let b = disc
            .raymarch(&geometry, &unit_frequency(), &episode1)
            .expect("episode-1 raymarch should succeed");
        let c = disc
            .raymarch(&geometry, &unit_frequency(), &reentry)
            .expect("re-entry raymarch should succeed");

        // The full-slice call ends at the gas -> hole transition; the far
        // episode belongs exclusively to the re-entry call.
        assert_eq!(a.x, b.x);
        assert_eq!(a.opacity(), b.opacity());
        assert!(c.opacity() > 0.0);
    }

    /// Optically thick gas saturates: opacity approaches 1 (and the marcher
    /// is allowed to stop early once it does).
    #[test]
    fn test_dense_gas_saturates_opacity() {
        let disc = VolumetricDisc::new(
            1.0,
            3.0,
            Arc::new(FixedTextureMap {
                color: CIETristimulus::new(2.0, 1.0, 0.5, 1.0),
            }),
            Box::new(DummyTemperatureComputer),
            Vector3::new(0.0, 0.0, 1.0),
            4,
            42,
            500,
            0.01,
            0.5,
            1e6, // very dense
            Some(1000.0),
            5.0,
            5.0,
            Vector3::new(1.0, 1.0, 1.0),
            1.0,
        );
        let steps = straight_steps(Vector3::new(0.2, 0.0, 0.0), Vector3::new(5.0, 0.0, 0.0));

        let color = disc
            .raymarch(&EuclideanSpace::new(), &unit_frequency(), &steps)
            .expect("raymarch should succeed");

        assert!(color.opacity() > 0.99, "alpha = {}", color.opacity());
    }

    /// Vertical noise must be coupled into every fBM octave (4D periodic
    /// cylindrical noise) rather than extruding a 2D (r, phi) pattern
    /// vertically as concentric cylindrical curtains. Two radial slices
    /// separated by several vertical noise wavelengths should be nearly
    /// uncorrelated, and signed z avoids a mirror crease at z = 0.
    #[test]
    fn density_decorrelates_vertically_without_equatorial_mirror_crease() {
        let mut disc = create_disc();
        disc.center_disk_inner_radius = 1.0;
        disc.center_disk_outer_radius = 12.0;
        disc.step_size = 0.0005;
        disc.num_octaves = 8;
        disc.thickness = 0.2;
        disc.noise_scale = Vector3::new(10.0, 1.5, 18.0);
        disc.noise_offset = 2.0; // keep density strictly positive to measure raw noise correlation

        let z1: f64 = 0.03;
        let z2: f64 = 0.09; // delta_z = 0.06 -> ~4.3 vertical base cells at scale 18 * 4
        let falloff1 = disc.compute_vertical_falloff(z1.abs());
        let falloff2 = disc.compute_vertical_falloff(z2.abs());

        let n_samples = 400;
        let mut n1 = Vec::with_capacity(n_samples);
        let mut n2 = Vec::with_capacity(n_samples);
        let mut asym_diffs = 0usize;
        for i in 0..n_samples {
            let r = 2.5 + 7.0 * (i as f64 / n_samples as f64);
            let radial_env = (disc.center_disk_inner_radius / r).powf(1.5);
            let d1 = disc.compute_density(&Vector3::new(r, 0.0, z1)) / (falloff1 * radial_env);
            let d2 = disc.compute_density(&Vector3::new(r, 0.0, z2)) / (falloff2 * radial_env);
            let d1_neg = disc.compute_density(&Vector3::new(r, 0.0, -z1)) / (falloff1 * radial_env);
            n1.push(d1);
            n2.push(d2);
            if (d1 - d1_neg).abs() > 1e-3 {
                asym_diffs += 1;
            }
        }

        // Pearson correlation between radial noise profiles at z1 and z2
        // (with analytic vertical/radial envelopes factored out).
        let nm1 = n1.iter().sum::<f64>() / n_samples as f64;
        let nm2 = n2.iter().sum::<f64>() / n_samples as f64;
        let ncov: f64 = n1
            .iter()
            .zip(n2.iter())
            .map(|(a, b)| (a - nm1) * (b - nm2))
            .sum();
        let nvar1: f64 = n1.iter().map(|a| (a - nm1).powi(2)).sum();
        let nvar2: f64 = n2.iter().map(|b| (b - nm2).powi(2)).sum();
        let noise_corr = ncov / (nvar1 * nvar2).sqrt();

        assert!(
            noise_corr.abs() < 0.25,
            "vertical slices stayed strongly correlated (noise_corr={noise_corr:.3}): curtain extrusion still present"
        );
        assert!(
            asym_diffs > n_samples / 2,
            "expected signed z to break z -> -z mirror symmetry (asym_diffs={asym_diffs}/{n_samples})"
        );
    }

    #[test]
    fn density_is_continuous_across_azimuthal_branch_cut_and_midplane() {
        let mut disc = create_disc();
        disc.step_size = 0.001;
        disc.noise_scale = Vector3::new(3.0, 2.0, 6.0);
        disc.noise_offset = 1.0;

        // Across phi = +/- pi (negative x-axis) at nonzero height
        let eps = 1e-6;
        let a = disc.compute_density(&Vector3::new(-2.0, eps, 0.05));
        let b = disc.compute_density(&Vector3::new(-2.0, -eps, 0.05));
        assert_abs_diff_eq!(a, b, epsilon = 1e-4);

        // Across z = 0 equatorial plane
        let above = disc.compute_density(&Vector3::new(2.0, 0.3, eps));
        let below = disc.compute_density(&Vector3::new(2.0, 0.3, -eps));
        assert_abs_diff_eq!(above, below, epsilon = 1e-4);
    }

    #[test]
    fn vertical_scale_is_band_limited_to_raymarch_nyquist() {
        let mut disc = create_disc();
        disc.step_size = 0.01; // nyquist = 50.0
        disc.num_octaves = 8;
        disc.noise_scale = Vector3::new(1.5, 1.0, 20.0); // 4 * 20 = 80 > nyquist -> 0 octaves
        disc.noise_offset = 1.0;

        // With 0 resolvable octaves, fbm4 returns 0.0 so density depends only on
        // the smooth analytic envelope (identical at +z and -z).
        let pos = disc.compute_density(&Vector3::new(2.0, 0.4, 0.05));
        let neg = disc.compute_density(&Vector3::new(2.0, 0.4, -0.05));
        assert!(pos > 0.0);
        assert_abs_diff_eq!(pos, neg, epsilon = 1e-12);
    }

    /// Polar (face-on) views must not show radial Perlin lattice spokes at
    /// axis-aligned azimuths (0, pi/2, pi, 3pi/2) or fixed lattice crossings:
    /// radially averaging the positive noise across the disc should stay
    /// isotropic across azimuths.
    #[test]
    fn azimuthal_radial_mean_has_no_perlin_lattice_spokes() {
        let mut disc = create_disc();
        disc.center_disk_inner_radius = 0.795;
        disc.center_disk_outer_radius = 15.0;
        disc.step_size = 0.0008;
        disc.num_octaves = 8;
        disc.thickness = 0.055;
        disc.noise_scale = Vector3::new(3.5, 1.2, 12.0);
        disc.noise_offset = 0.02;

        let n_phi = 72;
        let n_r = 120;
        let mut radial_means = Vec::with_capacity(n_phi);
        for ip in 0..n_phi {
            let phi = 2.0 * std::f64::consts::PI * (ip as f64) / (n_phi as f64);
            let mut sum = 0.0;
            for ir in 0..n_r {
                let r = 2.0 + 10.0 * (ir as f64) / (n_r as f64);
                let radial_env = (disc.center_disk_inner_radius / r).powf(1.5);
                let d = disc.compute_density(&Vector3::new(r * phi.cos(), r * phi.sin(), 0.0))
                    / radial_env;
                sum += d;
            }
            radial_means.push(sum / n_r as f64);
        }

        let mean = radial_means.iter().sum::<f64>() / n_phi as f64;
        let var = radial_means
            .iter()
            .map(|m| (m - mean).powi(2))
            .sum::<f64>()
            / n_phi as f64;
        let cv = var.sqrt() / mean;
        assert!(
            cv < 0.12,
            "azimuthal radial-mean density varies too strongly across spokes (cv={cv:.3}, mean={mean:.4})"
        );
    }
}
