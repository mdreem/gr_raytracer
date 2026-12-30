use crate::geometry::coordinates::chart::GeometryChart;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::light::redshift::RayFrequencyData;
use crate::rendering::light::temperature::TemperatureComputer;
use crate::rendering::texture::{TextureMapHandle, UVCoordinates};
use crate::scene_objects::hittable::{ColorComputationData, Hittable, Intersection, Segment};
use nalgebra::Vector3;
use roots::{SimpleConvergency, find_root_brent};

pub struct Disc {
    center_disk_inner_radius: f64,
    center_disk_outer_radius: f64,
    texture_mapper: TextureMapHandle,
    temperature_computer: Box<dyn TemperatureComputer>,
    /// Linear multiplier on the emitted light only (opacity is untouched), so
    /// the disc can be dialed into the same brightness range as a starfield and
    /// both survive a single exposure.
    flux_scale: f64,
}

impl Disc {
    pub fn new(
        center_disk_inner_radius: f64,
        center_disk_outer_radius: f64,
        texture_mapper: TextureMapHandle,
        temperature_computer: Box<dyn TemperatureComputer>,
        flux_scale: f64,
    ) -> Self {
        // A temperature profile that ends at an inner edge (Novikov-Thorne: no flux inside the
        // ISCO) ends the disc there too. Each hit inside it used to fail its pixel.
        let center_disk_inner_radius = match temperature_computer.innermost_radius() {
            Some(edge) if center_disk_inner_radius < edge => {
                log::warn!(
                    "Disc inner radius {} is inside the temperature profile's inner edge {} \
                     (usually the ISCO); the disc starts at that edge instead.",
                    center_disk_inner_radius,
                    edge
                );
                edge
            }
            _ => center_disk_inner_radius,
        };
        Self {
            center_disk_inner_radius,
            center_disk_outer_radius,
            texture_mapper,
            temperature_computer,
            flux_scale,
        }
    }

    /// The hit at segment parameter `t`, where the ray is at `point` (Cartesian view) in the
    /// disc's plane, if that lies between the disc's radii.
    fn create_intersection<C: GeometryChart>(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        point: Vector3<f64>,
        t: f64,
        chart: C,
    ) -> Option<Intersection<C>> {
        // z is pinned to the disc plane: the root finder leaves a residual of rounding size
        // that must not leak into the radius, UV, emitter velocity or distance.
        let intersection_point_p = Point::new_cartesian(0.0, point[0], point[1], 0.0);
        // The disc's inner/outer radius are metric radial coordinates (the
        // convention the ISCO, orbit velocities, and temperature profile use).
        // In Kerr charts the equatorial Cartesian radius obeys
        // x^2 + y^2 = r^2 + a^2, so the Cartesian norm must not be compared
        // against them directly.
        let intersection_point_c = C::point_from_cartesian(chart, &intersection_point_p);
        let r = geometry.get_radial_coordinate(&intersection_point_c);

        if r >= self.center_disk_inner_radius && r <= self.center_disk_outer_radius {
            let phi = point[1].atan2(point[0]); // phi in x-y plane.
            let r_normalized = (r - self.center_disk_inner_radius)
                / (self.center_disk_outer_radius - self.center_disk_inner_radius);

            let u = 0.5 + 0.5 * r_normalized * phi.cos();
            let v = 0.5 + 0.5 * r_normalized * phi.sin();

            Some(Intersection {
                uv: UVCoordinates { u, v },
                intersection_point: intersection_point_c,
                s: t,
            })
        } else {
            None
        }
    }
}

/// Whether disc gas at `point` is inside the innermost stable circular orbit, where it plunges.
fn inside_isco<C: GeometryChart>(geometry: &dyn Geometry<Chart = C>, point: &Point<C>) -> bool {
    geometry
        .isco_radius()
        .is_some_and(|isco| geometry.get_radial_coordinate(point) < isco)
}

impl<C: GeometryChart> Hittable<C> for Disc {
    /// The disc lies in the plane z = 0 of the Cartesian view. The ray between two steps is
    /// followed along the segment's cubic Hermite curve there, the same curve the integrator's
    /// dense output uses, so the hit is as accurate as the steps themselves. The straight chord
    /// between the ends, used before, put the hit radius off by up to 3e-4 M for steps of the
    /// usual length near a black hole.
    fn intersects(
        &self,
        segment: &Segment<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>> {
        let [c0, c1, c2, c3] = segment.hermite_coefficients_cartesian();
        let position = |s: f64| c0 + (c1 + (c2 + c3 * s) * s) * s;
        let height = |s: f64| position(s)[2];

        // z(s) is monotonic between its turning points, the roots of z'(s): split [0, 1] there
        // and look for a sign change in each part. That also finds a ray that dips through the
        // plane and back within one step, where both ends are on the same side.
        let a = 3.0 * c3[2];
        let b = 2.0 * c2[2];
        let c = c1[2];
        let discriminant = b * b - 4.0 * a * c;

        // The interval's ends and up to two turning points, without a heap allocation per step.
        let mut points = [0.0, 1.0, 0.0, 0.0];
        let mut count = 2;
        if discriminant >= 0.0 {
            // Safe way to compute the roots of a quadratic equation. This will not blow up all
            // values if a is very small. See https://people.csail.mit.edu/bkph/articles/Quadratics.pdf
            let q = -0.5 * (b + discriminant.sqrt().copysign(b));
            for tp in [q / a, c / q] {
                if tp.is_finite() && tp > 0.0 && tp < 1.0 {
                    points[count] = tp;
                    count += 1;
                }
            }
        }
        let points = &mut points[..count];
        points.sort_unstable_by(f64::total_cmp);

        let chart = segment.chart();
        for window in points.windows(2) {
            let (p1, p2) = (window[0], window[1]);
            let (z1, z2) = (height(p1), height(p2));
            let t = if z1 == 0.0 {
                p1
            } else if z2 == 0.0 {
                p2
            } else if z1.signum() != z2.signum() {
                let mut conv = SimpleConvergency {
                    eps: 1e-14,
                    max_iter: 100,
                };
                match find_root_brent(p1, p2, &height, &mut conv) {
                    Ok(t) => t,
                    Err(_) => continue,
                }
            } else {
                continue;
            };

            let intersection = self.create_intersection(geometry, position(t), t, chart);
            if intersection.is_some() {
                return intersection;
            }
        }
        None
    }

    fn bounding_radius(&self, geometry: &dyn Geometry<Chart = C>) -> Option<f64> {
        geometry.view_radius_bound(self.center_disk_outer_radius)
    }

    fn color_at_uv(
        &self,
        color_computation_data: &ColorComputationData<C>,
        _geometry: &dyn Geometry<Chart = C>,
    ) -> Result<Radiance, RaytracerError> {
        let mut color = self.texture_mapper.color_at_uv(
            &color_computation_data.uv,
            &color_computation_data.temperature_data,
        )?;
        // Scale the emitted light, leaving alpha (opacity) intact so the disc
        // still fully occludes whatever is behind it.
        color.x *= self.flux_scale;
        color.y *= self.flux_scale;
        color.z *= self.flux_scale;
        Ok(Radiance::from_straight(color))
    }

    fn energy_of_emitter(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        step: &Step<C>,
    ) -> Result<f64, RaytracerError> {
        let position = step.x;
        let velocity = if inside_isco(geometry, &position) {
            geometry.get_plunging_velocity_at(&position)?
        } else {
            geometry.get_circular_orbit_velocity_at(&position)?
        };
        let momentum = step.p;
        Ok(geometry.inner_product(&position, &velocity, &momentum))
    }

    /// The gas moves along u = u^t d_t + u^phi d_phi, a combination of the two Killing vectors,
    /// so its energy follows from the ray's conserved p_t and p_phi without the momentum at the
    /// hit. Interpolating that momentum linearly between the steps cost up to 7.5e-5 of the
    /// redshift. In a quotient space p_phi is not conserved across the walls, so the momentum at
    /// the hit is used there.
    fn energy_of_emitter_from_constants(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        point: &Point<C>,
        frequency: &RayFrequencyData,
    ) -> Result<Option<f64>, RaytracerError> {
        // Inside the ISCO the gas plunges: its velocity has a radial part, which is no Killing
        // direction, so the momentum at the hit is needed there too.
        if geometry.quotient().is_some() || inside_isco(geometry, point) {
            return Ok(None);
        }
        let orbit = geometry.circular_orbit_killing_coefficients(point)?;
        Ok(Some(
            orbit.u_t * frequency.p_t + orbit.u_phi * frequency.p_phi,
        ))
    }

    fn temperature_of_emitter(
        &self,
        point: &Point<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Result<f64, RaytracerError> {
        let r = geometry.get_radial_coordinate(point);
        let temperature = self.temperature_computer.compute_temperature(r)?;
        Ok(temperature)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::coordinates::cartesian::CartesianChart;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::quotient::Walls;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::geometry::spacetimes::kerr::Kerr;
    use crate::rendering::light::color::Color;
    use crate::rendering::light::temperature::ConstantTemperatureComputer;
    use crate::rendering::texture::CheckerMapper;
    use std::sync::Arc;

    fn create_disc(inner: f64, outer: f64) -> Disc {
        Disc::new(
            inner,
            outer,
            Arc::new(CheckerMapper::new(
                0.0,
                5.0,
                5.0,
                Color::new(100, 0, 0, 255),
                Color::new(0, 100, 0, 255),
            )),
            Box::new(ConstantTemperatureComputer::new(1000.0)),
            1.0,
        )
    }

    fn crossing_at<C: GeometryChart>(
        geometry: &dyn Geometry<Chart = C>,
        chart: C,
        x: f64,
    ) -> Segment<C> {
        let start = C::point_from_cartesian(chart, &Point::new_cartesian(0.0, x, 0.0, 0.1));
        let end = C::point_from_cartesian(chart, &Point::new_cartesian(0.0, x, 0.0, -0.1));
        // Straight-line tangent, so the Cubic Hermite reduces to the linear crossing this fixture describes.
        let dir = end.get_spatial_vector_cartesian() - start.get_spatial_vector_cartesian();
        let p = FourVector::new(1.0, dir[0], dir[1], dir[2], start);
        Segment::new(
            &Step {
                x: start,
                p,
                t: 0.0,
                step: 0,
                walls: Walls::NONE,
            },
            &Step {
                x: end,
                p,
                t: 1.0,
                step: 1,
                walls: Walls::NONE,
            },
            geometry,
        )
    }

    #[test]
    fn test_disc_boundary_uses_metric_radial_coordinate_in_kerr() {
        // Kerr equatorial relation: x^2 + y^2 = r^2 + a^2. A plane crossing
        // at Cartesian radius R corresponds to Boyer-Lindquist
        // r = sqrt(R^2 - a^2), so points slightly outside the inner edge in
        // Cartesian norm can lie INSIDE it in the metric radial coordinate.
        let geometry = Kerr::new(1.0, 0.499, 1e-4);
        let disc = create_disc(0.795, 8.0);

        // Cartesian R = 0.8 -> BL r = sqrt(0.64 - 0.499^2) ~ 0.625 < 0.795:
        // no gas there.
        let segment = crossing_at(&geometry, geometry.kerr_schild_chart(), 0.8);
        assert!(disc.intersects(&segment, &geometry).is_none());

        // Cartesian R = 0.95 -> BL r ~ 0.808 > 0.795: inside the disc.
        let segment = crossing_at(&geometry, geometry.kerr_schild_chart(), 0.95);
        assert!(disc.intersects(&segment, &geometry).is_some());

        // Outer edge: Cartesian R = 8.01 -> BL r ~ 7.994 < 8.0: still gas.
        let segment = crossing_at(&geometry, geometry.kerr_schild_chart(), 8.01);
        assert!(disc.intersects(&segment, &geometry).is_some());
    }

    #[test]
    fn test_disc_boundary_unchanged_in_flat_space() {
        let geometry = EuclideanSpace::new();
        let disc = create_disc(3.05, 8.0);

        let segment = crossing_at(&geometry, CartesianChart::Cartesian, 3.0);
        assert!(disc.intersects(&segment, &geometry).is_none());
        let segment = crossing_at(&geometry, CartesianChart::Cartesian, 3.1);
        assert!(disc.intersects(&segment, &geometry).is_some());
        let segment = crossing_at(&geometry, CartesianChart::Cartesian, 8.1);
        assert!(disc.intersects(&segment, &geometry).is_none());
    }

    #[test]
    fn test_disc_uv_normalization_uses_metric_radius() {
        // At the disc's inner edge the normalized UV radius must be ~0
        // (texture inner boundary), evaluated in the metric radial
        // coordinate, not the Cartesian norm.
        let geometry = Kerr::new(1.0, 0.499, 1e-4);
        let disc = create_disc(0.795, 8.0);

        // Cartesian R such that BL r == inner edge: R = sqrt(r^2 + a^2).
        let r_inner_cartesian = (0.795f64 * 0.795 + 0.499 * 0.499).sqrt();
        let segment = crossing_at(
            &geometry,
            geometry.kerr_schild_chart(),
            r_inner_cartesian + 1e-6,
        );
        let intersection = disc
            .intersects(&segment, &geometry)
            .expect("should hit the inner edge");
        // u = 0.5 + 0.5 * r_normalized * cos(phi); at phi = 0 and
        // r_normalized ~ 0 this is ~0.5.
        assert!((intersection.uv.u - 0.5).abs() < 1e-3);
        assert!((intersection.uv.v - 0.5).abs() < 1e-3);
    }

    /// A step with fixed in-plane position (radius `x`, phi = 0), endpoint
    /// heights `z0`/`z1` above the disc plane, and Cartesian z-velocities
    /// `m0`/`m1`. The affine step length is 1, so the Cartesian z of p times `d_lambda`
    /// returns `m0`/`m1` directly as the cubic's endpoint slopes. Used to
    /// exercise the same-side cubic branch, where both endpoints share a sign
    /// and the straight chord finds no crossing.
    fn dip_steps(x: f64, z0: f64, z1: f64, m0: f64, m1: f64) -> Segment<CartesianChart> {
        Segment::new(
            &Step {
                x: Point::new_cartesian(0.0, x, 0.0, z0),
                p: FourVector::new(1.0, 0.0, 0.0, m0, Point::new_cartesian(0.0, x, 0.0, z0)),
                t: 0.0,
                step: 0,
                walls: Walls::NONE,
            },
            &Step {
                x: Point::new_cartesian(0.0, x, 0.0, z1),
                p: FourVector::new(1.0, 0.0, 0.0, m1, Point::new_cartesian(0.0, x, 0.0, z1)),
                t: 1.0,
                step: 1,
                walls: Walls::NONE,
            },
            &EuclideanSpace::new(),
        )
    }

    #[test]
    fn test_cubic_detects_symmetric_same_side_dip() {
        // Both endpoints above the plane (z = 0.1) but the path dips through
        // it and back (m0 < 0, m1 > 0). The straight chord between them never
        // crosses, so only the cubic Hermite catches it. Symmetric slopes make
        // c3 = 0, so this also drives the a -> 0 (parabola) branch of the
        // numerically stable quadratic solve.
        let geometry = EuclideanSpace::new();
        let disc = create_disc(3.0, 8.0);
        let segment = dip_steps(5.0, 0.1, 0.1, -1.0, 1.0);
        let hit = disc
            .intersects(&segment, &geometry)
            .expect("cubic must catch the same-side dip");
        // The hit must sit on the disc plane, not at the chord's z (0.1);
        // otherwise the radius/UV/emitter are evaluated off the disc.
        assert!(hit.intersection_point.get_spatial_vector_cartesian()[2].abs() < 1e-9);
    }

    #[test]
    fn test_cubic_detects_asymmetric_same_side_dip() {
        // Genuine cubic (c3 != 0): both endpoints positive, asymmetric slopes,
        // still dips below zero and back.
        let geometry = EuclideanSpace::new();
        let disc = create_disc(3.0, 8.0);
        let segment = dip_steps(5.0, 0.1, 0.3, -2.0, 1.0);
        assert!(disc.intersects(&segment, &geometry).is_some());
    }

    #[test]
    fn test_cubic_same_side_no_dip_misses() {
        // Same-sign endpoints with interior turning points, but the curve
        // never reaches the far side of zero: no crossing, so None. Exercises
        // the "turning points exist but no sub-interval brackets a root" path.
        let geometry = EuclideanSpace::new();
        let disc = create_disc(3.0, 8.0);
        let segment = dip_steps(5.0, 0.1, 0.3, 1.0, 1.0);
        assert!(disc.intersects(&segment, &geometry).is_none());
    }

    #[test]
    fn test_cubic_same_side_monotone_misses() {
        // Same-sign, strictly monotone: the derivative has no real roots
        // (discriminant < 0), so the early-out returns None without a solve.
        let geometry = EuclideanSpace::new();
        let disc = create_disc(3.0, 8.0);
        let segment = dip_steps(5.0, 0.1, 1.0, 1.0, 1.0);
        assert!(disc.intersects(&segment, &geometry).is_none());
    }

    #[test]
    fn test_cubic_dip_outside_annulus_misses() {
        // Same dip geometry, but the in-plane radius (1.0) is inside the disc
        // inner edge (3.0), so the crossing lands off the gas: None.
        let geometry = EuclideanSpace::new();
        let disc = create_disc(3.0, 8.0);
        let segment = dip_steps(1.0, 0.1, 0.1, -1.0, 1.0);
        assert!(disc.intersects(&segment, &geometry).is_none());
    }

    /// A null ray in Schwarzschild (r_s = 2) that swings around the hole and through the disc.
    fn lensed_ray()
    -> crate::rendering::ray::Ray<crate::geometry::atlases::spherical::SphericalChart> {
        let (r, theta) = (30.0, std::f64::consts::FRAC_PI_2 - 0.3);
        let position = Point::new_spherical(0.0, r, theta, 0.0);
        let (p_r, p_theta, p_phi): (f64, f64, f64) = (-1.0, 0.004, 0.006);
        let f = 1.0 - 2.0 / r;
        let spatial = p_r * p_r / f + r * r * (p_theta * p_theta + (theta.sin() * p_phi).powi(2));
        let p_t = (spatial / f).sqrt();
        crate::rendering::ray::Ray::new(
            0,
            0,
            position,
            FourVector::new(p_t, p_r, p_theta, p_phi, position),
        )
    }

    /// The radii at which `lensed_ray`, traced to tolerance `epsilon`, hits the disc, and the
    /// longest step that held a hit.
    fn disc_hit_radii(epsilon: f64) -> (Vec<f64>, f64) {
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let disc = create_disc(2.5, 25.0);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(20_000, 60.0, 0.01, epsilon),
        );
        let (path, _) = integrator.integrate(&lensed_ray()).unwrap();
        let (mut radii, mut longest) = (Vec::new(), 0.0f64);
        for window in path.steps.windows(2) {
            if window[0].x.chart != window[1].x.chart {
                continue;
            }
            let segment = Segment::new(&window[0], &window[1], &geometry);
            if let Some(hit) = disc.intersects(&segment, &geometry) {
                radii.push(geometry.get_radial_coordinate(&hit.intersection_point));
                let chord = window[1].x.get_spatial_vector_cartesian()
                    - window[0].x.get_spatial_vector_cartesian();
                longest = longest.max(chord.norm());
            }
        }
        (radii, longest)
    }

    /// The hit follows the ray's Hermite curve between two steps, so where a ray meets the disc
    /// does not depend on where its steps happen to fall. The straight chord was off by 1e-4 and
    /// more for steps of this length.
    #[test]
    fn the_hit_radius_does_not_depend_on_the_step_length() {
        let (coarse, longest) = disc_hit_radii(1e-9);
        let (fine, _) = disc_hit_radii(1e-13);
        assert!(longest > 0.1, "longest step with a hit: {longest}");
        assert!(coarse.len() >= 2, "{coarse:?}");
        assert_eq!(coarse.len(), fine.len(), "{coarse:?} vs {fine:?}");
        for (coarse, fine) in coarse.iter().zip(&fine) {
            assert!((coarse - fine).abs() < 2e-6, "{coarse} vs {fine}");
        }
    }

    /// The emitter's energy from the conserved p_t and p_phi is the inner product of the gas's
    /// velocity with the momentum, wherever along the ray it is taken.
    #[test]
    fn the_energy_from_constants_is_the_inner_product_with_the_orbit_velocity() {
        use crate::geometry::geometry::SupportQuantities;
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        use crate::rendering::light::redshift::RedshiftComputer;
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let disc = create_disc(2.5, 25.0);
        let ray = lensed_ray();
        let observer = geometry.get_stationary_velocity_at(&ray.position);
        let frequency = RedshiftComputer::new(&geometry).get_ray_frequency_data(&ray, &observer);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(20_000, 60.0, 0.01, 1e-12),
        );
        let (path, _) = integrator.integrate(&ray).unwrap();
        let mut checked = 0;
        for step in &path.steps {
            let r = geometry.get_radial_coordinate(&step.x);
            if !(6.5..25.0).contains(&r) {
                continue;
            }
            let from_constants =
                Hittable::energy_of_emitter_from_constants(&disc, &geometry, &step.x, &frequency)
                    .unwrap()
                    .unwrap();
            let from_momentum = Hittable::energy_of_emitter(&disc, &geometry, step).unwrap();
            assert!(
                (from_constants - from_momentum).abs() < 1e-9 * from_momentum.abs(),
                "{from_constants} vs {from_momentum} at r = {r}"
            );
            checked += 1;
        }
        assert!(checked > 10);
    }

    /// The momentum at a point within a step, from the derivative of the step's Hermite curve,
    /// keeps the ray's conserved energy and angular momentum far better than the two ends'
    /// momenta interpolated linearly.
    #[test]
    fn the_momentum_within_a_step_keeps_the_constants_of_motion() {
        use crate::geometry::geometry::{InnerProduct, SupportQuantities};
        use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
        use crate::rendering::integration::integrator::{IntegrationConfiguration, Integrator};
        let geometry = Schwarzschild::new(2.0, 1e-4);
        let ray = lensed_ray();
        let constants = |x: &Point<_>, p: &FourVector<_>| {
            let e_t = FourVector::new(1.0, 0.0, 0.0, 0.0, *x);
            (
                geometry.inner_product(x, &e_t, p),
                geometry.inner_product(x, &geometry.axial_killing_vector(x), p),
            )
        };
        let (p_t, p_phi) = constants(&ray.position, &ray.momentum);
        let integrator = Integrator::new(
            &geometry,
            IntegrationConfiguration::new(20_000, 60.0, 0.01, 1e-9),
        );
        let (path, _) = integrator.integrate(&ray).unwrap();
        let (mut worst_hermite, mut worst_linear) = (0.0f64, 0.0f64);
        for window in path.steps.windows(2) {
            let r = geometry.get_radial_coordinate(&window[0].x);
            if window[0].x.chart != window[1].x.chart || r > 12.0 {
                continue;
            }
            let segment = Segment::new(&window[0], &window[1], &geometry);
            let [c0, c1, c2, c3] = segment.hermite_coefficients();
            let s = 0.5;
            let point = Point::new_from_vector(
                c0 + (c1 + (c2 + c3 * s) * s) * s,
                window[0].x.chart,
            );
            let error = |p: &FourVector<_>| {
                let (t, phi) = constants(&point, p);
                ((t - p_t) / p_t).abs().max(((phi - p_phi) / p_phi).abs())
            };
            let hermite = segment.momentum_at(s, &point, &geometry).unwrap();
            let linear = FourVector::new(
                0.5 * (window[0].p[0] + window[1].p[0]),
                0.5 * (window[0].p[1] + window[1].p[1]),
                0.5 * (window[0].p[2] + window[1].p[2]),
                0.5 * (window[0].p[3] + window[1].p[3]),
                point,
            );
            worst_hermite = worst_hermite.max(error(&hermite));
            worst_linear = worst_linear.max(error(&linear));
        }
        assert!(worst_hermite < 2e-5, "{worst_hermite:e}");
        assert!(
            worst_linear > 10.0 * worst_hermite,
            "linear {worst_linear:e}, Hermite {worst_hermite:e}"
        );
    }

    /// A Novikov-Thorne profile has no flux inside the ISCO: a disc asked to start further in
    /// starts at the ISCO, instead of failing every pixel that hits it there.
    #[test]
    fn a_disc_with_a_novikov_thorne_profile_starts_at_the_isco() {
        use crate::rendering::light::temperature::KerrTemperatureComputer;
        let disc = |inner: f64| {
            Disc::new(
                inner,
                20.0,
                Arc::new(CheckerMapper::new(
                    0.0,
                    5.0,
                    5.0,
                    Color::new(100, 0, 0, 255),
                    Color::new(0, 100, 0, 255),
                )),
                Box::new(KerrTemperatureComputer::new(5000.0, 0.0, 20.0, 0.0, 2.0).unwrap()),
                1.0,
            )
        };
        assert_eq!(disc(3.0).center_disk_inner_radius, 6.0);
        assert_eq!(disc(8.0).center_disk_inner_radius, 8.0);
        assert_eq!(create_disc(3.0, 8.0).center_disk_inner_radius, 3.0);
    }
}
