pub mod debug;
use crate::geometry::coordinates::chart::Chart;
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::four_vector::FourVector;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::geometry::tetrad::{Tetrad, TetradValidator};
use crate::rendering::ray::Ray;
use log::{debug, trace};
use nalgebra::Vector3;

#[derive(Debug, PartialEq, thiserror::Error)]
pub enum CameraError {
    #[error(
        "Boyer-Lindquist camera is too close to a spin-axis pole; use Kerr (Kerr-Schild) for polar cameras"
    )]
    PolarBoyerLindquistPosition,
    #[error("Tetrad is not orthonormal")]
    TetradNotOrthonormal,
}

#[derive(Debug, Clone)]
pub struct Camera<C: Chart> {
    /// Full edge-to-edge vertical field of view, in radians.
    vertical_fov_radians: f64,
    pub rows: i64,
    pub columns: i64,
    pub position: Point<C>,
    pub velocity: FourVector<C>,
    tetrad: Tetrad<C>,
    spatial_signature: f64,
    spatial_handedness: f64,
}

pub fn lorentz_transform_tetrad<G: Geometry<Chart = C>, C: Chart>(
    geometry: &G,
    tetrad: &Tetrad<C>,
    position: &Point<C>,
    velocity: &FourVector<C>,
) -> Tetrad<C> {
    let lorentz = geometry.lorentz_transformation(position, velocity);

    debug!("lorentz transformation: {:?}", lorentz);

    // TODO: Move matrix multiplication to FourVector.
    let t_vec = lorentz * tetrad.t.vector;
    let x_vec = lorentz * tetrad.x.vector;
    let y_vec = lorentz * tetrad.y.vector;
    let z_vec = lorentz * tetrad.z.vector;

    Tetrad::new(
        *position,
        FourVector::new(t_vec[0], t_vec[1], t_vec[2], t_vec[3], tetrad.t.at),
        FourVector::new(x_vec[0], x_vec[1], x_vec[2], x_vec[3], tetrad.x.at),
        FourVector::new(y_vec[0], y_vec[1], y_vec[2], y_vec[3], tetrad.y.at),
        FourVector::new(z_vec[0], z_vec[1], z_vec[2], z_vec[3], tetrad.z.at),
    )
}

// TODO: This likely assumes cartesian vectors. Confirm.
fn rotate<C: Chart>(
    v1: FourVector<C>,
    v2: FourVector<C>,
    angle: f64,
) -> (FourVector<C>, FourVector<C>) {
    let v1_rotated = angle.cos() * v1 + angle.sin() * v2;
    let v2_rotated = -angle.sin() * v1 + angle.cos() * v2;

    (v1_rotated, v2_rotated)
}

fn spatial_basis_vector_cartesian<C: CartesianConvertible>(
    _position: &Point<C>,
    vector: &FourVector<C>,
) -> Vector3<f64> {
    let v = vector.to_cartesian().vector;
    Vector3::new(v[1], v[2], v[3])
}

fn spatial_handedness<C: CartesianConvertible>(position: &Point<C>, tetrad: &Tetrad<C>) -> f64 {
    let x = spatial_basis_vector_cartesian(position, &tetrad.x);
    let y = spatial_basis_vector_cartesian(position, &tetrad.y);
    let z = spatial_basis_vector_cartesian(position, &tetrad.z);

    let triple_product = x.dot(&y.cross(&z));
    if !triple_product.is_finite() || triple_product.abs() <= 1e-12 {
        return tetrad.x.at.chart.tetrad_handedness_fallback();
    }
    if triple_product >= 0.0 { 1.0 } else { -1.0 }
}

impl<C: CartesianConvertible> Camera<C> {
    /// Create a stereographic camera with a full vertical field of view in radians.
    /// The intended range is `0 < vertical_fov_radians < 2 * PI`.
    pub fn new<G: Geometry<Chart = C>>(
        position: Point<C>,
        velocity: FourVector<C>,
        vertical_fov_radians: f64,
        rows: i64,
        columns: i64,
        phi: f64,
        theta: f64,
        psi: f64,
        geometry: &G,
    ) -> Result<Camera<C>, CameraError> {
        geometry.validate_camera_position(&position)?;
        let original_tetrad = geometry.get_tetrad_at(&position);

        let tetrad_validator = TetradValidator::new(geometry);
        tetrad_validator.validate(&original_tetrad)?;

        let (a_prime, b_prime) = rotate(original_tetrad.x, original_tetrad.y, phi);
        let (z, a_two_prime) = rotate(original_tetrad.z, a_prime, theta);
        let (x, y) = rotate(a_two_prime, b_prime, psi);

        let rotated_tetrad = Tetrad::new(position, original_tetrad.t, x, y, z);
        debug!("rotated tetrad: {}", rotated_tetrad);

        let tetrad = lorentz_transform_tetrad(geometry, &rotated_tetrad, &position, &velocity);
        debug!("lorentz transformed tetrad: {}", tetrad);
        tetrad_validator.validate(&tetrad)?;
        let spatial_handedness = spatial_handedness(&position, &tetrad);

        let signature = geometry.signature();
        debug_assert!(
            (signature[1] - signature[2]).abs() < 1e-12
                && (signature[2] - signature[3]).abs() < 1e-12,
            "Camera projection expects equal spatial signature components"
        );

        Ok(Self {
            position,
            velocity,
            vertical_fov_radians,
            rows,
            columns,
            tetrad,
            spatial_signature: signature[3],
            spatial_handedness,
        })
    }

    /// Recover a photon direction in this observer's orthonormal sky frame.
    /// The momentum must be at the camera event in the camera's chart.
    /// Coordinate spatial components are not physical sky directions in a
    /// curved metric or for a boosted observer.
    pub(crate) fn local_direction_of<G: Geometry<Chart = C>>(
        &self,
        geometry: &G,
        momentum: &FourVector<C>,
    ) -> Vector3<f64> {
        Vector3::new(
            geometry.inner_product(&self.position, &self.tetrad.x, momentum),
            geometry.inner_product(&self.position, &self.tetrad.y, momentum),
            geometry.inner_product(&self.position, &self.tetrad.z, momentum),
        )
        .scale(self.spatial_signature)
        .normalize()
    }

    fn image_plane_half_height(&self) -> f64 {
        // The paper uses alpha = half the horizontal FOV. We use the full
        // vertical FOV, so its tan(alpha / 2) becomes tan(vertical_fov / 4).
        (self.vertical_fov_radians / 4.0).tan()
    }

    /// Generates a unit spacelike sky direction using stereographic projection.
    ///
    /// Algorithm (from https://arxiv.org/abs/1511.06025):
    /// 1. Map pixel (row, col) to image plane coordinates (i', j')
    /// 2. Construct spacelike vector: w = e_z + i' e_x + j' e_y
    /// 3. Project to sky direction: k = -e_z + 2w / (spatial_signature * w·w)
    ///
    /// This gives k·k = spatial_signature in the observer's tetrad frame.
    /// Subtracting the timelike tetrad vector in `get_ray_for` gives null momentum.
    ///
    /// Coordinate convention:
    /// - e_x: horizontal (right) in image
    /// - e_y: vertical (up) in image
    /// - e_z: camera forward direction
    ///
    /// row, column range from 1..R, 1..C in https://arxiv.org/abs/1511.06025, but here we work
    /// with 0-based indices. This needs to be accounted for below.
    fn get_direction_for(&self, row: f64, column: f64) -> FourVector<C> {
        let shifted_column = column + 1.0; // Convert to 1-based index.
        let shifted_row = row + 1.0; // Convert to 1-based index.
        let plane_half_height = self.image_plane_half_height();
        // Use the same image-plane scale in both directions for square pixels.
        let i_prime = self.spatial_handedness
            * (2.0 * plane_half_height / (self.rows as f64))
            * (shifted_column - (self.columns as f64 + 1.0) / 2.0);
        let j_prime = (2.0 * plane_half_height / (self.rows as f64))
            * (shifted_row - (self.rows as f64 + 1.0) / 2.0);

        let w = self.tetrad.z + i_prime * self.tetrad.x + j_prime * self.tetrad.y;
        // Keep the paper-style notation w_squared = w·w. Its sign depends on the
        // metric signature, so normalize with spatial_signature to keep the same formula.
        let w_squared = self.spatial_signature * (1.0 + i_prime * i_prime + j_prime * j_prime);

        -self.tetrad.z + 2.0 * w / (self.spatial_signature * w_squared)
    }

    /// Approximate angular width of one pixel at the image centre, in radians.
    /// Stereographic theta = 2 atan(r) has derivative 2 at the centre, giving
    /// 4 tan(vertical_fov / 4) / rows. Angular pixel widths vary across the image;
    /// this central scale is used as the accuracy check's reference threshold.
    pub fn pixel_angle(&self) -> f64 {
        4.0 * self.image_plane_half_height() / self.rows as f64
    }

    pub fn get_ray_for(&self, row: i64, column: i64) -> Ray<C> {
        let direction = self.get_direction_for(row as f64, column as f64);
        trace!("direction ({}|{}): {:?}", row, column, direction);
        // Trace the physical photon that arrives at the camera from
        // `direction`: its traced momentum N - e_t is past-directed, so the
        // integration marches backwards in time, from the camera out towards
        // the emitter. The future-directed outbound ray (N + e_t) is not the
        // same geodesic: it flips the Doppler term of the redshift for moving
        // emitters and follows a path with reversed frame dragging in Kerr.
        let momentum = direction + (-self.tetrad.t);
        Ray::new(row, column, self.position, momentum)
    }

    pub fn get_ray_for_offset(&self, row: i64, column: i64, dx: f64, dy: f64) -> Ray<C> {
        // The original pixel is in the middle of the sweeping interval from 0.0...1.0, so we need to subtract 0.5 to get the correct offset.
        let direction =
            self.get_direction_for((row as f64) + (dy - 0.5), (column as f64) + (dx - 0.5));
        trace!("direction ({}|{}): {:?}", row, column, direction);
        let momentum = direction + (-self.tetrad.t);
        Ray::new(row, column, self.position, momentum)
    }
}

#[cfg(test)]
mod tests {
    use crate::geometry::atlases::kerr::KerrChart;
    use crate::geometry::coordinates::conversion::CartesianConvertible;
    use crate::geometry::four_vector::FourVector;
    use crate::geometry::geometry::{Geometry, InnerProduct, Signature};
    use crate::geometry::point::Point;
    use crate::geometry::spacetimes::euclidean::EuclideanSpace;
    use crate::geometry::spacetimes::euclidean_spherical::EuclideanSpaceSpherical;
    use crate::geometry::spacetimes::kerr::Kerr;
    use crate::geometry::spacetimes::schwarzschild::Schwarzschild;
    use crate::geometry::spherical_coordinates_helper::{
        cartesian_to_spherical, spherical_to_cartesian,
    };
    use crate::rendering::camera::Camera;
    use approx::assert_abs_diff_eq;
    use std::f64::consts::PI;

    #[test]
    fn vertical_fov_matches_image_borders() {
        let geometry = EuclideanSpace::new();
        let position = Point::new_cartesian(0.0, 1.0, 0.0, 0.0);
        for fov_degrees in [30.0_f64, 90.0, 180.0, 270.0] {
            let vertical_fov = fov_degrees.to_radians();
            for (rows, columns) in [(11, 21), (1080, 1920)] {
                let camera = Camera::new(
                    position,
                    FourVector::new(1.0, 0.0, 0.0, 0.0, position),
                    vertical_fov,
                    rows,
                    columns,
                    0.0,
                    0.0,
                    0.0,
                    &geometry,
                )
                .unwrap();
                let center_column = (columns as f64 - 1.0) / 2.0;
                for (row, sign) in [(-0.5, -1.0), (rows as f64 - 0.5, 1.0)] {
                    let direction = camera.local_direction_of(
                        &geometry,
                        &camera.get_direction_for(row, center_column),
                    );
                    // Measure each edge from the view axis: the shortest angle
                    // between both edges would fold FOVs greater than 180 degrees.
                    assert_abs_diff_eq!(
                        direction.y.atan2(direction.z),
                        sign * vertical_fov / 2.0,
                        epsilon = 1e-12
                    );
                }
            }
        }
    }

    #[test]
    fn pixel_angle_matches_adjacent_central_rays() {
        let geometry = EuclideanSpace::new();
        let position = Point::new_cartesian(0.0, 1.0, 0.0, 0.0);
        for fov_degrees in [30.0_f64, 90.0, 180.0, 270.0] {
            for resolution in [1080, 2160] {
                for horizontal in [false, true] {
                    // An even dimension straddles the optical axis; the odd
                    // perpendicular dimension places both rays on that axis.
                    let (rows, columns) = if horizontal {
                        (resolution + 1, resolution)
                    } else {
                        (resolution, resolution + 1)
                    };
                    let camera = Camera::new(
                        position,
                        FourVector::new(1.0, 0.0, 0.0, 0.0, position),
                        fov_degrees.to_radians(),
                        rows,
                        columns,
                        0.0,
                        0.0,
                        0.0,
                        &geometry,
                    )
                    .unwrap();
                    let a = if horizontal {
                        camera.get_ray_for(rows / 2, columns / 2 - 1)
                    } else {
                        camera.get_ray_for(rows / 2 - 1, columns / 2)
                    };
                    let b = camera.get_ray_for(rows / 2, columns / 2);
                    let u = camera.local_direction_of(&geometry, &a.momentum);
                    let v = camera.local_direction_of(&geometry, &b.momentum);
                    let separation = u.cross(&v).norm().atan2(u.dot(&v));
                    // pixel_angle is a differential approximation. At these
                    // resolutions its finite-pixel error is below two ppm.
                    assert_abs_diff_eq!(
                        camera.pixel_angle(),
                        separation,
                        epsilon = separation * 2e-6
                    );
                }
            }
        }
    }

    #[test]
    fn test_get_direction_for() {
        let position = Point::new_cartesian(0.0, 1.0, 0.0, 0.0);
        let camera = Camera::new(
            position.clone(),
            FourVector::new(1.0, 0.0, 0.0, 0.0, position),
            PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &EuclideanSpace::new(),
        )
        .unwrap();
        let geometry = EuclideanSpace::new();

        let top_left_corner = camera.get_direction_for(0.0, 0.0);
        let top_right_corner = camera.get_direction_for(0.0, 10.0);
        let middle = camera.get_direction_for(5.0, 5.0);
        let bottom_left_corner = camera.get_direction_for(10.0, 0.0);
        let bottom_right_corner = camera.get_direction_for(10.0, 10.0);

        let corner = -0.6853582554517135;
        let corner_z = 0.24610591900311507;
        assert_abs_diff_eq!(
            top_left_corner.vector,
            FourVector::new(0.0, corner_z, -corner, corner, position).vector
        );
        let top_left_corner_scalar =
            geometry.inner_product(&position, &top_left_corner, &top_left_corner);
        assert_abs_diff_eq!(top_left_corner_scalar, -1.0);

        assert_abs_diff_eq!(
            top_right_corner.vector,
            FourVector::new(0.0, corner_z, corner, corner, position).vector
        );
        let top_right_corner_scalar =
            geometry.inner_product(&position, &top_right_corner, &top_right_corner);
        assert_abs_diff_eq!(top_right_corner_scalar, -1.0);

        assert_abs_diff_eq!(
            middle.vector,
            FourVector::new(0.0, -1.0, 0.0, 0.0, position).vector
        );
        let middle_scalar = geometry.inner_product(&position, &middle, &middle);
        assert_abs_diff_eq!(middle_scalar, -1.0);

        assert_abs_diff_eq!(
            bottom_left_corner.vector,
            FourVector::new(0.0, corner_z, -corner, -corner, position).vector
        );
        let bottom_left_corner_scalar =
            geometry.inner_product(&position, &bottom_left_corner, &bottom_left_corner);
        assert_abs_diff_eq!(bottom_left_corner_scalar, -1.0);

        assert_abs_diff_eq!(
            bottom_right_corner.vector,
            FourVector::new(0.0, corner_z, corner, -corner, position).vector
        );
        let bottom_right_corner_scalar =
            geometry.inner_product(&position, &bottom_right_corner, &bottom_right_corner);
        assert_abs_diff_eq!(bottom_right_corner_scalar, -1.0);
    }

    #[test]
    fn centered_offset_produces_the_base_pixel_ray() {
        let geometry = EuclideanSpace::new();
        let camera = Camera::new(
            Point::new_cartesian(0.0, 1.0, 0.0, 0.0),
            FourVector::new(1.0, 0.0, 0.0, 0.0, Point::new_cartesian(0.0, 1.0, 0.0, 0.0)),
            PI,
            11,
            11,
            0.0,
            0.0,
            0.0,
            &geometry,
        )
        .unwrap();

        let base = camera.get_ray_for(3, 7);
        let centered = camera.get_ray_for_offset(3, 7, 0.5, 0.5);

        assert_eq!(centered.row, base.row);
        assert_eq!(centered.col, base.col);
        assert_abs_diff_eq!(centered.position.vector, base.position.vector);
        assert_abs_diff_eq!(centered.momentum.vector, base.momentum.vector);
    }

    #[test]
    fn test_get_ray_for_different_geometries_euclidean() {
        let position = Point::new_cartesian(0.0, 0.0, 1.0, 0.0);
        let velocity = FourVector::new(1.0, 0.0, 0.0, 0.0, position);

        let geometry_euclidean = EuclideanSpace::new();
        let camera_euclidean = Camera::new(
            position.clone(),
            velocity.clone(),
            PI,
            100,
            100,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &geometry_euclidean,
        )
        .unwrap();

        let geometry_euclidean_spherical = EuclideanSpaceSpherical::new();
        let position_spherical = cartesian_to_spherical(&position);
        let camera_euclidean_spherical = Camera::new(
            position_spherical,
            FourVector::new(1.0, 0.0, 0.0, 0.0, position_spherical),
            PI,
            100,
            100,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &geometry_euclidean_spherical,
        )
        .unwrap();

        for _row in 0..100 {
            for _col in 0..100 {
                let ray_euclidean = camera_euclidean.get_ray_for(_row, _col);
                let ray_euclidean_spherical = camera_euclidean_spherical.get_ray_for(_row, _col);
                assert_abs_diff_eq!(
                    ray_euclidean.position.vector,
                    spherical_to_cartesian(&ray_euclidean_spherical.position).vector,
                    epsilon = 1e-10
                );
            }
        }
    }

    #[test]
    fn test_get_ray_for_different_geometries_schwarzschild() {
        let position = Point::new_cartesian(0.0, 0.0, 1.0, 0.0);
        let velocity = FourVector::new(1.0, 0.0, 0.0, 0.0, position);

        let geometry_euclidean = EuclideanSpace::new();
        let camera_euclidean = Camera::new(
            position.clone(),
            velocity.clone(),
            PI,
            100,
            100,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &geometry_euclidean,
        )
        .unwrap();

        let geometry_euclidean_schwarzschild = Schwarzschild::new(0.0, 0.0);
        let position_spherical = cartesian_to_spherical(&position);
        let camera_euclidean_schwarzschild = Camera::new(
            position_spherical,
            FourVector::new(1.0, 0.0, 0.0, 0.0, position_spherical),
            PI,
            100,
            100,
            0.0,
            PI / 2.0,
            PI / 2.0,
            &geometry_euclidean_schwarzschild,
        )
        .unwrap();

        for _row in 0..100 {
            for _col in 0..100 {
                let ray_euclidean = camera_euclidean.get_ray_for(_row, _col);
                let ray_euclidean_schwarzschild =
                    camera_euclidean_schwarzschild.get_ray_for(_row, _col);
                assert_abs_diff_eq!(
                    ray_euclidean.position.vector,
                    spherical_to_cartesian(&ray_euclidean_schwarzschild.position).vector,
                    epsilon = 1e-10
                );
            }
        }
    }

    // The camera traces the physical photon that arrives at it, so the ray
    // momentum must be past-directed: the physical energy measured by the
    // camera observer, signature[0] * <u, p>, is negative.
    #[test]
    fn test_camera_ray_is_past_directed_for_plus_minus_minus_minus_signature() {
        let position = cartesian_to_spherical(&Point::new_cartesian(0.0, 10.0, 0.0, 0.0));
        let geometry = Schwarzschild::new(0.0, 0.0);
        let velocity = FourVector::new(1.0, 0.0, 0.0, 0.0, position);
        let camera = Camera::new(position, velocity, PI, 11, 11, 0.0, 0.0, 0.0, &geometry).unwrap();

        let ray = camera.get_ray_for(5, 5);
        let orientation = geometry.signature()[0]
            * geometry.inner_product(&ray.position, &camera.velocity, &ray.momentum);
        assert!(orientation < 0.0);
    }

    #[test]
    fn test_camera_ray_is_past_directed_for_minus_plus_plus_plus_signature() {
        let geometry = Kerr::new(0.0, 0.0, 0.0);
        let position = KerrChart::point_from_cartesian(
            geometry.kerr_schild_chart(),
            &Point::new_cartesian(0.0, 10.0, 0.0, 0.0),
        );
        let velocity = FourVector::new(1.0, 0.0, 0.0, 0.0, position);
        let camera = Camera::new(position, velocity, PI, 11, 11, 0.0, 0.0, 0.0, &geometry).unwrap();

        let ray = camera.get_ray_for(5, 5);
        let orientation = geometry.signature()[0]
            * geometry.inner_product(&ray.position, &camera.velocity, &ray.momentum);
        assert!(orientation < 0.0);
    }

    /// Handedness of the geometry's spatial tetrad, measured in the Cartesian view. The point
    /// must be away from places where the view degenerates, so the measurement is meaningful.
    fn measured_handedness<G: crate::geometry::geometry::Geometry>(
        geometry: &G,
        position: &Point<G::Chart>,
    ) -> f64 {
        let tetrad = crate::geometry::geometry::Geometry::get_tetrad_at(geometry, position);
        let x = super::spatial_basis_vector_cartesian(position, &tetrad.x);
        let y = super::spatial_basis_vector_cartesian(position, &tetrad.y);
        let z = super::spatial_basis_vector_cartesian(position, &tetrad.z);
        let triple = x.dot(&y.cross(&z));
        assert!(
            triple.is_finite() && triple.abs() > 1e-6,
            "degenerate tetrad at {position:?}: triple product {triple}"
        );
        triple.signum()
    }

    /// The camera falls back to `tetrad_handedness_fallback` where it cannot measure the
    /// handedness. That is only correct if the fallback equals the handedness measured
    /// everywhere else; otherwise the image would be mirrored at those points.
    #[test]
    fn handedness_fallback_matches_the_measured_tetrad_handedness() {
        use crate::geometry::atlases::spherical::SphericalChart;
        use crate::geometry::coordinates::chart::Chart;
        use crate::geometry::coordinates::spherical::RotatedSpherical;
        use crate::geometry::spacetimes::kerr_bl::KerrBL;

        let spherical_points = [(12.0, 1.1, 0.4), (7.0, 2.5, -2.0), (30.0, 0.3, 3.0)];

        let flat = EuclideanSpace::new();
        for (x, y, z) in [(1.0, 2.0, 3.0), (-4.0, 0.5, -1.0)] {
            let p = Point::new_cartesian(0.0, x, y, z);
            assert_eq!(
                measured_handedness(&flat, &p),
                p.chart.tetrad_handedness_fallback()
            );
        }

        let flat_spherical = EuclideanSpaceSpherical::new();
        let schwarzschild = Schwarzschild::new(1.0, 1e-4);
        for rotation in [0.0, 90.0, 180.0, 270.0] {
            let chart = SphericalChart::Rotated(RotatedSpherical { rotation });
            for (r, theta, phi) in spherical_points {
                let p = Point::new(0.0, r, theta, phi, chart);
                let expected = chart.tetrad_handedness_fallback();
                assert_eq!(
                    measured_handedness(&flat_spherical, &p),
                    expected,
                    "flat, {p:?}"
                );
                assert_eq!(
                    measured_handedness(&schwarzschild, &p),
                    expected,
                    "Schwarzschild, {p:?}"
                );
            }
        }

        let kerr = Kerr::new(1.0, 0.6, 1e-4);
        for (x, y, z) in [(8.0, 3.0, 2.0), (-5.0, 6.0, -4.0)] {
            let p = Point::new(0.0, x, y, z, kerr.kerr_schild_chart());
            assert_eq!(
                measured_handedness(&kerr, &p),
                p.chart.tetrad_handedness_fallback(),
                "Kerr, {p:?}"
            );
        }

        let kerr_bl = KerrBL::new(1.0, 0.6, 1e-4);
        for (r, theta, phi) in spherical_points {
            let p = Point::new(0.0, r, theta, phi, kerr_bl.boyer_lindquist_chart());
            assert_eq!(
                measured_handedness(&kerr_bl, &p),
                p.chart.tetrad_handedness_fallback(),
                "KerrBL, {p:?}"
            );
        }

        use crate::geometry::atlases::stereographic::StereographicChart::{
            WithNorthPole, WithSouthPole,
        };
        let hypersphere = crate::geometry::spacetimes::hypersphere::HyperSphere { radius: 2.0 };
        // The origin of the south chart, the south pole, is at infinity in the Cartesian view.
        for (chart, (x, y, z)) in [
            (WithNorthPole, (0.0, 0.0, 0.0)),
            (WithNorthPole, (0.3, -1.2, 0.8)),
            (WithSouthPole, (0.3, -1.2, 0.8)),
            (WithSouthPole, (-1.5, 0.4, 1.1)),
        ] {
            let p = Point::new(0.0, x, y, z, chart);
            assert_eq!(
                measured_handedness(&hypersphere, &p),
                chart.tetrad_handedness_fallback(),
                "HyperSphere, {p:?}"
            );
        }
    }

    /// A camera moving at v along +x sees the special-relativistic sky in both flat-space charts:
    /// a source at rest, at the angle with cosine c to the motion in the camera's frame, has the
    /// frequency ratio 1/(γ(1 - v c)) and the aberrated direction (c - v)/(1 - v c) at rest.
    #[test]
    fn moving_camera_matches_special_relativity_in_flat_space() {
        fn check<G: Geometry>(geometry: &G, position: Point<G::Chart>, x: [f64; 3], v: f64)
        where
            G::Chart: CartesianConvertible,
        {
            let gamma = (1.0 - v * v).sqrt().recip();
            let vector = |t: f64, s: f64| {
                FourVector::new(t, s * x[0], s * x[1], s * x[2], position)
            };
            let velocity = vector(gamma, gamma * v);
            let x_axis = vector(gamma * v, gamma);
            let camera =
                Camera::new(position, velocity, PI, 101, 101, 0.0, 0.0, 0.0, geometry).unwrap();
            assert_abs_diff_eq!(camera.tetrad.t.vector, velocity.vector, epsilon = 1e-12);
            let rest = vector(1.0, 0.0);
            for (row, column) in (0..101)
                .step_by(25)
                .flat_map(|row| (0..101).step_by(10).map(move |column| (row, column)))
            {
                let p = camera.get_ray_for(row, column).momentum;
                // p + u is the unit direction to the source in the camera's frame.
                let cos_camera = -geometry.inner_product(&position, &(p + velocity), &x_axis);
                let ratio = geometry.inner_product(&position, &velocity, &p)
                    / geometry.inner_product(&position, &rest, &p);
                let expected_ratio = (gamma * (1.0 - v * cos_camera)).recip();
                assert_abs_diff_eq!(ratio, expected_ratio, epsilon = 1e-12);
                let cos_rest = p.to_cartesian().get_spatial_vector().normalize()[0];
                let expected_cos = (cos_camera - v) / (1.0 - v * cos_camera);
                assert_abs_diff_eq!(cos_rest, expected_cos, epsilon = 1e-12);
            }
        }

        let (r, theta, phi) = (10.0, 1.1_f64, 0.7_f64);
        let spherical = Point::new_spherical(0.0, r, theta, phi);
        // The unit vector along x in the coordinate basis of the spherical chart.
        let x = [
            theta.sin() * phi.cos(),
            theta.cos() * phi.cos() / r,
            -phi.sin() / (r * theta.sin()),
        ];
        for v in [-0.6, 0.6, 0.95] {
            check(&EuclideanSpaceSpherical::new(), spherical, x, v);
            let cartesian = spherical_to_cartesian(&spherical);
            check(&EuclideanSpace::new(), cartesian, [1.0, 0.0, 0.0], v);
        }
    }
}
