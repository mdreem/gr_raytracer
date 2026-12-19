//! Exact capture classification of photons in Kerr (and Schwarzschild).
//!
//! In Mino time the radial motion of a photon decouples from θ:
//! (dr/dσ)² = R(r) with R(r) = (E(r² + a²) − a L_z)² − Δ (Q + (L_z − aE)²) and
//! Δ = r² − r_s r + a². Divided by E² that is the monic quartic
//! r⁴ + (a² − λ² − η) r² + r_s (η + (λ − a)²) r − a² η in λ = L_z/E, η = Q/E².
//! The photon turns around at the simple roots of R and nowhere else, so
//! whether it ends at the horizon or at infinity follows from where those
//! roots lie relative to its start, without integrating anything. That makes
//! it an exact reference for the integrator's shadow (see `Geometry::analytic_capture`).

use crate::geometry::atlases::kerr::{KerrChart, jacobian_bl_to_cartesian};
use crate::geometry::coordinates::kerr_schild::KerrSchildData;
use crate::geometry::four_vector::FourVector;
use crate::geometry::spacetimes::kerr::metric as metric_ks;
use crate::geometry::spacetimes::kerr_bl::metric_bl;
use nalgebra::Matrix4;

/// Eigenvalues with an imaginary part below this (relative to `r_s + |r|`)
/// count as real roots of R.
const REAL_ROOT_TOLERANCE: f64 = 1e-7;

/// Two roots of R closer than this (relative to `r_s + |r|`) are treated as a
/// double root: the photon sits on (or within ~1e-12 of) a spherical photon
/// orbit, where the roots are too ill-conditioned to decide which way it goes.
const DOUBLE_ROOT_TOLERANCE: f64 = 1e-6;

/// Below this |E| (relative to the momentum's size) λ and η are meaningless.
const MIN_ENERGY: f64 = 1e-12;

/// Outer horizon radius r_+ = M + √(M² − a²), or None for |a| > M.
pub fn outer_horizon(r_s: f64, a: f64) -> Option<f64> {
    let m = 0.5 * r_s;
    if a.abs() > m {
        return None;
    }
    // Guard against FP rounding at extremal Kerr (a == M).
    Some(m + (m * m - a * a).max(0.0).sqrt())
}

/// The radial potential R(r) / E² in terms of λ = L_z/E and η = Q/E².
pub fn radial_potential(r: f64, r_s: f64, a: f64, lambda: f64, eta: f64) -> f64 {
    let p = r * r + a * a - a * lambda;
    p * p - (r * r - r_s * r + a * a) * (eta + (lambda - a).powi(2))
}

/// Real roots of R(r) / E², ascending. Each comes with a flag that is set
/// when another root (real or complex) lies within DOUBLE_ROOT_TOLERANCE.
fn radial_roots(r_s: f64, a: f64, lambda: f64, eta: f64) -> Vec<(f64, bool)> {
    let c2 = a * a - lambda * lambda - eta;
    let c1 = r_s * (eta + (lambda - a).powi(2));
    let c0 = -a * a * eta;
    // Companion matrix of r⁴ + c2 r² + c1 r + c0.
    #[rustfmt::skip]
    let companion = Matrix4::new(
        0.0, 0.0, 0.0, -c0,
        1.0, 0.0, 0.0, -c1,
        0.0, 1.0, 0.0, -c2,
        0.0, 0.0, 1.0, 0.0,
    );
    let eigenvalues = companion.complex_eigenvalues();
    let scale = |r: f64| r_s.max(f64::MIN_POSITIVE) + r.abs();
    let polynomial = |r: f64| ((r * r + c2) * r + c1) * r + c0;
    let derivative = |r: f64| (4.0 * r * r + 2.0 * c2) * r + c1;

    let mut roots: Vec<(f64, bool)> = eigenvalues
        .iter()
        .enumerate()
        .filter(|(_, z)| z.im.abs() < REAL_ROOT_TOLERANCE * scale(z.re))
        .map(|(i, z)| {
            // Polish with a few Newton steps; skipped where R' vanishes.
            let mut r = z.re;
            for _ in 0..3 {
                let d = derivative(r);
                if d == 0.0 {
                    break;
                }
                let next = r - polynomial(r) / d;
                if !next.is_finite() || (next - z.re).abs() > DOUBLE_ROOT_TOLERANCE * scale(r) {
                    break;
                }
                r = next;
            }
            let double = eigenvalues
                .iter()
                .enumerate()
                .any(|(j, w)| j != i && (w - z).norm() < DOUBLE_ROOT_TOLERANCE * scale(z.re));
            (r, double)
        })
        .collect();
    roots.sort_by(|p, q| p.0.total_cmp(&q.0));
    roots
}

/// Whether a photon at Boyer-Lindquist radius `r` with λ = L_z/E and η = Q/E²,
/// moving outward (`outgoing`) or inward in r, ends at the outer horizon
/// (`Some(true)`) or at infinity (`Some(false)`). `None` where that is not
/// decided: no horizon (|a| > M), a photon on or within ~1e-12 of a spherical
/// photon orbit, one bound between two turning points, or a start in a
/// forbidden region (R(r) < 0, inconsistent input).
pub fn photon_captured(
    r_s: f64,
    a: f64,
    lambda: f64,
    eta: f64,
    r: f64,
    outgoing: bool,
) -> Option<bool> {
    let r_plus = outer_horizon(r_s, a)?;
    if !(lambda.is_finite() && eta.is_finite() && r.is_finite()) {
        return None;
    }
    if r <= r_plus {
        return Some(true);
    }
    // R is ~r⁴ for large r, so compare against that scale.
    let magnitude = (r * r + lambda * lambda + eta.abs()).powi(2);
    if radial_potential(r, r_s, a, lambda, eta) < -1e-9 * magnitude {
        return None;
    }
    let roots = radial_roots(r_s, a, lambda, eta);

    // Index of the first turning point and the direction after it.
    let (turn, captured_after_turn) = if outgoing {
        match roots.iter().position(|&(root, _)| root > r) {
            None => return Some(false),
            Some(i) => (i, true),
        }
    } else {
        match roots
            .iter()
            .rposition(|&(root, _)| root < r && root > r_plus)
        {
            None => return Some(true),
            Some(i) => (i, false),
        }
    };
    if roots[turn].1 {
        return None;
    }
    // After turning, the photon moves the other way until the next root or the end.
    let next = if captured_after_turn {
        turn.checked_sub(1).filter(|&i| roots[i].0 > r_plus)
    } else {
        Some(turn + 1).filter(|&i| i < roots.len())
    };
    match next {
        None => Some(captured_after_turn),
        // A second turning point: bound between them (or degenerate).
        Some(_) => None,
    }
}

/// What `photon_captured` needs to know about a photon.
#[derive(Clone, Copy, Debug, PartialEq)]
struct KerrInvariants {
    /// λ = L_z / E.
    lambda: f64,
    /// η = Q / E², with Q the Carter constant.
    eta: f64,
    /// The Boyer-Lindquist radius.
    r: f64,
    /// Whether r grows along the curve in the direction it is traced.
    outgoing: bool,
}

/// A photon's momentum components in either Kerr chart, from which its invariants follow.
struct LocalMomentum {
    r: f64,
    cos_theta: f64,
    energy: f64,
    l_z: f64,
    p_theta: f64,
    /// L_z / sin θ, kept separately because it stays finite on the axis.
    l_z_over_sin: f64,
    /// A quantity with the sign of dr/dσ.
    dr: f64,
}

/// λ, η, the BL radius and the sign of dr/dσ for a photon momentum in either
/// Kerr chart. The curve is classified in the direction it is traced; R is
/// even in (E, L_z), so a past-directed momentum (the renderer traces rays
/// backwards from the camera) gives the same λ and η as its reverse.
fn kerr_invariants(r_s: f64, a: f64, momentum: &FourVector<KerrChart>) -> Option<KerrInvariants> {
    let at = &momentum.at;
    let local = match at.chart {
        KerrChart::BoyerLindquist(_) => {
            let (r, theta) = (at[1], at[2]);
            let p = metric_bl(r_s, a, r, theta) * momentum.vector;
            // The BL chart is singular on the axis; the floor keeps this finite.
            let l_z_over_sin = p[3] / theta.sin().abs().max(1e-14);
            LocalMomentum {
                r,
                cos_theta: theta.cos(),
                energy: -p[0],
                l_z: p[3],
                p_theta: p[2],
                l_z_over_sin,
                dr: momentum[1],
            }
        }
        KerrChart::KerrSchild(_) => {
            let (x, y, z) = (at[1], at[2], at[3]);
            let r = KerrSchildData { a, r_s }.bl_radius(&at.vector);
            if r <= 0.0 {
                return None;
            }
            // x² + y² = (r² + a²) sin²θ: θ from both components, accurate
            // near the axis, where acos(z / r) rounds to 0.
            let cos_t = (z / r).clamp(-1.0, 1.0);
            let sin_t = ((x * x + y * y) / (r * r + a * a)).sqrt();
            let theta = sin_t.atan2(cos_t);
            let p = metric_ks(r_s, a, x, y, z) * momentum.vector;
            // p_θ is the covariant momentum contracted with ∂x^μ_KS/∂θ_BL,
            // which stays regular on the axis (unlike the inverse Jacobian).
            let phi_ks = (r * y - a * x).atan2(r * x + a * y);
            let d_theta = jacobian_bl_to_cartesian(r_s, a, r, theta, phi_ks)
                .column(2)
                .into_owned();
            // dr from differentiating r⁴ − (ρ² − a²) r² − a² z² = 0; the
            // omitted factor 1 / (r √((ρ² − a²)² + 4a²z²)) is positive.
            let dr = r * r * (x * momentum[1] + y * momentum[2] + z * momentum[3])
                + a * a * z * momentum[3];
            // L_z = p_φ with ∂_φ = x ∂_y − y ∂_x. On the axis L_z vanishes
            // but L_z / sin θ does not: it is the momentum along ∂_φ / sin θ
            // = −(r sin φ + a cos φ) ∂_x + (r cos φ − a sin φ) ∂_y, which is
            // regular there, at the same φ as p_θ's.
            let (sin_p, cos_p) = phi_ks.sin_cos();
            let l_z_over_sin = -(r * sin_p + a * cos_p) * p[1] + (r * cos_p - a * sin_p) * p[2];
            LocalMomentum {
                r,
                cos_theta: cos_t,
                energy: -p[0],
                l_z: -y * p[1] + x * p[2],
                p_theta: p.dot(&d_theta),
                l_z_over_sin,
                dr,
            }
        }
    };
    let LocalMomentum {
        r,
        cos_theta,
        energy: e,
        l_z,
        p_theta,
        l_z_over_sin,
        dr,
    } = local;
    // Also rejects a NaN E.
    if e.abs().partial_cmp(&(MIN_ENERGY * momentum.vector.amax()))
        != Some(std::cmp::Ordering::Greater)
    {
        return None;
    }
    // Carter constant (photon form), Q = p_θ² + cos²θ (L_z² / sin²θ − a² E²).
    let q =
        p_theta * p_theta + cos_theta * cos_theta * (l_z_over_sin * l_z_over_sin - a * a * e * e);
    Some(KerrInvariants {
        lambda: l_z / e,
        eta: q / (e * e),
        r,
        outgoing: dr > 0.0,
    })
}

/// `photon_captured` for a photon momentum in either Kerr chart.
///
/// Supports both exterior rays (`r > r_+`) and past-directed rays launched
/// from inside or on the outer horizon (`r_- < r <= r_+`) in ingoing
/// Kerr–Schild coordinates.
pub fn kerr_capture(r_s: f64, a: f64, momentum: &FourVector<KerrChart>) -> Option<bool> {
    let r_plus = outer_horizon(r_s, a)?;
    // Special-case interior Kerr–Schild rays first so rays with E = 0
    // (which fail `MIN_ENERGY` in `kerr_invariants`) are still classified as
    // captured against the past horizon rather than returning None.
    if let KerrChart::KerrSchild(_) = momentum.at.chart {
        let (x, y, z) = (momentum.at[1], momentum.at[2], momentum.at[3]);
        let r = KerrSchildData { a, r_s }.bl_radius(&momentum.at.vector);
        if r <= r_plus {
            let m = 0.5 * r_s;
            let r_minus = (m - (m * m - a * a).max(0.0).sqrt()).max(0.0);
            if r <= r_minus {
                return Some(true);
            }
            let dr = r * r * (x * momentum[1] + y * momentum[2] + z * momentum[3])
                + a * a * z * momentum[3];
            if dr <= 0.0 {
                return Some(true);
            }
            let p = metric_ks(r_s, a, x, y, z) * momentum.vector;
            let p_t = p[0];
            let l_z = -y * p[1] + x * p[2];
            let omega_h = a / (r_plus * r_plus + a * a);
            // Must have χ·p_past > 0 to cross the future horizon outward AND
            // strictly positive future energy (p_t > 0) to escape past the
            // ergosphere. Use MIN_ENERGY to catch exact/rounded E = 0 rays on
            // the horizon itself before delegating to `kerr_invariants`.
            let eps_e = MIN_ENERGY * momentum.vector.amax();
            if p_t + omega_h * l_z <= eps_e || p_t <= eps_e {
                return Some(true);
            }
            let KerrInvariants { lambda, eta, .. } = kerr_invariants(r_s, a, momentum)?;
            let roots = radial_roots(r_s, a, lambda, eta);
            return match roots.iter().find(|&&(root, _)| root > r_plus) {
                None => Some(false),
                Some(&(_, true)) => None,
                Some(&(_, false)) => Some(true),
            };
        }
    }
    let KerrInvariants {
        lambda,
        eta,
        r,
        outgoing,
        ..
    } = kerr_invariants(r_s, a, momentum)?;
    photon_captured(r_s, a, lambda, eta, r, outgoing)
}

#[cfg(test)]
/// Bardeen's critical impact parameters (λ, η) of the spherical photon
/// orbit at radius `r` (Bardeen 1973; here with M = r_s / 2).
pub(crate) fn critical_parameters(r_s: f64, a: f64, r: f64) -> (f64, f64) {
    let m = 0.5 * r_s;
    let lambda = -(r.powi(3) - 3.0 * m * r * r + a * a * r + a * a * m) / (a * (r - m));
    let eta = r.powi(3) * (4.0 * a * a * m - r * (r - 3.0 * m).powi(2)) / (a * a * (r - m).powi(2));
    (lambda, eta)
}

#[cfg(test)]
/// Prograde and retrograde equatorial photon orbit radii.
pub(crate) fn photon_orbit_range(r_s: f64, a: f64) -> (f64, f64) {
    let m = 0.5 * r_s;
    let orbit = |sign: f64| 2.0 * m * (1.0 + (2.0 / 3.0 * (sign * (a / m).abs()).acos()).cos());
    (orbit(-1.0), orbit(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::atlases::Atlas;
    use crate::geometry::coordinates::boyer_lindquist::BoyerLindquistData;
    use crate::geometry::point::Point;

    #[test]
    fn bardeen_orbits_are_double_roots_of_the_radial_potential() {
        // Checks the formulas the other tests lean on: R and R' vanish on the orbit.
        let (r_s, a) = (1.0, 0.499);
        let (r_min, r_max) = photon_orbit_range(r_s, a);
        for k in 1..10 {
            let r = r_min + (r_max - r_min) * k as f64 / 10.0;
            let (lambda, eta) = critical_parameters(r_s, a, r);
            let h = 1e-6;
            let d = (radial_potential(r + h, r_s, a, lambda, eta)
                - radial_potential(r - h, r_s, a, lambda, eta))
                / (2.0 * h);
            assert!(
                radial_potential(r, r_s, a, lambda, eta).abs() < 1e-9,
                "R({r})"
            );
            assert!(d.abs() < 1e-6, "R'({r}) = {d}");
        }
    }

    #[test]
    fn rays_just_inside_the_critical_curve_are_captured() {
        // For a = 0.499 r_s (a/M = 0.998) and every spherical photon orbit,
        // move η by ±1e-6 relative to b² = η + λ² off the critical curve. A
        // ray from far away with the smaller η has no turning point and
        // falls in; with the larger one it turns just outside the orbit.
        let (r_s, a) = (1.0, 0.499);
        let (r_min, r_max) = photon_orbit_range(r_s, a);
        for k in 1..40 {
            let r_orbit = r_min + (r_max - r_min) * k as f64 / 40.0;
            let (lambda, eta) = critical_parameters(r_s, a, r_orbit);
            let shift = 1e-6 * (eta + lambda * lambda);
            for r0 in [20.0, 1e3, 1e5] {
                assert_eq!(
                    photon_captured(r_s, a, lambda, eta - shift, r0, false),
                    Some(true),
                    "r_orbit {r_orbit}, r0 {r0}"
                );
                assert_eq!(
                    photon_captured(r_s, a, lambda, eta + shift, r0, false),
                    Some(false),
                    "r_orbit {r_orbit}, r0 {r0}"
                );
                // Outgoing from far away, it escapes either way.
                assert_eq!(
                    photon_captured(r_s, a, lambda, eta - shift, r0, true),
                    Some(false)
                );
            }
            // Started between the horizon and the orbit, the outcome flips:
            // outgoing, the larger η turns inside the orbit and falls back.
            let r0 = 0.5 * (outer_horizon(r_s, a).unwrap() + r_orbit);
            if radial_potential(r0, r_s, a, lambda, eta + shift) > 0.0 {
                assert_eq!(
                    photon_captured(r_s, a, lambda, eta + shift, r0, true),
                    Some(true),
                    "r_orbit {r_orbit}"
                );
                assert_eq!(
                    photon_captured(r_s, a, lambda, eta - shift, r0, true),
                    Some(false),
                    "r_orbit {r_orbit}"
                );
            }
            // On the orbit itself the classifier declines.
            assert_eq!(photon_captured(r_s, a, lambda, eta, 1e3, false), None);
        }
    }

    #[test]
    fn schwarzschild_limit_matches_the_critical_impact_parameter() {
        // a = 0: captured iff b < 3√3 M from far away, whatever the split
        // of b² into λ² and η.
        let r_s = 2.0;
        let b_c = 1.5 * 3.0_f64.sqrt() * r_s;
        for split in [0.0, 0.3, 1.0] {
            for (b, captured) in [(b_c * (1.0 - 1e-6), true), (b_c * (1.0 + 1e-6), false)] {
                let lambda = (split * b * b).sqrt();
                let eta = b * b - lambda * lambda;
                assert_eq!(
                    photon_captured(r_s, 0.0, lambda, eta, 1e4, false),
                    Some(captured),
                    "b {b}, split {split}"
                );
            }
        }
        // Radial infall and a ray sent outward from inside the photon sphere.
        assert_eq!(photon_captured(r_s, 0.0, 0.0, 0.0, 50.0, false), Some(true));
        assert_eq!(photon_captured(r_s, 0.0, 0.0, 0.0, 2.5, true), Some(false));
        assert_eq!(
            photon_captured(r_s, 0.0, 0.0, 1.1 * b_c * b_c, 2.5, true),
            Some(true)
        );
    }

    #[test]
    fn no_horizon_no_answer() {
        assert_eq!(photon_captured(1.0, 0.7, 1.0, 5.0, 100.0, false), None);
        assert_eq!(outer_horizon(1.0, 0.7), None);
    }

    #[test]
    fn invariants_agree_between_the_kerr_charts() {
        // The same momentum in BL and in Kerr-Schild gives the same λ, η and
        // radial direction, and the same as computed from the BL definitions.
        let (r_s, a) = (1.0, 0.499);
        let bl = KerrChart::BoyerLindquist(BoyerLindquistData { a, r_s });
        let ks = KerrChart::KerrSchild(KerrSchildData { a, r_s });
        for (r, theta, phi, p) in [
            (17.0, 1.48, 0.3, [-1.0, 0.9, 0.004, -0.01]),
            (6.0, 2.2, -1.0, [-1.2, -0.7, 0.05, 0.02]),
            (40.0, 0.4, 2.0, [1.0, -0.95, 0.002, 0.003]),
            // Near the axis, where L_z / sin θ must not be lost.
            (20.0, 1e-4, 0.7, [-1.0, -0.9, 0.01, 30.0]),
        ] {
            let x = Point::new(0.0, r, theta, phi, bl);
            let g = metric_bl(r_s, a, r, theta);
            // Complete p^θ so the vector is null.
            let mut v = nalgebra::Vector4::from(p);
            let rest = v.dot(&(g * v)) - g[(2, 2)] * v[2] * v[2];
            v[2] = v[2].signum() * (-rest / g[(2, 2)]).sqrt();
            let momentum = FourVector::new(v[0], v[1], v[2], v[3], x);
            let in_ks = bl.transition_four_vector(&momentum, ks);

            let KerrInvariants {
                lambda: l1,
                eta: e1,
                r: r1,
                outgoing: o1,
            } = kerr_invariants(r_s, a, &momentum).unwrap();
            let KerrInvariants {
                lambda: l2,
                eta: e2,
                r: r2,
                outgoing: o2,
            } = kerr_invariants(r_s, a, &in_ks).unwrap();
            assert!((l1 - l2).abs() < 1e-8 * (1.0 + l1.abs()), "{l1} vs {l2}");
            assert!((e1 - e2).abs() < 1e-8 * (1.0 + e1.abs()), "{e1} vs {e2}");
            assert!((r1 - r2).abs() < 1e-9 * r1);
            assert_eq!(o1, o2);
            assert_eq!(o1, v[1] > 0.0);
            // η ≥ 0 for these rays and Θ(θ) = (p_θ / E)² ≥ 0 at the start.
            let theta_potential = e1 + a * a * theta.cos().powi(2)
                - l1 * l1 * theta.cos().powi(2) / theta.sin().powi(2);
            assert!(theta_potential >= -1e-9, "{theta_potential}");
            assert!(radial_potential(r, r_s, a, l1, e1) >= 0.0);
        }
    }

    #[test]
    fn carter_constant_is_continuous_onto_the_spin_axis() {
        // A fixed Kerr-Schild momentum with a sideways component, started on
        // the axis and ever closer to it: η must not jump. L_z vanishes on
        // the axis but L_z / sin θ does not, and acos(z / r) rounds θ to 0
        // within about 1e-8 of it.
        let (r_s, a) = (1.0, 0.499);
        let ks = KerrChart::KerrSchild(KerrSchildData { a, r_s });
        let eta_at = |offset: f64| {
            let (x, y, z) = (offset * 0.6, offset * 0.8, 20.0);
            let g = metric_ks(r_s, a, x, y, z);
            // Complete p^t so the vector is null: g_tt t² + 2 g_ti v^i t + g_ij v^i v^j = 0.
            let v = nalgebra::Vector4::new(0.0, 0.3, -0.2, -0.9);
            let b = (0..4).map(|i| g[(0, i)] * v[i]).sum::<f64>();
            let c = v.dot(&(g * v));
            let t = (-b - (b * b - g[(0, 0)] * c).sqrt()) / g[(0, 0)];
            let momentum = FourVector::new(t, v[1], v[2], v[3], Point::new(0.0, x, y, z, ks));
            kerr_invariants(r_s, a, &momentum).unwrap().eta
        };
        let on_axis = eta_at(0.0);
        assert!(on_axis > 0.0, "{on_axis}");
        for offset in [1e-12, 1e-9, 1e-7, 1e-6] {
            let eta = eta_at(offset);
            assert!(
                (eta - on_axis).abs() < 1e-6 * on_axis,
                "{offset}: {eta} vs {on_axis}"
            );
        }
        // Far enough out for the old formula too: η changes only smoothly.
        let off = eta_at(1e-3);
        assert!((off - on_axis).abs() < 1e-2 * on_axis, "{off} vs {on_axis}");
    }
}
