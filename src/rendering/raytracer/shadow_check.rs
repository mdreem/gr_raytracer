//! Exact check of a finished render's shadow: compare where each pixel's
//! primary ray ended (horizon or celestial sphere) with the geometry's exact
//! classification of the same camera ray (`Geometry::analytic_capture`).
//!
//! Unlike `check_accuracy` this is not self-convergence on a sample: the
//! reference is exact and covers every pixel, and it costs one small
//! eigenvalue problem per pixel. Pixels next to the critical curve are left
//! out, since there the true outcome changes within the pixel: a pixel is
//! compared only when all of its 3x3 neighbours have the same exact class.
//! The rays one pixel beyond the section are classified too, so that a pixel
//! on its border is left out when the critical curve leaves the section
//! through it.
//! It checks the geodesics only, not what they cross on the way (disc,
//! catalogue stars).

use super::Raytracer;
use crate::geometry::geometry::Geometry;
use crate::rendering::integration::integrator::StopReason;
use log::{info, warn};
use rayon::prelude::*;
use serde::Serialize;

/// How many disagreeing pixels the report lists.
const MAX_LISTED: usize = 10;

#[derive(Debug, Clone, Serialize)]
pub struct ShadowCheckReport {
    /// Pixels whose primary ray the geometry classifies exactly.
    pub classified: usize,
    /// Classified pixels whose 3x3 neighbourhood has the same exact class.
    pub compared: usize,
    /// Compared pixels inside the exact shadow.
    pub inside_shadow: usize,
    /// Compared pixels whose rendered ray ends differently.
    pub disagreements: usize,
    pub disagreement_fraction: f64,
    /// Disagreements that escape although the exact ray falls in.
    pub escaped_inside_shadow: usize,
    /// Disagreements that do not escape although the exact ray does. Includes
    /// rays stopped as NaN, closed orbit or out of steps: the image shows
    /// those as shadow too.
    pub captured_outside_shadow: usize,
    /// Pixels (Chebyshev distance) from the deepest disagreement to the
    /// nearest pixel left out of the comparison, i.e. how far from the
    /// critical curve the render goes wrong.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_depth_px: Option<usize>,
    /// Up to MAX_LISTED disagreeing pixels as [row, col], deepest first.
    pub worst_pixels: Vec<[i64; 2]>,
}

/// Distance in `distance_to_seeds` from a pixel with no seed in the section.
const FAR: u32 = u32::MAX / 2;

/// Chebyshev distance from each pixel to the nearest pixel with `seed` set
/// (0 on seeds, FAR or more if there are none), by the two-pass chamfer
/// transform. u32 keeps it at 4 bytes a pixel: 130 MB at 7680x4320.
fn distance_to_seeds(seed: &[bool], width: usize, height: usize) -> Vec<u32> {
    let mut d: Vec<u32> = seed.iter().map(|&s| if s { 0 } else { FAR }).collect();
    for row in 0..height {
        for col in 0..width {
            let i = row * width + col;
            for (dr, dc) in [(-1, -1), (-1, 0), (-1, 1), (0, -1)] {
                if let Some(j) = neighbour(row, col, dr, dc, width, height) {
                    d[i] = d[i].min(d[j] + 1);
                }
            }
        }
    }
    for row in (0..height).rev() {
        for col in (0..width).rev() {
            let i = row * width + col;
            for (dr, dc) in [(1, 1), (1, 0), (1, -1), (0, 1)] {
                if let Some(j) = neighbour(row, col, dr, dc, width, height) {
                    d[i] = d[i].min(d[j] + 1);
                }
            }
        }
    }
    d
}

fn neighbour(
    row: usize,
    col: usize,
    dr: isize,
    dc: isize,
    width: usize,
    height: usize,
) -> Option<usize> {
    let r = row.checked_add_signed(dr).filter(|&r| r < height)?;
    let c = col.checked_add_signed(dc).filter(|&c| c < width)?;
    Some(r * width + c)
}

/// Compare the exact class of each pixel (`Some(true)` = captured) with the
/// rendered one (`true` = did not escape). `rendered_captured` is row-major
/// over a `width` x `height` section starting at `(from_row, from_col)`;
/// `exact` over the section and a one-pixel border around it,
/// `(width + 2) x (height + 2)`, so every pixel of the section has all its
/// neighbours.
fn compare(
    exact: &[Option<bool>],
    rendered_captured: &[bool],
    width: usize,
    height: usize,
    from_row: u32,
    from_col: u32,
) -> ShadowCheckReport {
    let class = |row: usize, col: usize| exact[row * (width + 2) + col];
    // The exact class of each pixel of the section; the border only decides
    // which of them are compared.
    let inner: Vec<Option<bool>> = (0..width * height)
        .map(|i| class(i / width + 1, i % width + 1))
        .collect();
    let compared: Vec<bool> = (0..inner.len())
        .map(|i| {
            let (row, col) = (i / width + 1, i % width + 1);
            inner[i].is_some()
                && (0..3).all(|r| (0..3).all(|c| class(row + r - 1, col + c - 1) == inner[i]))
        })
        .collect();
    let exact = &inner;
    let left_out: Vec<bool> = compared.iter().map(|c| !c).collect();
    let depth = distance_to_seeds(&left_out, width, height);

    let mut disagreeing: Vec<(u32, usize)> = Vec::new();
    let (mut escaped_inside_shadow, mut captured_outside_shadow) = (0, 0);
    for i in (0..exact.len()).filter(|&i| compared[i]) {
        let captured = exact[i] == Some(true);
        if captured != rendered_captured[i] {
            if captured {
                escaped_inside_shadow += 1;
            } else {
                captured_outside_shadow += 1;
            }
            disagreeing.push((depth[i], i));
        }
    }
    // Deepest first; FAR (no critical curve in the section) is deepest of all.
    disagreeing.sort_by_key(|&(d, i)| (std::cmp::Reverse(d), i));

    let compared_count = compared.iter().filter(|&&c| c).count();
    ShadowCheckReport {
        classified: exact.iter().filter(|e| e.is_some()).count(),
        compared: compared_count,
        inside_shadow: (0..exact.len())
            .filter(|&i| compared[i] && exact[i] == Some(true))
            .count(),
        disagreements: disagreeing.len(),
        disagreement_fraction: if compared_count == 0 {
            0.0
        } else {
            disagreeing.len() as f64 / compared_count as f64
        },
        escaped_inside_shadow,
        captured_outside_shadow,
        max_depth_px: disagreeing
            .first()
            .and_then(|&(d, _)| (d < FAR).then_some(d as usize)),
        worst_pixels: disagreeing
            .iter()
            .take(MAX_LISTED)
            .map(|&(_, i)| {
                [
                    from_row as i64 + (i / width) as i64,
                    from_col as i64 + (i % width) as i64,
                ]
            })
            .collect(),
    }
}

impl<G: Geometry> Raytracer<'_, G> {
    /// Classify every pixel's camera ray exactly and compare with
    /// `stop_reasons` (row-major over the section, from `render_section`).
    /// Returns None, after logging why, if the geometry classifies none of
    /// them (no exact solution, or no horizon). Warns on any disagreement.
    pub fn check_shadow(
        &self,
        from_row: u32,
        from_col: u32,
        to_row: u32,
        to_col: u32,
        stop_reasons: &[Option<StopReason>],
    ) -> Option<ShadowCheckReport> {
        let width = (to_col - from_col) as usize;
        let height = (to_row - from_row) as usize;
        let classify = |row: i64, col: i64| {
            let ray = self.scene.camera.get_ray_for(row, col);
            self.scene
                .geometry
                .analytic_capture(&ray.position, &ray.momentum)
        };
        // Most geometries have no exact classification at all: find out from
        // the corners and the centre before classifying every pixel.
        let (top, left) = (from_row as i64, from_col as i64);
        let (bottom, right) = (to_row as i64 - 1, to_col as i64 - 1);
        let probes = [
            (top, left),
            (top, right),
            (bottom, left),
            (bottom, right),
            ((top + bottom) / 2, (left + right) / 2),
        ];
        if probes
            .iter()
            .all(|&(row, col)| classify(row, col).is_none())
        {
            info!("Shadow check skipped: no exact capture classification for this geometry");
            return None;
        }
        // The section and a one-pixel border around it (see `compare`).
        let exact: Vec<Option<bool>> = (0..(width + 2) * (height + 2))
            .into_par_iter()
            .map(|i| {
                let row = from_row as i64 - 1 + (i / (width + 2)) as i64;
                let col = from_col as i64 - 1 + (i % (width + 2)) as i64;
                classify(row, col)
            })
            .collect();
        let rendered_captured: Vec<bool> = stop_reasons
            .iter()
            .map(|&s| s != Some(StopReason::CelestialSphereReached))
            .collect();
        let report = compare(
            &exact,
            &rendered_captured,
            width,
            height,
            from_row,
            from_col,
        );

        let summary = format!(
            "Shadow check: {} of {} pixels compared with the exact shadow ({} inside it), \
             {} disagree ({} escape inside the shadow, {} do not escape outside it)",
            report.compared,
            width * height,
            report.inside_shadow,
            report.disagreements,
            report.escaped_inside_shadow,
            report.captured_outside_shadow,
        );
        if report.disagreements > 0 {
            warn!(
                "{summary}; up to {} px from the critical curve, e.g. [row, col] {:?}; \
                 lower --epsilon",
                report
                    .max_depth_px
                    .map_or("an unknown number of".to_string(), |d| d.to_string()),
                report.worst_pixels,
            );
        } else {
            info!("{summary}");
        }
        Some(report)
    }
}

#[cfg(test)]
mod tests {
    use super::{FAR, compare, distance_to_seeds};

    /// The exact classes over a section and its border from a function of
    /// (row, col) in section coordinates, the border at -1 and width/height.
    fn with_border(
        width: usize,
        height: usize,
        class: impl Fn(i64, i64) -> Option<bool>,
    ) -> Vec<Option<bool>> {
        (0..(width + 2) * (height + 2))
            .map(|i| class((i / (width + 2)) as i64 - 1, (i % (width + 2)) as i64 - 1))
            .collect()
    }

    #[test]
    fn distance_is_chebyshev() {
        let mut seed = vec![false; 25];
        seed[0] = true;
        let d = distance_to_seeds(&seed, 5, 5);
        assert_eq!(d[0], 0);
        assert_eq!(d[6], 1);
        assert_eq!(d[24], 4);
        assert_eq!(d[4], 4);
        assert!(
            distance_to_seeds(&[false; 4], 2, 2)
                .iter()
                .all(|&d| d >= FAR)
        );
    }

    #[test]
    fn compare_skips_the_critical_curve_and_counts_the_rest() {
        // A 6x8 section, captured in columns 0..4, escaping in 4..8.
        let (width, height) = (8, 6);
        let exact = with_border(width, height, |_, col| Some(col < 4));
        let mut rendered: Vec<bool> = (0..width * height).map(|i| i % width < 4).collect();
        // Wrong right at the edge (columns 3 and 4): left out, not counted.
        rendered[2 * width + 3] = false;
        rendered[2 * width + 4] = true;
        let report = compare(&exact, &rendered, width, height, 0, 0);
        assert_eq!(report.classified, 48);
        assert_eq!(report.compared, 36);
        assert_eq!(report.inside_shadow, 18);
        assert_eq!(report.disagreements, 0);

        // Escapes two pixels inside the shadow and falls in one outside it.
        rendered[3 * width + 1] = false;
        rendered[4 * width + 6] = true;
        let report = compare(&exact, &rendered, width, height, 100, 200);
        assert_eq!(report.disagreements, 2);
        assert_eq!(report.escaped_inside_shadow, 1);
        assert_eq!(report.captured_outside_shadow, 1);
        assert_eq!(report.max_depth_px, Some(2));
        assert_eq!(report.worst_pixels, vec![[103, 201], [104, 206]]);

        // Unclassified pixels are left out like the curve.
        let mut exact = exact;
        exact[(3 + 1) * (width + 2) + 1 + 1] = None;
        let report = compare(&exact, &rendered, width, height, 0, 0);
        assert_eq!(report.classified, 47);
        assert_eq!(report.disagreements, 1);
    }

    #[test]
    fn compare_leaves_out_border_pixels_the_curve_passes_through() {
        // The critical curve runs just outside the section's top row: the
        // border row above is captured, the section escapes. The top row must
        // be left out even though its rendered rays fall in, and the rows
        // below compared as usual.
        let (width, height) = (5, 4);
        let exact = with_border(width, height, |row, _| Some(row < 0));
        let mut rendered = vec![false; width * height];
        for r in rendered.iter_mut().take(width) {
            *r = true;
        }
        let report = compare(&exact, &rendered, width, height, 0, 0);
        assert_eq!(report.compared, 15);
        assert_eq!(report.disagreements, 0);
        // Without the border's evidence the top row would have been compared.
        let flat = with_border(width, height, |_, _| Some(false));
        assert_eq!(
            compare(&flat, &rendered, width, height, 0, 0).disagreements,
            5
        );
    }
}
