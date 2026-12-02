use crate::rendering::light::color::{Color, ToneMappingMethod};
use clap::{Args, Parser, Subcommand};

/// Default integrator error tolerance.
///
/// Near the photon orbit a ray's deviation grows several hundredfold per loop
/// around the hole, so a loose tolerance, not the ray's initial direction,
/// decides how many loops it makes and where it crosses the disc. At the old
/// default of 1e-5 that painted false nested arcs into photon-ring close-ups.
/// One such ray converges to 3.03 loops from 1e-8 on, but makes 2.08 loops at
/// 1e-5 and 1.33 at 1e-4 (see `photon_ring_ray_converges_at_default_epsilon`).
/// On the README hero scene (KerrBL, 640x360, no stars) against a 1e-11
/// reference, 1e-5 leaves 9.6% of lit pixels more than 50% off and 1e-9 leaves
/// 0.08%, at the same render time (17 s vs 15 s); 1e-11 takes 3.6x as long.
pub const DEFAULT_EPSILON: f64 = 1e-9;

#[derive(Debug, Args, Clone)]
pub struct GlobalOpts {
    #[arg(long, default_value = "500")]
    pub width: i64,
    #[arg(long, default_value = "500")]
    pub height: i64,
    #[arg(long, default_value = "0.01")]
    pub step_size: f64,
    // Needs enough headroom over max_radius for the H_MAX-capped adaptive
    // integrator to actually reach the celestial sphere for background rays;
    // see the H_MAX doc comment in rendering/runge_kutta.rs.
    #[arg(long, default_value = "20000")]
    pub max_steps: usize,
    #[arg(long, default_value = "15000")]
    pub max_radius: f64,
    /// Integrator error tolerance per step. See DEFAULT_EPSILON for why it is this tight.
    #[arg(long, default_value_t = DEFAULT_EPSILON)]
    pub epsilon: f64,
    /// After rendering, re-trace this many pixels, spread evenly over the
    /// rendered section, at a 100x tighter tolerance and report how many leave
    /// in a different direction or stop for a different reason. The result is
    /// logged and written to the `<filename>.render.toml` report. 0 disables.
    #[arg(long, default_value = "0")]
    pub verify_accuracy: usize,
    #[arg(long, value_delimiter = ',', default_value = "18.0,0.0,0.8")]
    pub camera_position: Vec<f64>,
    /// Camera pre-roll (radians): rotates the image-plane axes about the
    /// initial view axis, applied before --theta. Rotations are relative to
    /// the geometry's own tetrad, whose default facing differs per geometry
    /// (Euclidean: toward the origin; Schwarzschild/Kerr/KerrBL: away from
    /// the hole or along the spin axis), so angle values are not transferable
    /// between geometries.
    #[arg(long, default_value = "0.0")]
    pub phi: f64,
    /// Camera tilt (radians): rotates the view axis toward the (pre-rolled)
    /// horizontal image axis. E.g. Schwarzschild needs --theta ~ pi to face
    /// the black hole from a radial position.
    #[arg(long, default_value = "0.0")]
    pub theta: f64,
    /// Camera roll (radians) about the final view axis, applied after
    /// --theta.
    #[arg(long, default_value = "0.0")]
    pub psi: f64,
    /// Vertical field of view (degrees), edge to edge. The image maps
    /// directions stereographically (the angle from the view axis is
    /// 2 atan of the distance from the image centre), so straight lines
    /// bend towards the edges, less the narrower the view.
    #[arg(long, default_value = "90.0")]
    pub fov: f64,
    #[arg(long, default_value = "reinhard")]
    pub tone_mapping: ToneMappingMethod,
    /// Linear exposure multiplier applied to scene radiance before tone
    /// mapping (must be > 0). PNG output only: the HDR path stores raw
    /// radiance, and GlobalLinear auto-normalizes, so both ignore it.
    #[arg(long, default_value = "1.0")]
    pub exposure: f64,
    /// Render the adaptive-sampling selection mask instead of supersampling.
    #[arg(long)]
    pub show_sampling_mask: bool,
    /// Sampling-mask color as comma-separated 8-bit sRGB values.
    #[arg(long, default_value = "255,0,255", value_name = "R,G,B")]
    pub sampling_mask_color: Color,
    /// Gather catalogue stars against a curved, arc-following tube boundary
    /// instead of the flat-quad corners, which fills gaps in the lensed star
    /// ring. Experimental; costs more near the critical curve.
    #[arg(long)]
    pub curved_star_membership: bool,
}

#[derive(Parser)]
#[command(author, version, about, long_about = None)]
pub struct App {
    #[clap(flatten)]
    pub global_opts: GlobalOpts,
    #[arg(short, long)]
    pub config_file: Option<String>,
    #[command(subcommand)]
    pub action: Action,
}

#[derive(Subcommand, Debug, Clone)]
pub enum Action {
    Render {
        #[arg(long, default_value = "render.png")]
        filename: String,
        #[arg(long)]
        from_row: Option<u32>,
        #[arg(long)]
        from_col: Option<u32>,
        #[arg(long)]
        to_row: Option<u32>,
        #[arg(long)]
        to_col: Option<u32>,
    },
    RenderRay {
        #[arg(short, long)]
        row: i64,
        #[arg(short, long)]
        col: i64,
        #[arg(long, default_value = "rendered-ray.csv")]
        filename: String,
    },
    RenderRayAt {
        #[arg(short, long, value_delimiter = ',')]
        position: Vec<f64>,
        #[arg(short, long, value_delimiter = ',')]
        direction: Vec<f64>,
        #[arg(long, default_value = "rendered-ray-at.csv")]
        filename: String,
    },
    Blackbody {
        #[arg(short, long)]
        temperature: f64,
        #[arg(short, long, default_value = "1.0")]
        redshift: f64,
    },
    BlackbodySpectrum {
        #[arg(long, default_value = "1000.0")]
        min_temperature: f64,
        #[arg(long, default_value = "10000.0")]
        max_temperature: f64,
        #[arg(long, default_value = "0.5")]
        min_redshift: f64,
        #[arg(long, default_value = "2.0")]
        max_redshift: f64,
        #[arg(long, default_value = "1000")]
        width: u32,
        #[arg(long, default_value = "1000")]
        height: u32,
        #[arg(short, long, default_value = "blackbody_spectrum.png")]
        filename: String,
    },
}

#[cfg(test)]
mod tests {
    use super::App;
    use crate::rendering::light::color::Color;
    use clap::Parser;

    #[test]
    fn parses_sampling_mask_options() {
        let app = App::try_parse_from([
            "gr_raytracer",
            "--show-sampling-mask",
            "--sampling-mask-color",
            "12,34,56",
            "--config-file",
            "scene.toml",
            "render",
        ])
        .unwrap();

        assert!(app.global_opts.show_sampling_mask);
        assert_eq!(
            app.global_opts.sampling_mask_color,
            Color::new(12, 34, 56, 255)
        );
    }
}
