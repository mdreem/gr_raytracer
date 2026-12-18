# Rendering, Accuracy, and Star Catalogue

## Accuracy and verification

`--epsilon` supplies both the absolute and relative component tolerances for the integrator's scaled RMS error and defaults to `1e-11`. This replaces the previous unscaled absolute norm; the old `1e-9` value is not an equivalent relative tolerance. In flat space and the weak black-hole far field, independently checked larger ODE steps produce short Hermite interpolation segments for object intersections. `--max-steps` counts accepted ODE steps, not these output segments.

Near the photon orbit a ray's deviation grows several hundredfold per loop around the hole, so a looser tolerance changes how many loops a ray makes and where it crosses the disc. At `1e-5` (the old default), this painted false nested arcs into photon-ring close-ups.

### `--verify-accuracy`

To check a render, add `--verify-accuracy=1000`. After rendering, it re-traces 1000 pixels at a 100× tighter tolerance: half spread evenly, half on lit pixels. It reports how many rays end differently and how many lit pixels change brightness by more than 25%, logs a warning if either share is too high, and records the result in `<filename>.render.toml`. Lower `--epsilon` if it warns. Pixel-exact accuracy for extreme close-ups of the photon ring can need around `1e-11`.

### Exact shadow check

Every render also checks its shadow against the exact solution. For Kerr and Schwarzschild, whether a ray falls into the hole or escapes follows from the roots of its radial potential, without integrating anything. After rendering, each pixel's central ray is classified this way and compared with where the integrated ray ended. Pixels next to the edge of the shadow are left out, since there the answer changes within the pixel. The `.render.toml` report gets a `shadow_check` section with the number of disagreeing pixels and how far from the edge the worst one lies, and the render logs a warning if any disagree. The check needs a horizon, so it is skipped for naked singularities (`|a| > M`) and flat space, and it only covers where rays end, not where they cross the disc or which catalogue stars they gather.

## Adaptive supersampling

Adaptive supersampling is configured per scene. All fields are optional and use the defaults shown here:

```toml
[adaptive_sampling]
enabled = true
samples_per_axis = 4
luminance_contrast_threshold = 0.15
opacity_contrast_threshold = 0.1
# minimum_luminance is optional; omit it (the default) to derive the floor
# per frame from the 99th-percentile luminance, or set an explicit value.
object_hit_opacity_threshold = 0.5
exclude_background_contrast = true
```

`samples_per_axis = 4` traces a jittered 4×4 grid for each selected pixel. To inspect which pixels the adaptive pass selects, add `--show-sampling-mask`. The default mask color is magenta and can be changed with an 8-bit sRGB value such as `--sampling-mask-color=255,128,0`.

## Star catalogue (Gaia DR3 lensed point-source stars)

A scene can render the real Gaia DR3 catalogue as gravitationally lensed point-source stars through a `[star_catalog]` section. Fetch the Parquet first, writing it to the path the scene loads (`download.py` defaults to `data/gaia_dr3.parquet`, so pass `--output` to match):

```sh
uv run --group gaia scripts/gaia/download.py download --max-magnitude 12 --output data/gaia_mag12.parquet
```

```toml
[star_catalog]
path = "data/gaia_mag12.parquet"
flux_scale = 3.0                # linear multiplier on the summed star flux
# Optional, for the lensed ring:
curved_star_membership = false  # gather against arc-following tube boundaries
                                # instead of the flat corners; fills gaps in the
                                # lensed ring, costs more near the critical curve
magnification_cap = 50.0        # clamp the lensing magnification A/B to bound
                                # caustic fireflies on the ring (omit for no cap)
```

The celestial sphere can be rotated, so which patch of the catalogue sits behind the hole is independent of where the camera has to stand. Give the catalogue direction to move and where to put it (both are normalised, so any scale works):

```toml
[star_catalog.rotation]
from = [-0.3782, 0.0, -0.9257]  # a direction in the catalogue (ICRS = scene axes)
to = [1.0, 0.0, 0.0]            # where it should end up, e.g. the view axis
```

The shortest rotation carrying `from` onto `to` is applied to every star once at load, so nothing downstream needs to know about it. It leaves the roll about that axis free; set `--psi` if a particular orientation is wanted. An exactly antipodal pair is rejected, since it leaves the rotation axis undetermined.

A CLI flag complements the scene:
- `--curved-star-membership` forces curved membership on regardless of the config.

## Reproducibility metadata

Each render writes `<filename>.render.toml` next to the output image, recording the command line, integrator and camera settings, accuracy and shadow checks, and the full scene definition.
