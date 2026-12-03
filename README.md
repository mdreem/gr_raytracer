# General Relativity Raytracer

[![CI](https://github.com/mdreem/gr_raytracer/actions/workflows/ci.yaml/badge.svg)](https://github.com/mdreem/gr_raytracer/actions/workflows/ci.yaml)
[![Latest Release](https://img.shields.io/github/v/release/mdreem/gr_raytracer)](https://github.com/mdreem/gr_raytracer/releases)
[![License](https://img.shields.io/github/license/mdreem/gr_raytracer)](https://github.com/mdreem/gr_raytracer/blob/main/LICENSE)
[![Downloads](https://img.shields.io/github/downloads/mdreem/gr_raytracer/total)](https://github.com/mdreem/gr_raytracer/releases)

<p align="center">
  <img src="kerr_black_hole_with_stars.png" alt="Kerr black hole raytraced in Rust with stars in the background" title="Kerr black hole with stars in the background">
</p>

A Rust ray tracer for **general relativity** and **black hole visualization**.  
It solves geodesic equations numerically and renders gravitational lensing, redshift, beaming, accretion disks, and
photon trajectories in Schwarzschild and Kerr spacetimes.

Inspired
by [Seeing relativity -- I. Ray tracing in a Schwarzschild metric to explore the maximal analytic extension of the metric and making a proper rendering of the stars](https://arxiv.org/abs/1511.06025)
and [BlackHoleViz_v2](https://github.com/HollowaySean/BlackHoleViz_v2).

See the [image gallery](https://dreevich.dev/gr_raytracer-gallery/) for more rendered output.

## Table of Contents

- [Features](#features)
- [Quick Start](#quick-start)
- [How Rendering Works](#how-rendering-works)
- [Scripts](#scripts)
- [Examples](#examples)
- [References](#references)
- [License](#license)

## Features

- Multi-geometry ray tracing: `Euclidean`, `EuclideanSpherical`, `Schwarzschild`, `Kerr` (Kerr-Schild), `KerrBL` (Boyer-Lindquist), `HyperSphere` (the closed static universe R x S^3), `FlatQuotient` (flat closed universes: the 3-torus, the half-turn space and a non-orientable one), `SphericalQuotient` (the Poincare dodecahedral space, the quaternionic space and lens spaces), `Hyperbolic` (the open universe R x H^3), and `HyperbolicQuotient` (the Seifert-Weber space, and the kaleidoscope of right-angled dodecahedra).
- Geodesic integration with RKF45; `KerrBL` uses separated equations of motion via Carter's constant (therefore faster than `Kerr`).
- Relativistic shading effects: gravitational and Doppler redshift plus relativistic beaming.
- Physically motivated emission: black-body spectrum integration in CIE XYZ.
- Scene primitives: `Sphere`, `Disc`, Perlin-noise-based `VolumetricDisc`, `Triangle`, and `TriangleMesh` (Wavefront OBJ).
- Flexible materials and textures: bitmap, checker, and black-body mappers.
- Image output formats: standard image export plus HDR (`.hdr`).
- Debug and analysis tools: per-pixel ray export and arbitrary ray-at-position export.
- Config-driven scenes through TOML definitions.

Note: `VolumetricDisc` is primarily a visual effect for accretion-disk appearance rather than a strict physical
model.

A `Triangle` is flat in its home chart (`home_chart`, by default the integrator's chart at its centroid),
with vertices given in the Cartesian view; see `scene-definitions/kerr-triangles.toml`. Name a home chart
where the default one degenerates: Boyer-Lindquist has no rotated chart, so a triangle near the spin axis
of `KerrBL` needs `home_chart = "KerrSchild"` (see `scene-definitions/kerr-bl-triangles.toml`). Scene setup checks
every triangle once and warns, without failing, about triangles that bend away from the Cartesian flat
triangle by more than `flatness_tolerance` (default `1e-4`, relative to their distance from the origin;
seams between triangles in different home charts open by up to the sum of two such deviations), have a
vertex near a pole of their home chart, span more than π/2 in azimuth, reach inside the horizon, or touch
the singular disc of over-extremal Kerr. Kerr-Schild and Cartesian home charts are exactly flat in the
Cartesian view. On the 3-sphere, which has no flat triangles, the reference is the geodesic triangle through
the vertices, and the deviation is relative to the radius. A `TriangleMesh` reads the `v`, `vt` and `f`
lines of an OBJ file and treats each triangle like a `Triangle`.

## Quick Start

### Requirements

- Rust toolchain (`cargo`)
- `uv` for Python helper scripts (`brew install uv` on macOS)

### Build

```sh
cargo build --release
```

### Render a First Image

```sh
cargo run --release -- --width=1500 --height=1500 --camera-position=-16.0,0.0,3.5 --theta=-3.142 --psi=0.0 --phi=0.0 --config-file scene-definitions/schwarzschild.toml render --filename=render.png
```

- `--width` and `--height`: output resolution.
- `--camera-position`: camera location.
- `render`: full image render command.
- `--filename`: output image path.

Each render also writes `<filename>.render.toml` next to the image. It records
the command line, the integrator and camera settings and the full scene, so the
image can be reproduced. A `.hdr` cannot carry this as metadata.

### Accuracy

`--epsilon` supplies both the absolute and relative component tolerances for the
integrator's scaled RMS error and defaults to `1e-11`. This replaces the previous
unscaled absolute norm; the old `1e-9` value is not an equivalent relative tolerance.
In flat space and the weak black-hole far field, independently checked larger ODE
steps produce short Hermite interpolation segments for object intersections.
`--max-steps` counts accepted ODE steps, not these output segments.
Near the photon orbit a ray's deviation grows several hundredfold per loop
around the hole, so a looser tolerance changes how many loops a ray makes and
where it crosses the disc. At `1e-5`, the old default, this painted false
nested arcs into photon-ring close-ups.

To check a render, add `--verify-accuracy=1000`. After rendering, it re-traces
1000 pixels at a 100x tighter tolerance: half spread evenly, half on lit
pixels. It reports how many rays end differently and how many lit pixels
change brightness by more than 25%, logs a warning if either share is too
high, and adds the result to the `.render.toml` report. Lower `--epsilon` if
it warns. Pixel-exact accuracy for extreme close-ups of the photon ring can
need around `1e-11`.

Every render also checks its shadow against the exact solution. For Kerr and
Schwarzschild, whether a ray falls into the hole or escapes follows from the
roots of its radial potential, without integrating anything. After rendering,
each pixel's central ray is classified this way and compared with where the
integrated ray ended. Pixels next to the edge of the shadow are left out,
since there the answer changes within the pixel. The `.render.toml` report
gets a `shadow_check` section with the number of disagreeing pixels and how
far from the edge the worst one lies, and the render logs a warning if any
disagree. At `1e-5` rays escaped from up to 32 pixels inside the shadow of
the photon-ring close-up; at `1e-9` none do. The check needs a horizon, so it
is skipped for naked singularities (`|a| > M`) and flat space, and it only
covers where rays end, not where they cross the disc or which catalogue stars
they gather.

## How Rendering Works

Predefined scenes live in [`scene-definitions`](./scene-definitions) as TOML files.  
You can swap geometry, textures, and objects by choosing or editing a scene file.

Adaptive supersampling is configured per scene. All fields are optional and use
the defaults shown here:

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

`samples_per_axis = 4` traces a jittered 4×4 grid for each selected pixel. To
inspect which pixels the adaptive pass selects, add
`--show-sampling-mask`. The default mask color is magenta and can be changed
with an 8-bit sRGB value such as `--sampling-mask-color=255,128,0`.

### Star catalogue (lensed point-source stars)

A scene can render the real Gaia DR3 catalogue as gravitationally lensed
point-source stars through a `[star_catalog]` section. Fetch the Parquet first,
writing it to the path the scene loads (`download.py` defaults to
`data/gaia_dr3.parquet`, so pass `--output` to match):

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

The celestial sphere can be rotated, so which patch of the catalogue sits
behind the hole is independent of where the camera has to stand. Without it the
camera position fixes both the inclination to the spin axis and the sky behind,
which are unrelated choices. Give the catalogue direction to move and where to
put it (both are normalised, so any scale works):

```toml
[star_catalog.rotation]
from = [-0.3782, 0.0, -0.9257]  # a direction in the catalogue (ICRS = scene axes)
to = [1.0, 0.0, 0.0]            # where it should end up, e.g. the view axis
```

The shortest rotation carrying `from` onto `to` is applied to every star once at
load, so nothing downstream needs to know about it. It leaves the roll about
that axis free; set `--psi` if a particular orientation is wanted. An exactly
antipodal pair is rejected, since it leaves the rotation axis undetermined.

A CLI flag complements the scene:

- `--curved-star-membership` forces curved membership on regardless of the config.

## Scripts

This repository includes helper scripts for rendering workflows, ray export, plotting, and animation.

### Create rays

- `scripts/rays/create_rays_positions.sh`: Generates rays in Schwarzschild spacetime from a position and direction, then
  writes CSV files to `rays/`.
- `scripts/rays/create_rays_from_camera.sh`: Generates Schwarzschild rays starting from a camera and selected pixel, then
  writes CSV files to `rays/`.

### Plot/animate rays

```sh
uv run manim scripts/animate-rays/main.py AnimateRays
```

This command renders an animation from CSV ray data in `rays/`.

For the full script catalog and grouped layout, see [`scripts/Readme.md`](./scripts/Readme.md).

## Examples

### Schwarzschild black hole with accretion disk

Checkerboard texturing helps visualize lensing and warped geometry.

<p align="center">
  <img src="./images/render_schwarzschild_checker_texture.png" alt="Schwarzschild black hole with checkerboard accretion disk showing lensing distortions" title="Schwarzschild black hole with accretion disk">
</p>

### Rays in a Schwarzschild metric (video)

https://github.com/user-attachments/assets/c1ce889b-6186-4ce5-b613-fecae3af03ef

### Flyover of a Schwarzschild black hole (video)

https://github.com/user-attachments/assets/914d3134-53db-4084-8a5f-1728d8460594

Background image source: https://commons.wikimedia.org/wiki/File:Messier_object_025.jpg

### Lensing with background object (video)

A Schwarzschild black hole with a spherical object behind it, showing lensing while the camera moves.

https://github.com/user-attachments/assets/6907c6a2-970a-4d19-be60-5e0f6f340709

Background image source: https://commons.wikimedia.org/wiki/File:Messier_object_025.jpg

### Kerr black hole with accretion disk

Example render command:

```sh
gr_raytracer --width=500 --height=500 --max-steps=1000000 --camera-position=-10,0,-0.5 --theta=1.52 --psi=-1.57 --phi=0 --config-file scene-definitions/kerr.toml render
```

Kerr scenes often require a high `--max-steps` value because of complex geodesic behavior near the black hole.

#### Example 1: `r_s = 1.0`, `a = 0.5`

<p align="center">
  <img src="./images/render_kerr_checker_texture.png" alt="Kerr black hole render with spin parameter a equals 0.5" title="Kerr black hole with r_s = 1.0 and a = 0.5">
</p>

##### Near-horizon trajectory

```sh
gr_raytracer --width=501 --height=501 --max-steps=1000000 --camera-position=-5,0,0.5 --theta=1.57 --psi=1.57 --phi=0 --config-file scene-definitions/kerr.toml render-ray --col=195 --row=250
```

<p align="center">
  <img src="./images/kerr_trajectory_near_horizon.png" alt="Photon trajectory near the horizon of a Kerr black hole" title="Trajectory near horizon for Kerr black hole with r_s = 1.0 and a = 0.5">
</p>

#### Example 2: `r_s = 1.0`, `a = 0.51`

<p align="center">
  <img src="./images/render_kerr_large_a_checker_texture.png" alt="Kerr black hole render with higher spin parameter a equals 0.51" title="Kerr black hole with r_s = 1.0 and a = 0.51">
</p>

### Inside the 600-cell (3-sphere)

The `HyperSphere` geometry is the static closed universe R x S^3 of radius `radius`. Its Cartesian view
(camera position, triangle vertices) is the north stereographic chart in units of the radius: the origin is
the north pole, the unit sphere the equator, and the point at distance `chi` from the north pole in
direction `n` is at `tan(chi / 2R) n`; the south pole is at infinity. Light runs along great circles, so
everything the camera sees reappears magnified around the antipode, and a ray that hits nothing returns to
the camera after a distance of `2 pi R` and shows black.

`scene-definitions/s3-600-cell.toml` puts the camera at the centre of one of the 600 tetrahedral cells of
the 600-cell, the regular polytope that tiles S^3, drawn as a wireframe of glowing edges with faintly tinted
faces. Generate the mesh first (572,380 triangles, ~35 MB, git-ignored):

```sh
uv run scripts/meshes/generate_600_cell.py
```

Three views from the cell centre, along symmetry axes of the cell (a ray loops once in about 150 steps):

```sh
# At a face of the cell, and through it at the far vertex of the next cell.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9553 --phi=-0.7854 --config-file scene-definitions/s3-600-cell.toml render --filename=600-cell-face.hdr
# At a vertex of the cell, where 20 cells meet.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9553 --phi=0.7854 --config-file scene-definitions/s3-600-cell.toml render --filename=600-cell-vertex.hdr
# At the midpoint of an edge, where 5 cells meet.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/s3-600-cell.toml render --filename=600-cell-edge.hdr
```

### The self-portrait character

The self-portraits share one character, modelled in Blender by `scripts/meshes/blender/character.py`: a
stylised figure 1.75 m and 7.3 heads tall in a striped short-sleeved shirt, trousers and shoes, with a closed
head (brow, eye sockets and eyes, nose, cheeks, chin, ears) under an auburn hair cap whose strands spiral out
of a crown whorl on the upper back, the eyes set deep enough that nothing of them shows past the head from
behind. Its parts (body and clothes from skin-modifier skeletons, smoothed by
subdivision) are written as one OBJ per material to `resources/character/`, in a frame whose origin is the
camera point: on the face's midline at eye height, 1 cm in front of the nose tip, so that rays from the eye
start outside every mesh. `scripts/meshes/generate_s3_self_portrait.py` draws the textures, sets the
character on a planet in each space and maps it into the space's Cartesian view.

```sh
/Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup -P scripts/meshes/blender/character.py
uv run scripts/meshes/generate_s3_self_portrait.py --space s3   # also flat, poincare, hyperbolic, seifert-weber, sheet
```

`scene-definitions/character-sheet.toml` shows the character alone in Euclidean space, centred on the
origin at mid-height, facing +z with up -y. Six views fill 85% of the frame's height (from above, where
the head comes close, 85% of the height and 70% of the width, shoulders and arms), and two close-ups of
the head, front and back, show the face and the hair at about 0.5 mm per pixel:

```sh
# Front, back, its left, its right, three-quarter (front right), and from above (image up: its front).
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=0.0001,0,1.1725 --theta=0 --phi=0 --psi=-1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-front.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=0.0001,0,-1.1565 --theta=0 --phi=0 --psi=-1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-back.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=-1.1708,0,0 --theta=0 --phi=0 --psi=1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-left.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=1.1708,0,0 --theta=0 --phi=0 --psi=-1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-right.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=0.6823,0,0.9745 --theta=0 --phi=0 --psi=-1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-three-quarter.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=0,-0.9366,0.0001 --theta=0 --phi=0 --psi=3.1416 --config-file scene-definitions/character-sheet.toml render --filename=character-top.hdr
# The head, close up: face and back of the head.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=0.0002,-0.7468,0.1822 --theta=1.3315 --phi=-1.5718 --psi=1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-face.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --camera-position=0.0002,-0.7468,-0.2423 --theta=1.2570 --phi=1.5718 --psi=1.5708 --config-file scene-definitions/character-sheet.toml render --filename=character-head-back.hdr
```

In Euclidean space `--theta=0` looks at the origin from anywhere; `--psi` then rolls the view. The front and
back cameras sit 0.1 mm off the z-axis, where the Euclidean camera's frame is undefined; the close-ups
look at the head's centre, 0.75 m above the origin.

### The back of your own head (3-sphere)

`scene-definitions/s3-self-portrait.toml` puts the camera at the eye of the character standing on a small
planet in S^3. Every ray returns to the eye from behind after `2 pi R`, so the view is a point reflection of
what is behind you: ahead, the back of your head fills the middle, the hair upside down with the crown towards
the bottom, the neck and ears around it, and above them the far side of the planet, reached by rays that rise
more than the horizon's dip; the ground ahead is at the bottom. Looking straight down you see your chest. The
meshes and textures are committed; `scripts/meshes/generate_s3_self_portrait.py` regenerates them and with
`--map` previews a view's layout.

```sh
# Ahead.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/s3-self-portrait.toml render --filename=self-portrait-forward.hdr
# Up 30 degrees: the planet overhead.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.5236 --phi=-1.5708 --psi=1.5708 --config-file scene-definitions/s3-self-portrait.toml render --filename=self-portrait-up.hdr
# Ahead, rolled by 180 degrees: the head upright, the planet below it and the ground above.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --psi=3.1416 --config-file scene-definitions/s3-self-portrait.toml render --filename=self-portrait-upright.hdr
```

### Copies of yourself in flat closed universes (3-torus, half-turn space)

The `FlatQuotient` geometry is flat space closed up: a cube of side `size` centred at `centre`, whose
opposite faces are glued, so that a ray leaving through one face comes back in through the opposite one. The
x and y faces are glued by translation; `kind` says how the z faces are: `ThreeTorus` by translation too,
`HalfTurn` with a half-turn about the z-axis through the centre (the half-turn space, orientable; a ray
along z comes back to its start after two cubes), `MirrorFlip` with the reflection x -> -x (non-orientable).
The integrator keeps rays in the cube, carrying them across the walls, and objects inside it are seen in
every copy of the cube that tiles space. Rays travel `max_distance` (default eight cube sides); one that has
hit nothing by then shows black. Scene setup warns about objects reaching outside the cube, whose copies a
ray could miss near the cube's edges; the camera must be inside it.

`scene-definitions/three-torus-self-portrait.toml` puts the character of the 3-sphere self-portrait, on a
smaller planet, in the middle of a cube of side 4, the camera at its eye. Ahead you see the back of your own
head at distance 4, your body and planet below it, the planet of the copy above at the top, and the lattice
of copies receding; turned to the right and up, the copy beside you at the edge.
`scene-definitions/half-turn-self-portrait.toml` glues the faces ahead and behind with a half-turn: the copy
ahead hangs upside down below its planet, straight ahead, and the upright back of your head is two cubes
away. `scripts/meshes/generate_s3_self_portrait.py --space flat` regenerates the meshes and with `--map`
previews a view's layout, which object in which copy each ray hits.

```sh
# Ahead (forward +z, image up -y).
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=3.1416 --phi=0 --psi=1.5708 --config-file scene-definitions/three-torus-self-portrait.toml render --filename=three-torus-forward.hdr
# 50 degrees right and 15 up.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=2.2407 --phi=-1.9073 --psi=-0.2139 --config-file scene-definitions/three-torus-self-portrait.toml render --filename=three-torus-diagonal.hdr
# The same two views in the half-turn space.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=3.1416 --phi=0 --psi=1.5708 --config-file scene-definitions/half-turn-self-portrait.toml render --filename=half-turn-forward.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=2.2407 --phi=-1.9073 --psi=-0.2139 --config-file scene-definitions/half-turn-self-portrait.toml render --filename=half-turn-diagonal.hdr
```

### Copies of yourself in the Poincare dodecahedral space

The `SphericalQuotient` geometry is R x S^3 of radius `radius`, as `HyperSphere`, modulo a finite group of
unit quaternions acting by left multiplication: `PoincareDodecahedral` the binary icosahedral group I* (the
120 vertices of the 600-cell), `Quaternionic` the quaternion group Q8, `{ Lens = { p = 5 } }` the cyclic group
of the lens space L(p, 1). The fundamental domain is the group's Dirichlet domain around the north pole, the
origin of the Cartesian view: for I* a regular spherical dodecahedron of inradius `pi R / 10`, one face facing
+z, opposite faces glued with a tenth of a turn (for Q8 a cube, glued with a quarter turn). As in the flat
case, rays are kept in the domain and objects inside it are seen in all copies. Where the group contains -1,
as I* does, every ray is back where it started after `pi R`, which is the default `max_distance`.

`scene-definitions/poincare-self-portrait.toml` puts the camera at the eye of the self-portrait character, on a
smaller planet, at the centre of the dodecahedron (radius 10). Ahead, through the face facing +z, the back of
your own head is `pi R / 5` away, turned by 36 degrees; around it the copies across the other faces and
further rings of copies; and a ray that misses them all comes back into your eye from behind, so the back of
your own head, magnified, fills the background. `scripts/meshes/generate_s3_self_portrait.py --space
poincare` regenerates the meshes and with `--map` previews which object in which ring of copies each ray
hits.

```sh
# Ahead (forward +z, image up -y).
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/poincare-self-portrait.toml render --filename=poincare-forward.hdr
# 50 degrees right and 15 up.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9009 --phi=-0.3365 --psi=0.2139 --config-file scene-definitions/poincare-self-portrait.toml render --filename=poincare-diagonal.hdr
```

### Hyperbolic space and the Seifert-Weber space

The `Hyperbolic` geometry is the static universe R x H^3 with curvature radius `radius`, in the Poincare
ball: the Cartesian view (camera position, vertices) is the unit ball, its boundary the sphere at infinity, and
the point at distance `d` from the origin in direction `n` is at `tanh(d / 2R) n`. Light runs along diameters
and circular arcs meeting the unit sphere at right angles. Rays escape once they are `escape_distance`
(default 20, in units of R; it replaces `--max-radius`) from the origin and show the celestial texture at the
point at infinity they head for. Objects shrink exponentially with distance: a ball of radius `r` at distance
`d` has the apparent angular radius `a` with `sin a = sinh(r / R) / sinh(d / R)`.

`scene-definitions/hyperbolic-planets.toml` puts the camera at the eye of the self-portrait character, on a
planet below, with four planets of radius 0.3 R at 1, 2, 3 and 4 R ahead along the horizon, against the sky:
their angular radii are 15.0, 4.8, 1.7 and 0.64 degrees, against 17.5, 8.6, 5.7 and 4.3 in flat space.

The `HyperbolicQuotient` geometry closes hyperbolic space up; `SeifertWeber` is the regular hyperbolic
dodecahedron with dihedral angles of 72 degrees (inradius 0.9964 R, five around each edge), opposite faces
glued with three tenths of a turn, one face facing +z. `scene-definitions/seifert-weber-self-portrait.toml`
puts a planet of 0.45 R at the centre of the dodecahedron and the figure on top, the camera at its eye; its
copies tile hyperbolic space, smaller and smaller. Rays travel `max_distance`, by default 12 R: copies shrink
and neighbouring rays separate like `e^d`, so beyond that the image is sub-pixel and no longer converges;
about half the rays hit nothing by then and show black. A ray costs about 4 microseconds per R on one core.
`scripts/meshes/generate_s3_self_portrait.py --space hyperbolic` and `--space seifert-weber` regenerate the
meshes, the latter with `--map` to preview a view.

```sh
# The planets: ahead (forward +z, image up -y), and 50 degrees right and 15 up.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/hyperbolic-planets.toml render --filename=hyperbolic-planets-forward.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9009 --phi=-0.3365 --psi=0.2139 --config-file scene-definitions/hyperbolic-planets.toml render --filename=hyperbolic-planets-diagonal.hdr
# The Seifert-Weber space, from the eye above the planet.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.393344,0 --config-file scene-definitions/seifert-weber-self-portrait.toml render --filename=seifert-weber-forward.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.393344,0 --theta=0.9009 --phi=-0.3365 --psi=0.2139 --config-file scene-definitions/seifert-weber-self-portrait.toml render --filename=seifert-weber-diagonal.hdr
```

### Right-angled dodecahedra and a hyperbolic floor

`RightAngledDodecahedra` is the regular hyperbolic dodecahedron with dihedral angles of 90 degrees (inradius
0.8085 R, edges 1.0613 R) with every face a mirror: its mirror images are the cells of the honeycomb {5,3,4}, eight around each
vertex, as cubes tile flat space; in flat space a dodecahedron's faces meet at 116.6 degrees and dodecahedra
leave gaps. `scene-definitions/right-angled-honeycomb.toml` draws the cell's edges and vertices, each cell
holding only the quarter of each edge tube and the eighth of each vertex ball between its mirrors, so no surface
lies in two copies at once (`scripts/meshes/generate_right_angled_honeycomb.py`).
`scene-definitions/right-angled-lattice.toml` puts rods from the cell's centre through its faces: they form the
dual honeycomb {4,3,5} of cubes, five around each edge where flat space has four
(`scripts/meshes/generate_domain_lattice.py --space right-angled`).

`scene-definitions/hyperbolic-floor.toml` stands the figure on the plane y = 0 of `Hyperbolic`, tiled by
right-angled pentagons, four around each vertex, with copies of the figure 1.3 to 4.8 R along the floor. The
plane is a flat disc in the Poincare ball; seen from above it the floor's edge lies below the horizon, and from
higher up the whole endless floor is a disc in the sky. `scripts/meshes/generate_hyperbolic_floor.py`
regenerates its meshes and textures (about 65 MB, not checked in).

```sh
# The honeycomb through a face of the cell, and towards a corner where eight cells meet.
gr_raytracer --width=640 --height=640 --max-steps=20000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/right-angled-honeycomb.toml render --filename=right-angled-honeycomb-face.hdr
gr_raytracer --width=640 --height=640 --max-steps=20000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.6524 --phi=-1.5708 --psi=1.5708 --config-file scene-definitions/right-angled-honeycomb.toml render --filename=right-angled-honeycomb-corner.hdr
# The rods.
gr_raytracer --width=640 --height=640 --max-steps=20000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0.11491,-0.09193,-0.17696 --theta=-0.6937 --phi=-0.6747 --psi=0.5514 --config-file scene-definitions/right-angled-lattice.toml render --filename=right-angled-lattice.hdr
# The floor: behind the figure, higher, and above.
gr_raytracer --width=640 --height=640 --max-steps=20000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.144617,-0.289234 --theta=0.2094 --phi=1.5708 --psi=-1.5708 --config-file scene-definitions/hyperbolic-floor.toml render --filename=hyperbolic-floor-behind.hdr
gr_raytracer --width=640 --height=640 --max-steps=20000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.3577784,-0.4025007 --theta=0.6109 --phi=1.5708 --psi=-1.5708 --config-file scene-definitions/hyperbolic-floor.toml render --filename=hyperbolic-floor-high.hdr
gr_raytracer --width=640 --height=640 --max-steps=20000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.473009,-0.551843 --theta=0.7854 --phi=1.5708 --psi=-1.5708 --config-file scene-definitions/hyperbolic-floor.toml render --filename=hyperbolic-floor-above.hdr
```

### Kerr spin animation

Animation of a Kerr black hole with `r_s = 1.0` and spin parameter `a` increasing from `0.0` to `0.5`.

<p align="center">
  <img src="./images/kerr_animation_grid.gif" alt="Animation of Kerr black hole as spin parameter increases from 0 to 0.5" title="Kerr black hole animation with increasing spin">
</p>

## References

- [Seeing relativity -- I. Ray tracing in a Schwarzschild metric to explore the maximal analytic extension of the metric and making a proper rendering of the stars](https://arxiv.org/abs/1511.06025)
- [BlackHoleViz_v2](https://github.com/HollowaySean/BlackHoleViz_v2)
- Fuerst, S. V., & Wu, K. (2004). *Radiation transfer of emission lines in curved
  space-time*. *A&A*, 424, 733. [arXiv:astro-ph/0406401](https://arxiv.org/abs/astro-ph/0406401) - the
  frame transformations for the emission and absorption coefficients used by the
  volumetric disc.
- Bacchini, F., Ripperda, B., Chen, A. Y., & Sironi, L. (2018). *Generalized, energy-conserving numerical simulations of
  particles in general relativity. I. Time-like and null
  geodesics*. *ApJS*, 237, 6. [arXiv:1801.02378](https://arxiv.org/abs/1801.02378) - the Hamiltonian form of the
  geodesic equations used by the `Kerr` (Kerr-Schild) solver.
- Novikov, I. D., & Thorne, K. S. (1973). *Astrophysics of black holes*. In C. DeWitt & B. S. DeWitt (Eds.), *Black
  Holes (Les Astres Occlus)*, p.
    343. [Chapter bibliographic entry](https://cir.nii.ac.jp/crid/1370025430666224928), [Book record](https://lccn.loc.gov/73169355)
- https://commons.wikimedia.org/wiki/File:Messier_object_025.jpg

## License

This project is licensed under the terms in [`LICENSE`](./LICENSE).
