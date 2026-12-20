# General Relativity Raytracer

[![CI](https://github.com/mdreem/gr_raytracer/actions/workflows/ci.yaml/badge.svg)](https://github.com/mdreem/gr_raytracer/actions/workflows/ci.yaml)
[![Latest Release](https://img.shields.io/github/v/release/mdreem/gr_raytracer)](https://github.com/mdreem/gr_raytracer/releases)
[![License](https://img.shields.io/github/license/mdreem/gr_raytracer)](https://github.com/mdreem/gr_raytracer/blob/main/LICENSE)
[![Downloads](https://img.shields.io/github/downloads/mdreem/gr_raytracer/total)](https://github.com/mdreem/gr_raytracer/releases)

<p align="center">
  <img src="kerr_black_hole_with_stars.png" alt="Kerr black hole (a/M = 0.998) raytraced in Rust with a volumetric blackbody accretion disc and Gaia DR3 stars" title="Kerr black hole with volumetric accretion disc and Gaia DR3 stars">
</p>

A Rust ray tracer for **general relativity**, **black hole visualization**, and **non-Euclidean 3-manifolds**.
It integrates null geodesics numerically to render gravitational lensing, Doppler and gravitational frequency shifts, relativistic beaming, volumetric blackbody accretion discs, Gaia DR3 point-source stars, and closed or hyperbolic spaces.

See the [render gallery](https://dreevich.dev/gr_raytracer-gallery/) for full-resolution outputs, linear HDR masters, and animations.

Inspired by [Seeing relativity — I. Ray tracing in a Schwarzschild metric](https://arxiv.org/abs/1511.06025) and [BlackHoleViz_v2](https://github.com/HollowaySean/BlackHoleViz_v2).

## Table of Contents

- [Features](#features)
- [Quick Start](#quick-start)
- [Documentation](#documentation)
- [Examples](#examples)
- [Scripts](#scripts)
- [References](#references)
- [License](#license)

## Features

- **Spacetimes & 3-manifolds:** `Euclidean`, `EuclideanSpherical`, `Schwarzschild`, `Kerr` (Kerr–Schild), `KerrBL` (Boyer–Lindquist), `HyperSphere` ($\mathbb{R} \times S^3$), `FlatQuotient` ($T^3$, half-turn, mirror-flip), `SphericalQuotient` (Poincaré dodecahedral, quaternionic, lens spaces), `Hyperbolic` ($\mathbb{R} \times H^3$), and `HyperbolicQuotient` (Seifert–Weber space and right-angled dodecahedral honeycombs).
- **Geodesic integration:** Adaptive RKF45 with scaled RMS error control (`--epsilon`, default `1e-11`), exact Kerr/Schwarzschild shadow verification, and optional `--verify-accuracy` convergence checks. `KerrBL` uses separated Carter-constant equations of motion.
- **Relativistic optics:** Gravitational and Doppler redshift, relativistic beaming, and physical CIE XYZ blackbody spectrum integration.
- **Real star catalogue:** Gravitationally lensed Gaia DR3 point-source stars with curved-tube membership and sky rotation.
- **Scene primitives & materials:** `Sphere`, `Disc`, Perlin-noise `VolumetricDisc` (visual accretion-disc model), `Triangle`, and `TriangleMesh` (Wavefront OBJ), with bitmap, checker, and blackbody mappers.
- **Outputs & diagnostics:** Standard PNG and linear Radiance `.hdr` output, per-render `<filename>.render.toml` reproducibility reports, and per-pixel or arbitrary ray CSV export.

## Quick Start

### Requirements

- Rust toolchain (`cargo`)
- `uv` for Python helper scripts

### Build

```sh
cargo build --release
```

### Render a first image

```sh
cargo run --release -- \
  --width=1500 --height=1500 \
  --camera-position=-16.0,0.0,3.5 --theta=-3.142 --psi=0.0 --phi=0.0 \
  --config-file scene-definitions/schwarzschild.toml \
  render --filename=render.png
```

Each render also writes `<filename>.render.toml` alongside the image with the command line, integrator parameters, accuracy/shadow verification reports, and full scene configuration.

Predefined scenes live in [`scene-definitions/`](./scene-definitions). For accuracy tolerances (`--epsilon`, `--verify-accuracy`, exact shadow checks), adaptive supersampling, and Gaia DR3 catalogue setup, see [`docs/rendering-and-accuracy.md`](./docs/rendering-and-accuracy.md).

## Documentation

| Topic | Document |
|-------|----------|
| Accuracy, shadow verification, adaptive sampling, and Gaia DR3 stars | [`docs/rendering-and-accuracy.md`](./docs/rendering-and-accuracy.md) |
| Non-Euclidean & closed universes ($S^3$, $T^3$, Poincaré, $H^3$, Seifert–Weber, honeycombs) | [`docs/non-euclidean-spaces.md`](./docs/non-euclidean-spaces.md) |
| `Triangle` home charts, flatness checks, `TriangleMesh` (OBJ), and character rig | [`docs/triangles-and-meshes.md`](./docs/triangles-and-meshes.md) |
| Camera orientation conventions & black-hole CLI commands | [`docs/example-render-commands.md`](./docs/example-render-commands.md) |
| Helper scripts (ray export, grading, Gaia download, mesh & texture generators) | [`scripts/Readme.md`](./scripts/Readme.md) |

## Examples

### Schwarzschild black hole (volumetric disc & Gaia stars)

<p align="center">
  <img src="./images/readme_schwarzschild_physical.png" alt="Schwarzschild black hole with volumetric blackbody accretion disc and lensed Gaia DR3 star field" title="Schwarzschild black hole with volumetric disc and Gaia DR3 stars">
</p>

### Coordinate-grid diagnostics (Schwarzschild, Kerr, and naked singularity)

Using the equirectangular sky graticule (`resources/celestial.png`) and polar disc grid (`resources/disk.png`, generated by `scripts/textures/create_uv_map.py`) to expose Einstein-ring parity inversion, Kerr frame dragging, and horizon disappearance above $|a| = M$:

<table>
  <tr>
    <td align="center"><img src="./images/render_schwarzschild_checker_texture.png" alt="Schwarzschild black hole with coordinate-grid sky and polar disc" width="320"><br><sub>Schwarzschild (<i>a</i> = 0)</sub></td>
    <td align="center"><img src="./images/render_kerr_checker_texture.png" alt="Near-extremal Kerr black hole (a = 0.499) with coordinate-grid sky and polar disc" width="320"><br><sub>Kerr (<i>r</i><sub>s</sub> = 1, <i>a</i> = 0.499)</sub></td>
    <td align="center"><img src="./images/render_kerr_large_a_checker_texture.png" alt="Over-extremal Kerr naked singularity (a = 0.51) with coordinate-grid sky and polar disc" width="320"><br><sub>Naked singularity (<i>r</i><sub>s</sub> = 1, <i>a</i> = 0.51)</sub></td>
  </tr>
</table>

### Near-horizon Kerr geodesic

```sh
gr_raytracer --width=501 --height=501 --max-steps=1000000 \
  --camera-position=-5,0,0.5 --theta=1.57 --psi=1.57 --phi=0 \
  --config-file scene-definitions/kerr.toml render-ray --col=195 --row=250
```

<p align="center">
  <img src="./images/kerr_trajectory_near_horizon.png" alt="3D Boyer-Lindquist photon trajectory winding around the horizon of a Kerr black hole" title="Near-horizon Kerr photon trajectory">
</p>

### Non-Euclidean spaces

See [`docs/non-euclidean-spaces.md`](./docs/non-euclidean-spaces.md) for full descriptions and render commands for $S^3$, flat quotients, Poincaré dodecahedral space, Seifert–Weber space, and hyperbolic honeycombs.

<table>
  <tr>
    <td align="center"><img src="./images/readme_s3_600_cell.png" alt="View from the centre of a cell of the 600-cell tiling the 3-sphere S^3" width="420"><br><sub>600-cell in <i>S</i><sup>3</sup> (<code>HyperSphere</code>)</sub></td>
    <td align="center"><img src="./images/readme_hyperbolic_honeycomb.png" alt="Right-angled hyperbolic dodecahedral honeycomb {5,3,4} in H^3" width="420"><br><sub>Right-angled dodecahedral honeycomb {5,3,4} (<code>HyperbolicQuotient</code>)</sub></td>
  </tr>
</table>

### Animations

#### Kerr spin sweep (`a/M = −0.998` to `+0.998`)

<p align="center">
  <img src="./images/kerr_animation_grid.gif" alt="Animation of a Kerr black hole sweeping spin a/M from -0.998 (retrograde) through 0 to +0.998 (prograde) against a reference grid and dashed a = 0 shadow circle" title="Kerr black hole spin sweep from a/M = -0.998 to +0.998">
</p>

#### Schwarzschild geodesics, flyover, and lensing videos

- **Rays in a Schwarzschild metric:**

https://github.com/user-attachments/assets/c1ce889b-6186-4ce5-b613-fecae3af03ef

- **Flyover of a Schwarzschild black hole** (background: [M25](https://commons.wikimedia.org/wiki/File:Messier_object_025.jpg)):

https://github.com/user-attachments/assets/914d3134-53db-4084-8a5f-1728d8460594

- **Lensing with background sphere** (Gaia DR3 Milky Way, `5000 K` blackbody sphere — [watch MP4](https://renders.dreevich.dev/schwarzschild/schwarzschild-lensing-sphere-transit-2026-12-20.mp4) · [gallery](https://dreevich.dev/gr_raytracer-gallery/schwarzschild/#einstein-ring-of-a-source-behind-the-hole)):

https://renders.dreevich.dev/schwarzschild/schwarzschild-lensing-sphere-transit-2026-12-20.mp4

## Scripts

Helper scripts for rendering workflows, ray export, HDR grading, Gaia downloads, and procedural meshes/textures are catalogued in [`scripts/Readme.md`](./scripts/Readme.md).

Example — render a Manim animation from exported ray CSVs in `rays/`:

```sh
uv run manim scripts/animate-rays/main.py AnimateRays
```

## References

- [Seeing relativity — I. Ray tracing in a Schwarzschild metric to explore the maximal analytic extension of the metric and making a proper rendering of the stars](https://arxiv.org/abs/1511.06025)
- [BlackHoleViz_v2](https://github.com/HollowaySean/BlackHoleViz_v2)
- Fuerst, S. V., & Wu, K. (2004). *Radiation transfer of emission lines in curved space-time*. *A&A*, 424, 733. [arXiv:astro-ph/0406401](https://arxiv.org/abs/astro-ph/0406401) — frame transformations for the volumetric disc.
- Bacchini, F., Ripperda, B., Chen, A. Y., & Sironi, L. (2018). *Generalized, energy-conserving numerical simulations of particles in general relativity. I. Time-like and null geodesics*. *ApJS*, 237, 6. [arXiv:1801.02378](https://arxiv.org/abs/1801.02378) — Hamiltonian geodesic equations used by `Kerr` (Kerr–Schild).
- Novikov, I. D., & Thorne, K. S. (1973). *Astrophysics of black holes*. In C. DeWitt & B. S. DeWitt (Eds.), *Black Holes (Les Astres Occlus)*, p. 343.
- https://commons.wikimedia.org/wiki/File:Messier_object_025.jpg

## License

This project is licensed under the terms in [`LICENSE`](./LICENSE).
