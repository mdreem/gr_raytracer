# Scene file reference

Generated from `src/configuration.rs`, see `src/configuration_docs.rs`. Do not edit.

[`scene-file.schema.json`](./scene-file.schema.json) holds the same as a JSON Schema. Editors with a TOML language server (Even Better TOML, Taplo) complete and check a scene file that starts with

```toml
#:schema ../docs/scene-file.schema.json
```

Types with variants are written as `[geometry_type.KerrBL]`, or, for variants without fields, as `geometry_type = "Euclidean"`.

## RenderConfig

A scene file.

| Field | Type | Default | |
|---|---|---|---|
| `geometry_type` | [GeometryType](#geometrytype) | required | The spacetime or space the scene is in. |
| `objects` | list of [ObjectsConfig](#objectsconfig) | required | The objects in the scene. An empty list is `objects = []`. |
| `celestial_texture` | [TextureConfig](#textureconfig) | required | The texture of the celestial sphere, the background. |
| `celestial_temperature` | number | required | Temperature of the background in Kelvin, for a `BlackBody` texture. |
| `camera_velocity` | [CameraVelocityConfig](#cameravelocityconfig) | `"StaticObserver"` | Which observer the camera is boosted to. Defaults to the static (Killing) observer so all geometries behave identically; use `Zamo` for close-in or ergosphere cameras (static observers do not exist there), or `Explicit` to pin a four-velocity in the geometry's native chart coordinates. |
| `adaptive_sampling` | [AdaptiveSamplingConfig](#adaptivesamplingconfig) | its defaults | Adaptive supersampling quality and edge-detection controls. |
| `star_catalog` | [StarCatalogConfig](#starcatalogconfig) | none | Optional Gaia DR3 star catalogue rendered as point sources on the celestial sphere. It is downloaded by scripts/gaia/download.py. When omitted, only `celestial_texture` is used. |
| `wrap_fade` | number | none | In a quotient space (`FlatQuotient`, `SphericalQuotient`, `HyperbolicQuotient`), dim each copy of an object by this factor for every wall of the fundamental domain the ray crossed to reach it: the copy n walls away is seen at `wrap_fade`^n of its brightness, as opaque as ever. Unset or 1: every copy as bright. |

## GeometryType

The spacetimes and spaces.

### `Euclidean`

Flat space in Cartesian coordinates.

### `EuclideanSpherical`

Flat space in spherical coordinates.

### `Schwarzschild`

A black hole without spin.

| Field | Type | Default | |
|---|---|---|---|
| `radius` | number | required | Schwarzschild radius 2M; the unit of length is free. |
| `horizon_epsilon` | number | required | A ray counts as captured at this distance outside the horizon. |

### `Kerr`

A spinning black hole in Kerr-Schild coordinates, which go through the horizon.

| Field | Type | Default | |
|---|---|---|---|
| `radius` | number | required | Schwarzschild radius 2M; the unit of length is free. |
| `a` | number | required | Spin a = J/M, a length like `radius`: extremal at `radius` / 2, a naked singularity beyond. |
| `horizon_epsilon` | number | required | A ray counts as captured at this distance outside the horizon. |

### `KerrBL`

A spinning black hole in Boyer-Lindquist coordinates, faster than `Kerr` outside the horizon.

| Field | Type | Default | |
|---|---|---|---|
| `radius` | number | required | Schwarzschild radius 2M; the unit of length is free. |
| `a` | number | required | Spin a = J/M, a length like `radius`: extremal at `radius` / 2, a naked singularity beyond. |
| `horizon_epsilon` | number | required | A ray counts as captured at this distance outside the horizon. |

### `HyperSphere`

The static closed universe R x S^3 of radius `radius`. The Cartesian view (camera position, triangle vertices) is the north stereographic chart in units of the radius: the origin is the north pole, the unit sphere the equator, the south pole at infinity.

| Field | Type | Default | |
|---|---|---|---|
| `radius` | number | required |  |

### `FlatQuotient`

A flat closed universe: the cube of side `size` centred at `centre` (default the origin) with opposite faces glued, by translation or, for the z faces, as `kind` says (see `FlatQuotientKind`). The camera must be inside the cube, and objects should be: each is seen in every copy of the cube. Rays travel `max_distance` (default eight cube sides), up to the end of the integration step that gets there; one that has hit nothing by then shows black.

| Field | Type | Default | |
|---|---|---|---|
| `kind` | [FlatQuotientKind](#flatquotientkind) | required |  |
| `size` | number | required |  |
| `centre` | 3 × number | `[0.0,0.0,0.0]` |  |
| `max_distance` | number | none |  |

### `SphericalQuotient`

A spherical closed universe: R x S^3 of radius `radius`, as `HyperSphere`, modulo the finite group of unit quaternions `kind` names (see `SphericalQuotientKind`), acting by left multiplication. The fundamental domain is the group's Dirichlet domain about the north pole, the origin of the Cartesian view; the camera must be inside it, and objects should be. Rays travel `max_distance`, by default as far as needed before every ray repeats: pi R (half a great circle) if the group contains -1, as I*, Q8 and L(p, 1) for even p do, else 2 pi R.

| Field | Type | Default | |
|---|---|---|---|
| `kind` | [SphericalQuotientKind](#sphericalquotientkind) | required |  |
| `radius` | number | required |  |
| `max_distance` | number | none |  |

### `Hyperbolic`

The static open universe R x H^3, hyperbolic space of curvature radius `radius`. The Cartesian view (camera position, triangle vertices) is the Poincare ball: the unit ball, its boundary the sphere at infinity, the point at distance d from the origin in direction n at tanh(d / 2R) n. Rays escape once they are `escape_distance` (default 20, in units of R; it replaces --max-radius) from the origin and show the celestial texture in the direction of the point at infinity they head for.

| Field | Type | Default | |
|---|---|---|---|
| `radius` | number | required |  |
| `escape_distance` | number | none |  |

### `HyperbolicQuotient`

A hyperbolic closed universe: R x H^3 of radius `radius`, as `Hyperbolic`, modulo the group `kind` names (see `HyperbolicQuotientKind`); the fundamental domain is a polyhedron around the origin of the Cartesian view, the camera must be inside it, and objects should be. Rays travel `max_distance` (default 12 R: copies shrink and neighbouring rays separate like e^d, so farther the image is sub-pixel and no longer converges); one that has hit nothing by then shows black.

| Field | Type | Default | |
|---|---|---|---|
| `kind` | [HyperbolicQuotientKind](#hyperbolicquotientkind) | required |  |
| `radius` | number | required |  |
| `max_distance` | number | none |  |

## FlatQuotientKind

How the faces of the cube are glued. The x and y faces always by translation; the z faces by translation composed with:

### `ThreeTorus`

nothing: the 3-torus. Every copy of the cube is a translated copy.

### `HalfTurn`

a half-turn about the z-axis through the cube's centre: the half-turn space (dicosm), orientable. Copies beyond the z faces are turned by 180 degrees, those two cubes away upright again.

### `MirrorFlip`

a reflection x -> -x in the plane through the cube's centre: the first amphicosm, a Klein bottle times a circle, non-orientable. Copies beyond the z faces are mirror images.

## SphericalQuotientKind

Which finite group of unit quaternions space is the quotient by.

### `PoincareDodecahedral`

The binary icosahedral group I* (the 120 vertices of the 600-cell): the Poincare dodecahedral space. The domain is a regular spherical dodecahedron of inradius pi R / 10, opposite faces glued with a tenth of a turn; one face faces +z, and the planes x = 0 and y = 0 cut the dodecahedron symmetrically.

### `Quaternionic`

The quaternion group Q8 = {+-1, +-i, +-j, +-k}: the quaternionic space. The domain is a spherical cube of inradius pi R / 4 facing the axes, opposite faces glued with a quarter turn.

### `Lens`

The cyclic group of the rotations by multiples of 2 pi / p in the plane of 1 and k: the lens space L(p, 1). The domain is a lens between two hemispheres facing +-z, pi R / p from the north pole, glued with a turn by 2 pi / p; for p = 2 one face, real projective space.

| Field | Type | Default | |
|---|---|---|---|
| `p` | integer | required |  |

## HyperbolicQuotientKind



### `SeifertWeber`

The Seifert-Weber space: the regular hyperbolic dodecahedron with dihedral angles of 72 degrees, five around each edge, opposite faces glued with three tenths of a turn. One face faces +z, and the planes x = 0 and y = 0 cut it symmetrically, as the Poincare space's.

### `RightAngledDodecahedra`

Hyperbolic space tiled by right-angled dodecahedra, the honeycomb {5,3,4}: the regular dodecahedron with dihedral angles of 90 degrees, eight around each vertex like cubes, each face a mirror. Not a manifold but a kaleidoscope: the copies across the faces are mirror images, and together they tile all of hyperbolic space. The axes are as `SeifertWeber`'s.

## ObjectsConfig

The objects.

### `Sphere`

A sphere at rest.

| Field | Type | Default | |
|---|---|---|---|
| `radius` | number | required |  |
| `position` | 3 × number | required | Centre in the Cartesian view. |
| `texture` | [TextureConfig](#textureconfig) | required |  |
| `temperature` | number | required | Temperature in Kelvin, for a `BlackBody` texture. |

### `Disc`

A thin disc in the equatorial plane, its gas on circular orbits.

| Field | Type | Default | |
|---|---|---|---|
| `inner_radius` | number | required | Inner radius. With a `BlackBody` texture the disc is dark inside the innermost stable circular orbit. |
| `outer_radius` | number | required |  |
| `texture` | [TextureConfig](#textureconfig) | required |  |
| `temperature` | number | required | Highest temperature of the disc in Kelvin, for a `BlackBody` texture. |
| `flux_scale` | number | `1.0` | Multiplier on the emitted light, to match a star field's brightness. |

### `VolumetricDisc`

A disc of glowing, absorbing gas with noise in its density.

| Field | Type | Default | |
|---|---|---|---|
| `inner_radius` | number | required |  |
| `outer_radius` | number | required |  |
| `texture` | [TextureConfig](#textureconfig) | required |  |
| `temperature` | number | required | Highest temperature of the disc in Kelvin, for a `BlackBody` texture. |
| `axis` | 3 × number | none | Axis of the disc; by default the z-axis. |
| `num_octaves` | integer | required | Octaves of the density noise; those too fine for `step_size` are left out. |
| `perlin_seed` | integer | none | Seed of the density noise. |
| `max_steps` | integer | required | Not used any more, but still required. |
| `step_size` | number | required | Distance between samples along the ray. |
| `thickness` | number | required | Scale height of the gas, which thins out as a Gaussian. |
| `density_multiplier` | number | required | Multiplier on the density. |
| `brightness_reference_temperature` | number | none | Optional artistic (T / T_ref)^4 emission weighting. Omit for physical emission. |
| `absorption` | number | required | Absorption per unit of density and length. |
| `scattering` | number | required | Scattering out of the ray per unit of density and length. |
| `noise_scale` | 3 × number | required | Scale of the noise in each direction: larger is finer. |
| `noise_offset` | number | required | Added to the noise before it is cut off at zero: larger leaves fewer gaps. |
| `flux_scale` | number | `1.0` | Multiplier on the emitted light, to match a star field's brightness. |

### `Triangle`

A static, two-sided triangle, flat in its home chart.<br>Scene setup checks every triangle once and warns (never fails) when it deviates from the triangle flat in the Cartesian view by more than `flatness_tolerance` relative to its distance from the origin (on the 3-sphere: from the geodesic triangle, relative to the radius; seams between triangles in different home charts open by about that much), has a vertex near a pole of its home chart, spans more than pi/2 in azimuth, reaches inside the horizon or touches a naked singular disc.

| Field | Type | Default | |
|---|---|---|---|
| `vertices` | 3 × 3 × number | required | Vertices in the Cartesian view. |
| `uvs` | 3 × 2 × number | none | Texture coordinates of the vertices; by default (0, 0), (1, 0) and (0, 1). |
| `home_chart` | [HomeChartConfig](#homechartconfig) | `"Automatic"` |  |
| `texture` | [TextureConfig](#textureconfig) | required |  |
| `temperature` | number | required |  |
| `flatness_tolerance` | number | none | Bound on the relative flatness deviation before scene setup warns; default 1e-4. |

### `TriangleMesh`

The triangles of a Wavefront OBJ file (`v`, `vt` and `f` lines; polygons are split into fans), each one like a `Triangle` with that home chart and material: vertices in the Cartesian view, texture coordinates from `vt` where every corner of a face has one. Scene setup checks them like configured triangles and warns once per check.

| Field | Type | Default | |
|---|---|---|---|
| `path` | string | required | Path of the OBJ file, relative to the working directory. |
| `home_chart` | [HomeChartConfig](#homechartconfig) | `"Automatic"` |  |
| `texture` | [TextureConfig](#textureconfig) | required |  |
| `temperature` | number | required |  |
| `flatness_tolerance` | number | none | Bound on the relative flatness deviation before scene setup warns; default 1e-4. |

## TextureConfig

The colour of a surface.

### `Bitmap`

An image file.

| Field | Type | Default | |
|---|---|---|---|
| `beaming_exponent` | number | required | Exponent of the redshift that scales the brightness; 0 leaves the texture as it is. |
| `path` | string | required | Path of the image, relative to the working directory. |

### `Checker`

A checkerboard.

| Field | Type | Default | |
|---|---|---|---|
| `beaming_exponent` | number | required | Exponent of the redshift that scales the brightness; 0 leaves the texture as it is. |
| `width` | number | required | Number of cells across the texture. |
| `height` | number | required | Number of cells down the texture. |
| `color1` | 3 × integer | required | Red, green and blue of the first colour, 0 to 255. |
| `color2` | 3 × integer | required | Red, green and blue of the second colour, 0 to 255. |

### `BlackBody`

The colour of a black body at the object's temperature, shifted by the redshift.

| Field | Type | Default | |
|---|---|---|---|
| `beaming_exponent` | number | required | Further exponent of the redshift on top of the physical brightness; 0 is physical. |

## HomeChartConfig

The chart a triangle is defined in: its vertices, given in the Cartesian view, span a coordinate-flat triangle in that chart. Prefer Cartesian-like charts (Cartesian, Kerr-Schild) where the geometry has one; in polar charts keep triangles small compared with r.

### `Cartesian`



### `BoyerLindquist`



### `KerrSchild`



### `Automatic`

The chart the integrator uses at the triangle's centroid: the geometry's own chart, or for rotated spherical atlases the rotation that keeps the triangle away from the poles. On the 3-sphere the stereographic chart whose origin is nearer: north inside the unit sphere of the Cartesian view (the equator), south outside.

### `Spherical`

Spherical coordinates whose frame is rotated by `rotation` degrees about the x-axis.

| Field | Type | Default | |
|---|---|---|---|
| `rotation` | number | required |  |

### `StereographicNorth`

Stereographic coordinates of the 3-sphere centred on the north pole, the Cartesian view.

### `StereographicSouth`

Stereographic coordinates centred on the south pole, the inversion of the north ones.

## CameraVelocityConfig

The observer whose view is rendered.

### `StaticObserver`

Static (Killing) observer: at rest relative to infinity. Not defined inside the ergosphere of a spinning hole.

### `Zamo`

Zero angular momentum observer (locally non-rotating frame): co-rotates with frame dragging, exists everywhere outside the horizon.

### `Explicit`

Explicit four-velocity components in the geometry's native chart. Must be future-directed and normalized (u.u = +/-1 per signature).

| Field | Type | Default | |
|---|---|---|---|
| `components` | 4 × number | required |  |

## AdaptiveSamplingConfig

Extra rays for pixels that differ from their neighbours.

| Field | Type | Default | |
|---|---|---|---|
| `enabled` | boolean | `true` | Whether pixels are supersampled at all. |
| `samples_per_axis` | integer | `4` | Number of strata along each pixel axis. The number of additional rays for a selected pixel is `samples_per_axis.pow(2)`. |
| `luminance_contrast_threshold` | number | `0.15` | Relative luminance difference to a neighbour from which a pixel is supersampled. |
| `opacity_contrast_threshold` | number | `0.1` | Opacity difference to a neighbour from which a pixel is supersampled. |
| `minimum_luminance` | number | none | Linear CIE Y floor below which contrast alone does not trigger sampling. `None` (the default) derives it per frame as a small fraction of the 99th-percentile luminance, so it tracks the disc brightness without a scene-specific constant. The derived value is section-relative, so a cropped section render is not byte-identical to the full frame there; set an explicit value for fully deterministic crops. |
| `object_hit_opacity_threshold` | number | `0.5` | Accumulated object opacity required to classify a ray as an object hit. |
| `exclude_background_contrast` | boolean | `true` | When true (default), pairs of `Escaped` (background / see-through) rays are never supersampled on contrast alone. This skips the high-frequency star field. Set false to also anti-alias a bright semi-transparent disc, at the cost of supersampling bright background stars too. |

## StarCatalogConfig

Stars as point sources, from a catalogue.

| Field | Type | Default | |
|---|---|---|---|
| `path` | string | required | Path to the Parquet catalogue produced by `scripts/gaia/download.py`. |
| `flux_scale` | number | `1.0` | Linear multiplier applied to each star's summed flux before it is written to the celestial sphere. Raise it to make the star field brighter relative to the tone-mapping exposure. |
| `winding_spread_threshold` | number | `3.141592653589793` | Winding spread (in radians) across a traced tube's four corners above which the tube is subdivided before gathering stars. A tube whose corners have wound past this much relative angle straddles a caustic (photon ring), where the solid-angle magnification is unreliable, so it is split into four sub-tubes instead. Defaults to π. |
| `max_subdivision_depth` | integer | `6` | Maximum number of subdivision levels for a tube near the photon ring (0 disables subdivision, 1 permits one split). Each split traces five shared samples and creates four children; at most `4^depth` leaves. At the limit, escaped tubes use their finite area ratio and mixed tubes retain the corner-`a` fallback. Invalid areas or failed child rays are reported as render errors. |
| `curved_star_membership` | boolean | `false` | Gather stars against a curved, arc-following tube boundary instead of the flat-quad corners, which fills gaps in the lensed star ring. Costs more near the critical curve, so it is opt-in for ring-heavy scenes. The `--curved-star-membership` CLI flag forces it on regardless of this. |
| `magnification_cap` | number | none | Optional upper bound on a tube's lensing magnification `A/B`. Near a caustic (the photon/Einstein ring) the footprint collapses and the ratio blows up into resolution-dependent fireflies; a cap bounds it. Omit for no cap. |
| `rotation` | [SkyRotationConfig](#skyrotationconfig) | none | Optional rigid rotation of the celestial sphere, so which patch of the catalogue sits behind the hole stops being dictated by where the camera has to stand. Without it, camera position fixes both the inclination to the spin axis and the sky behind, which are unrelated choices. |

## SkyRotationConfig

The rotation that carries catalogue direction `from` onto scene direction `to`, taking the shortest path. Both are read as vectors and normalised, so any scale works; `to` is typically the direction the camera looks along.

| Field | Type | Default | |
|---|---|---|---|
| `from` | 3 × number | required | Direction in the catalogue. |
| `to` | 3 × number | required | Direction in the scene. |
