# Non-Euclidean and Closed Universes

In addition to black-hole spacetimes, `gr_raytracer` implements constant-curvature 3-manifolds and their discrete quotients: `HyperSphere` ($S^3$), `FlatQuotient` ($T^3$, half-turn, mirror-flip), `SphericalQuotient` (Poincaré dodecahedral, quaternionic, lens spaces), `Hyperbolic` ($H^3$), and `HyperbolicQuotient` (Seifert–Weber space and right-angled dodecahedral honeycombs).

For mesh and character-rig details shared by the self-portrait scenes, see [Triangles, Meshes, and the Character Model](./triangles-and-meshes.md).

## Inside the 600-cell (3-sphere, `HyperSphere`)

The `HyperSphere` geometry is the static closed universe $\mathbb{R} \times S^3$ of radius `radius`. Its Cartesian view (camera position, triangle vertices) is the north stereographic chart in units of the radius: the origin is the north pole, the unit sphere the equator, and the point at distance `chi` from the north pole in direction `n` is at `tan(chi / 2R) n`; the south pole is at infinity. Light runs along great circles, so everything the camera sees reappears magnified around the antipode, and a ray that hits nothing returns to the camera after a distance of `2 pi R` and shows black.

`scene-definitions/s3-600-cell.toml` puts the camera at the centre of one of the 600 tetrahedral cells of the 600-cell, the regular polytope that tiles $S^3$, drawn as a wireframe of glowing edges with faintly tinted faces. Generate the mesh first (572,380 triangles, ~35 MB, git-ignored):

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
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9553 --phi=0 --config-file scene-definitions/s3-600-cell.toml render --filename=600-cell-edge.hdr
```

## The back of your own head (3-sphere)

`scene-definitions/s3-self-portrait.toml` puts the camera at the eye of the character standing on a small planet in $S^3$. Every ray returns to the eye from behind after `2 pi R`, so the view is a point reflection of what is behind you: ahead, the back of your head fills the middle, the hair upside down with the crown towards the bottom, the neck and ears around it, and above them the far side of the planet, reached by rays that rise more than the horizon's dip; the ground ahead is at the bottom. Looking straight down you see your chest. The meshes and textures are committed; `scripts/meshes/generate_s3_self_portrait.py` regenerates them and with `--map` previews a view's layout.

```sh
# Ahead.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/s3-self-portrait.toml render --filename=self-portrait-forward.hdr
# Up 30 degrees: the planet overhead.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.5236 --phi=-1.5708 --psi=1.5708 --config-file scene-definitions/s3-self-portrait.toml render --filename=self-portrait-up.hdr
# Ahead, rolled by 180 degrees: the head upright, the planet below it and the ground above.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --psi=3.1416 --config-file scene-definitions/s3-self-portrait.toml render --filename=self-portrait-upright.hdr
```

## Flat closed universes (`FlatQuotient`: 3-torus, half-turn space, mirror-flip)

The `FlatQuotient` geometry is flat space closed up: a cube of side `size` centred at `centre`, whose opposite faces are glued, so that a ray leaving through one face comes back in through the opposite one. The x and y faces are glued by translation; `kind` says how the z faces are: `ThreeTorus` by translation too, `HalfTurn` with a half-turn about the z-axis through the centre (the half-turn space, orientable; a ray along z comes back to its start after two cubes), `MirrorFlip` with the reflection `x -> -x` (non-orientable). The integrator keeps rays in the cube, carrying them across the walls, and objects inside it are seen in every copy of the cube that tiles space. Rays travel `max_distance` (default eight cube sides); one that has hit nothing by then shows black. Scene setup warns about objects reaching outside the cube, whose copies a ray could miss near the cube's edges; the camera must be inside it.

`scene-definitions/three-torus-self-portrait.toml` puts the character on a smaller planet in the middle of a cube of side 4, the camera at its eye. Ahead you see the back of your own head at distance 4, your body and planet below it, the planet of the copy above at the top, and the lattice of copies receding; turned to the right and up, the copy beside you at the edge. `scene-definitions/half-turn-self-portrait.toml` glues the faces ahead and behind with a half-turn: the copy ahead hangs upside down below its planet, straight ahead, and the upright back of your head is two cubes away. `scripts/meshes/generate_s3_self_portrait.py --space flat` regenerates the meshes and with `--map` previews a view's layout, which object in which copy each ray hits.

```sh
# Ahead (forward +z, image up -y).
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=3.1416 --phi=0 --psi=1.5708 --config-file scene-definitions/three-torus-self-portrait.toml render --filename=three-torus-forward.hdr
# 50 degrees right and 15 up.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=2.2407 --phi=-1.9073 --psi=-0.2139 --config-file scene-definitions/three-torus-self-portrait.toml render --filename=three-torus-diagonal.hdr
# The same two views in the half-turn space.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=3.1416 --phi=0 --psi=1.5708 --config-file scene-definitions/half-turn-self-portrait.toml render --filename=half-turn-forward.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=2.2407 --phi=-1.9073 --psi=-0.2139 --config-file scene-definitions/half-turn-self-portrait.toml render --filename=half-turn-diagonal.hdr
```

## Poincaré dodecahedral space (`SphericalQuotient`)

The `SphericalQuotient` geometry is $\mathbb{R} \times S^3$ of radius `radius`, as `HyperSphere`, modulo a finite group of unit quaternions acting by left multiplication: `PoincareDodecahedral` the binary icosahedral group $I^*$ (the 120 vertices of the 600-cell), `Quaternionic` the quaternion group $Q_8$, `{ Lens = { p = 5 } }` the cyclic group of the lens space $L(p, 1)$. The fundamental domain is the group's Dirichlet domain around the north pole, the origin of the Cartesian view: for $I^*$ a regular spherical dodecahedron of inradius `pi R / 10`, one face facing `+z`, opposite faces glued with a tenth of a turn (for $Q_8$ a cube, glued with a quarter turn). As in the flat case, rays are kept in the domain and objects inside it are seen in all copies. Where the group contains `-1`, as $I^*$ does, every ray is back where it started after `pi R`, which is the default `max_distance`.

`scene-definitions/poincare-self-portrait.toml` puts the camera at the eye of the character on a smaller planet at the centre of the dodecahedron (radius 10). Ahead, through the face facing `+z`, the back of your own head is `pi R / 5` away, turned by 36 degrees; around it the copies across the other faces and further rings of copies; and a ray that misses them all comes back into your eye from behind, so the back of your own head, magnified, fills the background. `scripts/meshes/generate_s3_self_portrait.py --space poincare` regenerates the meshes and with `--map` previews which object in which ring of copies each ray hits.

```sh
# Ahead (forward +z, image up -y).
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/poincare-self-portrait.toml render --filename=poincare-forward.hdr
# 50 degrees right and 15 up.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9009 --phi=-0.3365 --psi=0.2139 --config-file scene-definitions/poincare-self-portrait.toml render --filename=poincare-diagonal.hdr
```

## Hyperbolic space and the Seifert–Weber space (`Hyperbolic`, `HyperbolicQuotient`)

The `Hyperbolic` geometry is the static universe $\mathbb{R} \times H^3$ with curvature radius `radius`, in the Poincaré ball: the Cartesian view (camera position, vertices) is the unit ball, its boundary the sphere at infinity, and the point at distance `d` from the origin in direction `n` is at `tanh(d / 2R) n`. Light runs along diameters and circular arcs meeting the unit sphere at right angles. Rays escape once they are `escape_distance` (default 20, in units of $R$; it replaces `--max-radius`) from the origin and show the celestial texture at the point at infinity they head for. Objects shrink exponentially with distance: a ball of radius $r$ at distance $d$ has apparent angular radius $\alpha$ with $\sin \alpha = \sinh(r / R) / \sinh(d / R)$.

`scene-definitions/hyperbolic-planets.toml` puts the camera at the eye of the character, on a planet below, with four planets of radius `0.3 R` at 1, 2, 3, and 4 $R$ ahead along the horizon, against the sky: their angular radii are 15.0°, 4.8°, 1.7°, and 0.64°, against 17.5°, 8.6°, 5.7°, and 4.3° in flat space.

The `HyperbolicQuotient` geometry closes hyperbolic space up; `SeifertWeber` is the regular hyperbolic dodecahedron with dihedral angles of 72° (inradius `0.9964 R`, five around each edge), opposite faces glued with three tenths of a turn, one face facing `+z`. `scene-definitions/seifert-weber-self-portrait.toml` puts a planet of `0.45 R` at the centre of the dodecahedron and the figure on top, the camera at its eye; its copies tile hyperbolic space, smaller and smaller. Rays travel `max_distance`, by default `12 R`: copies shrink and neighbouring rays separate like $e^d$, so beyond that the image is sub-pixel and no longer converges; about half the rays hit nothing by then and show black. A ray costs about 4 microseconds per $R$ on one core. `scripts/meshes/generate_s3_self_portrait.py --space hyperbolic` and `--space seifert-weber` regenerate the meshes, the latter with `--map` to preview a view.

```sh
# The planets: ahead (forward +z, image up -y), and 50 degrees right and 15 up.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --config-file scene-definitions/hyperbolic-planets.toml render --filename=hyperbolic-planets-forward.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,0,0 --theta=0.9009 --phi=-0.3365 --psi=0.2139 --config-file scene-definitions/hyperbolic-planets.toml render --filename=hyperbolic-planets-diagonal.hdr
# The Seifert-Weber space, from the eye above the planet.
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.393344,0 --config-file scene-definitions/seifert-weber-self-portrait.toml render --filename=seifert-weber-forward.hdr
gr_raytracer --width=640 --height=640 --max-steps=2000 --epsilon=1e-9 --verify-accuracy=1000 --camera-position=0,-0.393344,0 --theta=0.9009 --phi=-0.3365 --psi=0.2139 --config-file scene-definitions/seifert-weber-self-portrait.toml render --filename=seifert-weber-diagonal.hdr
```

## Right-angled dodecahedra and a hyperbolic floor

`RightAngledDodecahedra` is the regular hyperbolic dodecahedron with dihedral angles of 90° (inradius `0.8085 R`, edges `1.0613 R`) with every face a mirror: its mirror images are the cells of the honeycomb `{5,3,4}`, eight around each vertex, as cubes tile flat space; in flat space a dodecahedron's faces meet at 116.6° and dodecahedra leave gaps. `scene-definitions/right-angled-honeycomb.toml` draws the cell's edges and vertices, each cell holding only the quarter of each edge tube and the eighth of each vertex ball between its mirrors, so no surface lies in two copies at once (`scripts/meshes/generate_right_angled_honeycomb.py`). `scene-definitions/right-angled-lattice.toml` puts rods from the cell's centre through its faces: they form the dual honeycomb `{4,3,5}` of cubes, five around each edge where flat space has four (`scripts/meshes/generate_domain_lattice.py --space right-angled`).

`scene-definitions/hyperbolic-floor.toml` stands the figure on the plane `y = 0` of `Hyperbolic`, tiled by right-angled pentagons, four around each vertex, with copies of the figure 1.3 to 4.8 $R$ along the floor. The plane is a flat disc in the Poincaré ball; seen from above it the floor's edge lies below the horizon, and from higher up the whole endless floor is a disc in the sky. `scripts/meshes/generate_hyperbolic_floor.py` regenerates its meshes and textures (about 65 MB, not checked in).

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
