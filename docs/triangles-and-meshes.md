# Triangles, Meshes, and the Character Model

`gr_raytracer` supports `Triangle` and `TriangleMesh` (Wavefront OBJ) primitives in curved and non-Euclidean spacetimes.

## `Triangle` home charts and flatness checks

A `Triangle` is flat in its home chart (`home_chart`, by default the integrator's chart at its centroid), with vertices given in the Cartesian view; see [`scene-definitions/kerr-triangles.toml`](../scene-definitions/kerr-triangles.toml).

Name a home chart explicitly where the default chart degenerates: Boyer–Lindquist has no rotated chart, so a triangle near the spin axis of `KerrBL` needs `home_chart = "KerrSchild"` (see [`scene-definitions/kerr-bl-triangles.toml`](../scene-definitions/kerr-bl-triangles.toml)).

Scene setup checks every triangle once and warns, without failing, about triangles that:
- bend away from the Cartesian flat triangle by more than `flatness_tolerance` (default `1e-4`, relative to their distance from the origin; seams between triangles in different home charts open by up to the sum of two such deviations),
- have a vertex near a pole of their home chart,
- span more than π/2 in azimuth,
- reach inside the horizon, or
- touch the singular disc of over-extremal Kerr.

Kerr–Schild and Cartesian home charts are exactly flat in the Cartesian view. On the 3-sphere (`HyperSphere`), which has no flat triangles, the reference is the geodesic triangle through the vertices, and the deviation is relative to the radius.

## `TriangleMesh` (Wavefront OBJ)

A `TriangleMesh` reads the `v`, `vt`, and `f` lines of an OBJ file and treats each triangle like a `Triangle`.

## The self-portrait character rig

The non-Euclidean self-portrait scenes share one character, modelled in Blender by `scripts/meshes/blender/character.py`: a stylised figure 1.75 m and 7.3 heads tall in a striped short-sleeved shirt, trousers, and shoes, with a closed head (brow, eye sockets and eyes, nose, cheeks, chin, ears) under an auburn hair cap whose strands spiral out of a crown whorl on the upper back, the eyes set deep enough that nothing of them shows past the head from behind.

Its parts (body and clothes from skin-modifier skeletons, smoothed by subdivision) are written as one OBJ per material to `resources/character/`, in a frame whose origin is the camera point: on the face's midline at eye height, 1 cm in front of the nose tip, so that rays from the eye start outside every mesh. `scripts/meshes/generate_s3_self_portrait.py` draws the textures, sets the character on a planet in each space, and maps it into the space's Cartesian view.

```sh
/Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup -P scripts/meshes/blender/character.py
uv run scripts/meshes/generate_s3_self_portrait.py --space s3   # also flat, poincare, hyperbolic, seifert-weber, sheet
```

`scene-definitions/character-sheet.toml` shows the character alone in Euclidean space, centred on the origin at mid-height, facing `+z` with up `-y`. Six views fill 85% of the frame's height (from above, where the head comes close, 85% of the height and 70% of the width, shoulders and arms), and two close-ups of the head, front and back, show the face and the hair at about 0.5 mm per pixel:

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

In Euclidean space `--theta=0` looks at the origin from anywhere; `--psi` then rolls the view. The front and back cameras sit 0.1 mm off the z-axis, where the Euclidean camera's frame is undefined; the close-ups look at the head's centre, 0.75 m above the origin.
