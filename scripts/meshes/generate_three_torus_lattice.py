# /// script
# dependencies = ["numpy", "pillow"]
# ///
"""The edges of a 3-torus's cube, as three rods through the centre of the fundamental domain.

The cube of side `SIZE` centred on the origin, with opposite faces glued, tiles space; the
edges of the tiling are the lines x = y = 0 (mod SIZE) and so on. Shifted by half a cube,
those are the three axes through the origin, so one rod per axis, running wall to wall,
gives every edge of every copy. Writes one OBJ per axis (8-sided prisms, u around, v along)
and a texture with soft shading around the rod and a dark band every quarter side.

    uv run scripts/meshes/generate_three_torus_lattice.py
"""
import numpy as np
from PIL import Image

SIZE, RADIUS, SIDES, SEGMENTS = 4.0, 0.05, 8, 16
OUT = "resources/three-torus-lattice"
COLOURS = {"x": (235, 80, 60), "y": (90, 210, 90), "z": (80, 140, 245)}

def rod(axis):
    a = "xyz".index(axis)
    b, c = [i for i in range(3) if i != a]
    half = SIZE / 2 + 1e-6
    lines = []
    for j in range(SEGMENTS + 1):
        s = -half + 2 * half * j / SEGMENTS
        for k in range(SIDES + 1):
            phi = 2 * np.pi * k / SIDES
            p = [0.0] * 3
            p[a], p[b], p[c] = s, RADIUS * np.cos(phi), RADIUS * np.sin(phi)
            lines.append("v %.7f %.7f %.7f" % tuple(p))
            lines.append("vt %.6f %.6f" % (k / SIDES, j / SEGMENTS))
    n = SIDES + 1
    for j in range(SEGMENTS):
        for k in range(SIDES):
            i0, i1, i2, i3 = j * n + k + 1, j * n + k + 2, (j + 1) * n + k + 2, (j + 1) * n + k + 1
            lines.append(f"f {i0}/{i0} {i1}/{i1} {i2}/{i2}")
            lines.append(f"f {i0}/{i0} {i2}/{i2} {i3}/{i3}")
    open(f"{OUT}/rod-{axis}.obj", "w").write("\n".join(lines) + "\n")

def texture(axis, w=64, h=512):
    u = (np.arange(w) + 0.5) / w
    v = (np.arange(h) + 0.5) / h
    shade = 0.55 + 0.45 * np.cos(2 * np.pi * (u - 0.125)) ** 2  # brighter on two opposite sides
    band = np.where(np.abs(((v * 4) % 1) - 0.5) > 0.47, 0.35, 1.0)  # quarter-side marks
    img = np.outer(band, shade)[..., None] * np.array(COLOURS[axis]) / 255
    Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).save(f"{OUT}/rod-{axis}.png")

for axis in "xyz":
    rod(axis); texture(axis)
