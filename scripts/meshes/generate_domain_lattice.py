# /// script
# dependencies = ["numpy", "pillow"]
# ///
"""The network that connects the copies of a closed space's fundamental domain.

A rod runs from the centre of the domain to the centre of each face. Each face pairing carries
its face's centre to the centre of the paired face, so the rods join, copy to copy, into one
endless network: the cubic lattice for a cube, a network of five-fold junctions for a
dodecahedron. In the Cartesian view the domain's centre is the origin, and lines through the
origin are geodesics there in all three geometries (flat, stereographic S^3 and the Poincare
ball), so the rods are straight. Rods are ten-sided prisms, which every twist used (a half-turn,
a tenth and three tenths of a turn) maps onto themselves (twenty-sided for a quarter turn), and each opposite pair of faces has
its own colour, so a rod keeps its colour through the wall. A short yellow flag points from the
centre in a direction no gluing preserves: in each copy it shows how that copy is turned.

Hyperbolic space tiled by right-angled dodecahedra (--space right-angled), each face a mirror:
the rods through the mirrors join into the dual honeycomb, cubes with five around each edge
where flat space fits four. The flag is mirrored from copy to copy.

The quaternionic space (--space quaternionic), the 3-sphere modulo Q8, is the spherical
counterpart of the 3-torus: a cube whose 8 copies tile the 3-sphere, opposite faces glued with
a quarter turn. Its rods are twenty-sided, so the quarter turn maps them onto themselves too.

    uv run scripts/meshes/generate_domain_lattice.py --space three-torus  # also half-turn,
                                                                          # poincare, seifert-weber,
                                                                          # quaternionic,
                                                                          # right-angled
"""
import argparse
import math
import os

import numpy as np
from PIL import Image

PHI = (1 + 5 ** 0.5) / 2
SIDES, SEGMENTS = 10, 24
# One colour per pair of opposite faces.
COLOURS = [(235, 80, 60), (90, 210, 90), (80, 140, 245), (240, 170, 60), (190, 100, 230),
           (70, 205, 205)]
FLAG = (250, 230, 90)
FLAG_DIRECTION = np.array([0.62, 0.48, 0.62])


def dodecahedron_axes():
    """The 12 face axes of the dodecahedron as hyperbolic_quotient::dodecahedron_axes (and the
    Poincare space's I*) turns them, one towards +z."""
    axes = []
    for a, b in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
        axes += [(0, a, b / PHI), (a / PHI, 0, b), (a, b / PHI, 0)]
    axes = [np.array(v, float) / np.linalg.norm(v) for v in axes]
    towards = np.array([0, 1, 1 / PHI])
    angle = math.acos(towards[2] / np.linalg.norm(towards))
    c, s = math.cos(angle), math.sin(angle)
    turn = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    return [turn @ v for v in axes]


def scale(space):
    """The length in space of a unit length in the Cartesian view at view radius r, in units of
    R: 2 / (1 + r^2) for the stereographic S^3, 2 / (1 - r^2) for the Poincare ball."""
    if space in ("poincare", "quaternionic"):
        return lambda r: 2 / (1 + r * r)
    if space in ("seifert-weber", "right-angled"):
        return lambda r: 2 / (1 - r * r)
    return lambda r: 1.0


def wall(space, reach):
    """The wall through a face centre at view radius `reach`, as the distance from the domain's
    centre along the axis to the wall at a distance from the axis, or None where the wall is a
    plane or bends away from the centre. On the 3-sphere a wall is half of a great 2-sphere,
    in the view a sphere of radius rho centred at -m along the axis, with m^2 = rho^2 - 1 and
    rho - m = reach; off the axis it comes nearer the centre, so a rod ending across the axis
    would reach past it."""
    if space not in ("poincare", "quaternionic"):
        return None
    m = (1 - reach * reach) / (2 * reach)
    rho = reach + m
    return lambda lateral: math.sqrt(rho * rho - lateral * lateral) - m


def faces(space):
    """The face centres in the Cartesian view, and the rod radius in space (in the Cartesian
    view at its centre for flat space)."""
    if space in ("three-torus", "half-turn"):
        half = 2.0  # the cube of side 4
        axes = [s * np.eye(3)[i] for i in range(3) for s in (1, -1)]
        return [half * a for a in axes], 0.05, half
    if space == "quaternionic":
        # The cube of inradius pi R / 4, facing the axes.
        reach = math.tan(math.pi / 8)
        axes = [s * np.eye(3)[i] for i in range(3) for s in (1, -1)]
        return [reach * a for a in axes], 0.025 * reach * scale(space)(reach), reach
    axes = dodecahedron_axes()
    if space == "poincare":
        # Inradius pi R / 10 on the 3-sphere; the stereographic radius of a point at angle chi
        # from the north pole is tan(chi / 2), in units of R.
        reach = math.tan(math.pi / 20)
    else:
        # Seifert-Weber: inradius acosh(sqrt((1 + cos 72) / (1 - 1/sqrt 5))) R, the right-angled
        # dodecahedron the same with cos 90; the Poincare ball radius of a point at distance d
        # from the origin is tanh(d / 2R).
        dihedral = math.pi / 2 if space == "right-angled" else 2 * math.pi / 5
        inradius = math.acosh(math.sqrt((1 + math.cos(dihedral)) / (1 - 1 / 5 ** 0.5)))
        reach = math.tanh(inradius / 2)
    # A rod as thick in space as it looks at the face: 3% of the face's view radius there.
    return [reach * a for a in axes], 0.03 * reach * scale(space)(reach), reach


def prism(start, end, radius, scale, sides=SIDES, wall=None):
    """A prism of `sides` sides from start to end, `radius` thick in space: in the view, where `scale`
    at the view radius converts view lengths to lengths in space, it narrows where the view is
    stretched. With `wall`, the distance along the prism to the wall at a distance from its axis,
    the end ring lies on the wall instead of across the axis at `end`. Vertices, texture
    coordinates (u around, v along) and faces."""
    axis = end - start
    length = np.linalg.norm(axis)
    w = axis / length
    helper = np.array([0.0, 0.0, 1.0]) if abs(w[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(w, helper)
    u /= np.linalg.norm(u)
    v = np.cross(w, u)
    verts, uvs, tris = [], [], []
    n = sides + 1
    for j in range(SEGMENTS + 1):
        s = j / SEGMENTS
        centre = start + s * axis
        r = radius / scale(np.linalg.norm(centre))
        for k in range(n):
            a = 2 * math.pi * k / sides
            point = centre + r * (math.cos(a) * u + math.sin(a) * v)
            if wall is not None and j == SEGMENTS:
                point += (wall(r) - length) * w
            verts.append(point)
            uvs.append((k / sides, s))
    for j in range(SEGMENTS):
        for k in range(sides):
            i0, i1 = j * n + k, j * n + k + 1
            i2, i3 = (j + 1) * n + k + 1, (j + 1) * n + k
            tris += [(i0, i1, i2), (i0, i2, i3)]
    return verts, uvs, tris


def write_obj(path, parts):
    lines, offset = [], 0
    for verts, uvs, tris in parts:
        lines += ["v %.9f %.9f %.9f" % tuple(p) for p in verts]
        lines += ["vt %.6f %.6f" % uv for uv in uvs]
        lines += ["f %d/%d %d/%d %d/%d" % (a + offset + 1, a + offset + 1, b + offset + 1,
                                           b + offset + 1, c + offset + 1, c + offset + 1)
                  for a, b, c in tris]
        offset += len(verts)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def texture(path, colour, bands, sides=SIDES, w=160, h=512):
    """Each facet lighter in the middle than at its edges, so the same under a turn by a
    facet; dark bands at the given fractions of the length."""
    u = (np.arange(w) + 0.5) / w
    v = (np.arange(h) + 0.5) / h
    facet = (u * sides) % 1
    shade = 0.6 + 0.4 * np.sin(math.pi * facet)
    along = np.ones(h)
    for b in bands:
        along = np.where(np.abs(v - b) < 0.012, 0.35, along)
    img = np.outer(along, shade)[..., None] * np.array(colour) / 255
    Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).save(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--space", required=True,
                        choices=["three-torus", "half-turn", "poincare", "seifert-weber",
                                 "quaternionic", "right-angled"])
    args = parser.parse_args()
    out = f"resources/{args.space}-lattice"
    os.makedirs(out, exist_ok=True)
    centres, radius, reach = faces(args.space)
    stretch = scale(args.space)
    sides = 20 if args.space == "quaternionic" else SIDES
    ends = wall(args.space, reach)
    origin = np.zeros(3)
    # Faces in opposite pairs: the pair of face i is the face with the opposite centre.
    pairs = []
    for i, c in enumerate(centres):
        j = min(range(len(centres)), key=lambda k: np.linalg.norm(centres[k] + c))
        if i < j:
            pairs.append((i, j))
    for p, (i, j) in enumerate(pairs):
        write_obj(f"{out}/rods-{p}.obj",
                  [prism(origin, centres[i], radius, stretch, sides, ends),
                   prism(origin, centres[j], radius, stretch, sides, ends)])
        # A band halfway out, and one at the wall where the rod continues into the next copy.
        texture(f"{out}/rods-{p}.png", COLOURS[p % len(COLOURS)], [0.5, 0.995], sides)
    flag = FLAG_DIRECTION / np.linalg.norm(FLAG_DIRECTION)
    write_obj(f"{out}/flag.obj", [prism(origin, 0.45 * reach * flag, 1.6 * radius, stretch, sides)])
    texture(f"{out}/flag.png", FLAG, [], sides)
    print(f"{out}: {len(pairs)} rod pairs to faces at {reach:.6f}, rod radius {radius:.6f} in space")


if __name__ == "__main__":
    main()
