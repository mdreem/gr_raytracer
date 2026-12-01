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
a tenth and three tenths of a turn) maps onto themselves, and each opposite pair of faces has
its own colour, so a rod keeps its colour through the wall. A short yellow flag points from the
centre in a direction no gluing preserves: in each copy it shows how that copy is turned.

The 3-sphere itself has no walls, so for it (--space s3) the whole network is drawn: S^3 tiled
by the 8 cubes of the tesseract, centred on the unit quaternions +-1, +-i, +-j, +-k (the group
Q8, which carries the cube at 1 onto each of the others by left multiplication, as the Poincare
space's group carries its dodecahedra). The rods run along great circles, so they close up: six
loops of four cubes each, one colour per loop. Each cube's rods and flag are dimmed by
`--fade` for every wall between it and the cube the camera is in, as wrap_fade dims the copies
in the closed spaces. The camera is at the origin of the view, and the hub of its cube where
the flat lattice scenes' camera sees its hub (the camera 0.89 of the way to a face, along
(1, -0.7, -1.3) from the hub), so the same view direction shows it: everything is in the view of a 3-sphere of
radius 1, with no point of the network at the camera's antipode, which is at infinity.

    uv run scripts/meshes/generate_domain_lattice.py --space three-torus  # also half-turn,
                                                                          # poincare, seifert-weber, s3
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
    if space == "poincare":
        return lambda r: 2 / (1 + r * r)
    if space == "seifert-weber":
        return lambda r: 2 / (1 - r * r)
    return lambda r: 1.0


def faces(space):
    """The face centres in the Cartesian view, and the rod radius in space (in the Cartesian
    view at its centre for flat space)."""
    if space in ("three-torus", "half-turn"):
        half = 2.0  # the cube of side 4
        axes = [s * np.eye(3)[i] for i in range(3) for s in (1, -1)]
        return [half * a for a in axes], 0.05, half
    axes = dodecahedron_axes()
    if space == "poincare":
        # Inradius pi R / 10 on the 3-sphere; the stereographic radius of a point at angle chi
        # from the north pole is tan(chi / 2), in units of R.
        reach = math.tan(math.pi / 20)
    else:
        # Seifert-Weber: inradius acosh(sqrt((1 + cos 72) / (1 - 1/sqrt 5))) R; the Poincare
        # ball radius of a point at distance d from the origin is tanh(d / 2R).
        inradius = math.acosh(math.sqrt((1 + math.cos(2 * math.pi / 5)) / (1 - 1 / 5 ** 0.5)))
        reach = math.tanh(inradius / 2)
    # A rod as thick in space as it looks at the face: 3% of the face's view radius there.
    return [reach * a for a in axes], 0.03 * reach * scale(space)(reach), reach


def prism(start, end, radius, scale):
    """A ten-sided prism from start to end, `radius` thick in space: in the view, where `scale`
    at the view radius converts view lengths to lengths in space, it narrows where the view is
    stretched. Vertices, texture coordinates (u around, v along) and faces."""
    axis = end - start
    length = np.linalg.norm(axis)
    w = axis / length
    helper = np.array([0.0, 0.0, 1.0]) if abs(w[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(w, helper)
    u /= np.linalg.norm(u)
    v = np.cross(w, u)
    verts, uvs, tris = [], [], []
    n = SIDES + 1
    for j in range(SEGMENTS + 1):
        s = j / SEGMENTS
        centre = start + s * axis
        r = radius / scale(np.linalg.norm(centre))
        for k in range(n):
            a = 2 * math.pi * k / SIDES
            verts.append(centre + r * (math.cos(a) * u + math.sin(a) * v))
            uvs.append((k / SIDES, s))
    for j in range(SEGMENTS):
        for k in range(SIDES):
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


def texture(path, colour, bands, w=160, h=512):
    """Each facet lighter in the middle than at its edges, so the same under a turn by a
    facet; dark bands at the given fractions of the length."""
    u = (np.arange(w) + 0.5) / w
    v = (np.arange(h) + 0.5) / h
    facet = (u * SIDES) % 1
    shade = 0.6 + 0.4 * np.sin(math.pi * facet)
    along = np.ones(h)
    for b in bands:
        along = np.where(np.abs(v - b) < 0.012, 0.35, along)
    img = np.outer(along, shade)[..., None] * np.array(colour) / 255
    Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).save(path)


def qmul(a, b):
    """Quaternion products a b, (w, x, y, z), broadcast over leading axes."""
    w1, x1, y1, z1 = np.moveaxis(a, -1, 0)
    w2, x2, y2, z2 = np.moveaxis(b, -1, 0)
    return np.stack([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2],
                    axis=-1)


def tube(start, end, radius, segments=2 * SEGMENTS):
    """A ten-sided tube of geodesic radius `radius` around the great-circle arc from the unit
    quaternion start to end, as points of the 3-sphere: vertices, texture coordinates and
    faces as prism's. The arcs bend in the view, so they take more segments than the straight
    rods to pass the renderer's flatness check."""
    angle = math.acos(np.clip(start @ end, -1, 1))
    tangent = end - (start @ end) * start
    tangent /= np.linalg.norm(tangent)
    # Two directions normal to the arc's plane, the same all along it.
    normals = []
    for e in np.eye(4):
        n = e - (e @ start) * start - (e @ tangent) * tangent
        for m in normals:
            n -= (n @ m) * m
        if np.linalg.norm(n) > 1e-6:
            normals.append(n / np.linalg.norm(n))
    n1, n2 = normals[:2]
    verts, uvs, tris = [], [], []
    n = SIDES + 1
    for j in range(segments + 1):
        s = j / segments
        centre = math.cos(s * angle) * start + math.sin(s * angle) * tangent
        for k in range(n):
            a = 2 * math.pi * k / SIDES
            offset = math.cos(a) * n1 + math.sin(a) * n2
            verts.append(math.cos(radius) * centre + math.sin(radius) * offset)
            uvs.append((k / SIDES, s))
    for j in range(segments):
        for k in range(SIDES):
            i0, i1 = j * n + k, j * n + k + 1
            i2, i3 = (j + 1) * n + k + 1, (j + 1) * n + k
            tris += [(i0, i1, i2), (i0, i2, i3)]
    return np.array(verts), uvs, tris


def s3_lattice(out, fade):
    """The tesseract's network on the 3-sphere of radius 1 (see the module notes)."""
    units = np.eye(4)
    cells = [s * units[i] for i in range(4) for s in (1, -1)]
    inradius = math.pi / 4
    radius = 0.025 * inradius  # as the flat lattice: 0.05 for faces 2 from the centre
    # The camera where the flat scenes have it from their hub, at exp(chi d); the transvection
    # q -> a q a along the geodesic through both carries it to 1, the view's origin, and moves
    # directions there as the flat camera sees them.
    d = np.array([1.0, -0.7, -1.3])
    d /= np.linalg.norm(d)
    chi = 0.89 * inradius
    a = np.concatenate([[math.cos(chi / 2)], -math.sin(chi / 2) * d])
    def view(points):
        q = qmul(qmul(a, points), a)
        return q[..., 1:] / (1 + q[..., :1])
    def steps(cell):
        return 0 if cell[0] > 0.5 else 2 if cell[0] < -0.5 else 1
    parts = {}
    for cell in cells:
        for other in cells:
            if abs(cell @ other) > 0.5:
                continue  # the same cell or its antipode
            plane = tuple(sorted((int(np.argmax(np.abs(cell))), int(np.argmax(np.abs(other))))))
            face = (cell + other) / math.sqrt(2)
            parts.setdefault((plane, steps(cell)), []).append(tube(cell, face, radius))
        flag = qmul(cell, np.concatenate([[0.0], FLAG_DIRECTION / np.linalg.norm(FLAG_DIRECTION)]))
        tip = math.cos(0.45 * inradius) * cell + math.sin(0.45 * inradius) * flag
        parts.setdefault(("flag", steps(cell)), []).append(tube(cell, tip, 1.6 * radius))
    planes = sorted({key[0] for key in parts if key[0] != "flag"})
    furthest = 0.0
    names = []
    for (kind, step), tubes in sorted(parts.items(), key=lambda kv: str(kv[0])):
        name = "flag" if kind == "flag" else f"rods-{planes.index(kind)}"
        name += f"-{step}"
        meshes = [(view(v), uv, t) for v, uv, t in tubes]
        furthest = max(furthest, max(np.linalg.norm(m[0], axis=1).max() for m in meshes))
        write_obj(f"{out}/{name}.obj", meshes)
        colour = FLAG if kind == "flag" else COLOURS[planes.index(kind)]
        colour = tuple(c * fade ** step for c in colour)
        texture(f"{out}/{name}.png", colour, [] if kind == "flag" else [0.5, 0.995])
        names.append(name)
    print(f"{out}: {', '.join(names)}; rod radius {radius:.6f} R, furthest vertex at view "
          f"radius {furthest:.1f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--space", required=True,
                        choices=["three-torus", "half-turn", "poincare", "seifert-weber", "s3"])
    parser.add_argument("--fade", type=float, default=0.85,
                        help="s3 only: the dimming per wall, as the scenes' wrap_fade")
    args = parser.parse_args()
    out = f"resources/{args.space}-lattice"
    os.makedirs(out, exist_ok=True)
    if args.space == "s3":
        s3_lattice(out, args.fade)
        return
    centres, radius, reach = faces(args.space)
    stretch = scale(args.space)
    origin = np.zeros(3)
    # Faces in opposite pairs: the pair of face i is the face with the opposite centre.
    pairs = []
    for i, c in enumerate(centres):
        j = min(range(len(centres)), key=lambda k: np.linalg.norm(centres[k] + c))
        if i < j:
            pairs.append((i, j))
    for p, (i, j) in enumerate(pairs):
        write_obj(f"{out}/rods-{p}.obj",
                  [prism(origin, centres[i], radius, stretch), prism(origin, centres[j], radius, stretch)])
        # A band halfway out, and one at the wall where the rod continues into the next copy.
        texture(f"{out}/rods-{p}.png", COLOURS[p % len(COLOURS)], [0.5, 0.995])
    flag = FLAG_DIRECTION / np.linalg.norm(FLAG_DIRECTION)
    write_obj(f"{out}/flag.obj", [prism(origin, 0.45 * reach * flag, 1.6 * radius, stretch)])
    texture(f"{out}/flag.png", FLAG, [])
    print(f"{out}: {len(pairs)} rod pairs to faces at {reach:.6f}, rod radius {radius:.6f} in space")


if __name__ == "__main__":
    main()
