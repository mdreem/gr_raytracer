# /// script
# dependencies = ["numpy", "pillow"]
# ///
"""The edges of the right-angled dodecahedron, for hyperbolic space tiled by its mirror images.

The regular hyperbolic dodecahedron with dihedral angles of 90 degrees tiles hyperbolic space,
eight around each vertex, as cubes tile flat space; HyperbolicQuotient's RightAngledDodecahedra
makes each face a mirror, so its copies are the cells of the honeycomb {5,3,4}. This draws the
cell's 30 edges as tubes of constant radius in space, and a ball at each of its 20 vertices.

An edge is shared by four cells and a vertex by eight, and each cell holds only its share: the
quarter of the tube between the two mirrors through the edge, which meet at right angles, and
the eighth of the ball between the three mirrors through the vertex. The mirror images make
up the rest, so no surface lies in two copies at once; whole tubes would be hit in one copy or
the next depending on where a step happens to end, and their copies dimmed differently.

Edges are geodesics, in the Poincare ball circular arcs meeting the unit sphere at right angles:
they are sampled along the hyperboloid and mapped into the ball, and the tube's radius in the
view shrinks with the conformal factor, (1 - |x|^2) / 2 per unit of length.

    uv run scripts/meshes/generate_right_angled_honeycomb.py
"""
import itertools
import math
import os

import numpy as np
from PIL import Image

PHI = (1 + 5 ** 0.5) / 2
TUBE, BALL = 0.035, 0.07  # radii in space, in units of R
SIDES, SEGMENTS = 12, 64
EDGE = (245, 185, 70)
VERTEX = (120, 220, 245)


def dodecahedron_axes():
    """The 12 face axes as hyperbolic_quotient::dodecahedron_axes turns them, one towards +z."""
    axes = []
    for a, b in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
        axes += [(0, a, b / PHI), (a / PHI, 0, b), (a, b / PHI, 0)]
    axes = [np.array(v, float) / np.linalg.norm(v) for v in axes]
    towards = np.array([0, 1, 1 / PHI])
    angle = math.acos(towards[2] / np.linalg.norm(towards))
    c, s = math.cos(angle), math.sin(angle)
    turn = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    return [turn @ v for v in axes]


def minkowski(a, b):
    """<a, b> = -a_0 b_0 + a . b on the hyperboloid X_0^2 - |X|^2 = 1."""
    return -a[0] * b[0] + a[1:] @ b[1:]


def to_ball(x):
    return x[..., 1:] / (1 + x[..., :1])


def geodesic(a, b, n):
    """n + 1 points from a to b, evenly spaced along the geodesic."""
    length = math.acosh(-minkowski(a, b))
    t = np.linspace(0, 1, n + 1)[:, None]
    return (np.sinh((1 - t) * length) * a + np.sinh(t * length) * b) / math.sinh(length)


def boost(point):
    """The isometry along the line through the origin and `point` that takes the origin there."""
    direction = point[1:] / np.linalg.norm(point[1:])
    rapidity = math.acosh(point[0])
    m = np.eye(4)
    c, s = math.cosh(rapidity), math.sinh(rapidity)
    m[0, 0] = c
    m[0, 1:] = s * direction
    m[1:, 0] = s * direction
    m[1:, 1:] += (c - 1) * np.outer(direction, direction)
    return m


INRADIUS = math.acosh(math.sqrt(1 / (1 - 1 / 5 ** 0.5)))


def to_hyperboloid(x):
    s = x @ x
    return np.concatenate([[(1 + s) / (1 - s)], 2 * x / (1 - s)])


def inward(face, x, tangent=None):
    """The unit normal into the cell of face `face`'s mirror at the ball point x, in the ball's
    coordinates, orthogonal to `tangent` if given."""
    axis = dodecahedron_axes()[face]
    n = np.concatenate([[math.sinh(INRADIUS)], math.cosh(INRADIUS) * axis])
    depth = lambda y: -minkowski(to_hyperboloid(y), n)  # positive inside
    h = 1e-6
    g = np.array([(depth(x + h * e) - depth(x - h * e)) / (2 * h) for e in np.eye(3)])
    if tangent is not None:
        g -= (g @ tangent) * tangent
    return g / np.linalg.norm(g)


def vertices_and_edges():
    """The 20 vertices on the hyperboloid with the three faces through each, and the 30 edges
    as pairs of vertex indices with the two faces through each."""
    axes = dodecahedron_axes()
    inradius = INRADIUS
    adjacent = lambda i, j: axes[i] @ axes[j] > 0.4
    vertices, faces_of = [], []
    for i, j, k in itertools.combinations(range(12), 3):
        if not (adjacent(i, j) and adjacent(j, k) and adjacent(i, k)):
            continue
        # On face i's plane a_i . X = tanh(r) X_0.
        spatial = math.tanh(inradius) * np.linalg.solve(np.array([axes[i], axes[j], axes[k]]),
                                                        np.ones(3))
        x0 = 1 / math.sqrt(1 - spatial @ spatial)
        vertices.append(np.concatenate([[x0], x0 * spatial]))
        faces_of.append({i, j, k})
    edges = [(a, b, sorted(faces_of[a] & faces_of[b]))
             for a, b in itertools.combinations(range(len(vertices)), 2)
             if len(faces_of[a] & faces_of[b]) == 2]
    assert len(vertices) == 20 and len(edges) == 30, (len(vertices), len(edges))
    return vertices, [sorted(f) for f in faces_of], edges


def tube(a, b, faces, quarter=3):
    """The quarter of the tube around the edge from a to b that lies in the cell: between the
    inward normals of the two mirrors through the edge, in `quarter` facets."""
    centres = to_ball(geodesic(a, b, SEGMENTS))
    verts, uvs, tris = [], [], []
    n = quarter + 1
    for j, c in enumerate(centres):
        w = centres[min(j + 1, SEGMENTS)] - centres[max(j - 1, 0)]
        w /= np.linalg.norm(w)
        u = inward(faces[0], c, w)
        v = inward(faces[1], c, w)
        v -= (v @ u) * u
        v /= np.linalg.norm(v)
        r = TUBE * (1 - c @ c) / 2
        for k in range(n):
            angle = 0.5 * math.pi * k / quarter
            verts.append(c + r * (math.cos(angle) * u + math.sin(angle) * v))
            uvs.append((k / (4 * quarter), j / SEGMENTS))
    for j in range(SEGMENTS):
        for k in range(quarter):
            i0, i1, i2, i3 = j * n + k, j * n + k + 1, (j + 1) * n + k + 1, (j + 1) * n + k
            tris += [(i0, i1, i2), (i0, i2, i3)]
    return verts, uvs, tris


def ball(centre, faces, rows=8, cols=8):
    """The eighth of a sphere of radius BALL in space around the vertex `centre` that lies in
    the cell, between the inward normals of the three mirrors through it. The sphere is the one
    around the origin moved there by the translation along the diameter, whose derivative at
    the origin is a multiple of the identity in the ball, so directions there are directions at
    the vertex."""
    move = boost(centre)
    x = to_ball(centre)
    e = [inward(f, x) for f in faces]
    verts, uvs, tris = [], [], []
    for i in range(rows + 1):
        theta = 0.5 * math.pi * i / rows
        for j in range(cols + 1):
            phi = 0.5 * math.pi * j / cols
            d = (math.sin(theta) * math.cos(phi) * e[0] + math.sin(theta) * math.sin(phi) * e[1]
                 + math.cos(theta) * e[2])
            point = np.concatenate([[math.cosh(BALL)], math.sinh(BALL) * d])
            verts.append(to_ball(move @ point))
            uvs.append((j / cols, i / rows))
    for i in range(rows):
        for j in range(cols):
            i0, i1 = i * (cols + 1) + j, i * (cols + 1) + j + 1
            i2, i3 = (i + 1) * (cols + 1) + j + 1, (i + 1) * (cols + 1) + j
            # The row at the pole is one point: one triangle per quad there.
            if i > 0:
                tris.append((i0, i2, i1))
            tris.append((i0, i3, i2))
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


def texture(path, colour, sides, bands=(), w=192, h=512):
    """Each facet lighter in the middle than at its edges; dark bands at fractions of the
    length."""
    u = (np.arange(w) + 0.5) / w
    v = (np.arange(h) + 0.5) / h
    shade = 0.55 + 0.45 * np.sin(math.pi * ((u * sides) % 1))
    along = np.ones(h)
    for b in bands:
        along = np.where(np.abs(v - b) < 0.01, 0.4, along)
    img = np.outer(along, shade)[..., None] * np.array(colour) / 255
    Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).save(path)


def main():
    out = "resources/right-angled-honeycomb"
    os.makedirs(out, exist_ok=True)
    vertices, vertex_faces, edges = vertices_and_edges()
    write_obj(f"{out}/edges.obj", [tube(vertices[a], vertices[b], f) for a, b, f in edges])
    # A band at the middle of each edge, where it crosses no mirror but marks its length.
    texture(f"{out}/edges.png", EDGE, SIDES, bands=(0.5,))
    write_obj(f"{out}/vertices.obj", [ball(v, f) for v, f in zip(vertices, vertex_faces)])
    texture(f"{out}/vertices.png", VERTEX, 8)
    edge_length = math.acosh(-minkowski(vertices[edges[0][0]], vertices[edges[0][1]]))
    print(f"{out}: 30 edges of length {edge_length:.6f} R, 20 vertices at "
          f"{math.acosh(vertices[0][0]):.6f} R from the centre")


if __name__ == "__main__":
    main()
