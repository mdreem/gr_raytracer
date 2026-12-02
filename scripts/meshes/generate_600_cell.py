#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pillow"]
# ///
"""Build the 600-cell as a triangle mesh for the HyperSphere geometry, and a
wireframe texture for it.

The 600-cell tiles the 3-sphere with 600 regular tetrahedra: 120 vertices (the
unit quaternions of the binary icosahedral group), 720 edges, 1200 triangular
faces. Its faces are geodesic triangles, patches of great 2-spheres, which no
triangle flat in a stereographic chart matches. So each face is subdivided: a
barycentric grid of n x n on the flat triangle in R^4, normalised onto the
sphere, with n chosen per face as the smallest that passes the renderer's
flatness check at the given tolerance (`geodesic_flatness_deviation` in
src/scene_objects/triangle_validation.rs, mirrored here: each small triangle
is flat in the stereographic chart whose origin is nearer its centroid, as the
renderer's `Automatic` home chart picks).

Orientation: S^3 is rotated so that the centre of one cell is at the north
pole, the origin of the Cartesian view, where the camera goes. That cell's
vertices point along (1, 1, 1), (1, -1, -1), (-1, 1, -1) and (-1, -1, 1), so
its edges' midpoints lie on the coordinate axes and its faces' centres along
-(vertex directions). The antipodal cell sits around the south pole, so no
vertex is at infinity in the Cartesian view.

Output:
  - an OBJ mesh (default data/600-cell.obj, git-ignored, ~35 MB): vertices in
    the Cartesian view, i.e. north stereographic coordinates in units of the
    radius, so the mesh fits any radius. Texture coordinates are the
    barycentric coordinates in the parent face: its corners at (0, 0), (1, 0)
    and (0, 1).
  - an RGBA wireframe texture (default resources/600-cell-wireframe.png):
    opaque glowing bands along the three edges u = 0, v = 0 and u + v = 1 of
    the parent face, nearly transparent inside: a faint blue fill of 5%
    opacity. Each ray crosses about 33 faces per circuit, so the fill acts as
    fog, dimming far edges, and it is what rays that slip between the edges
    show: by the symmetry of the lattice about half of the camera's rays never
    meet an edge band, and would be black. The renderer samples texel (i, j) at
    (u, v) = (i, j) / size, without wrapping, and composites by alpha. Each
    band shades from gold at the vertices to cyan at the edge's midpoint, which
    depends only on the position along the edge, so the five faces meeting at
    an edge agree on its colour.

Usage:
  uv run scripts/meshes/generate_600_cell.py [--tolerance 1e-4] [--level N]
      [--mesh data/600-cell.obj] [--texture resources/600-cell-wireframe.png]
      [--band 0.025] [--fill-alpha 0.05] [--texture-size 1024]

With the defaults every face is split 10 to 27 times, 572,380 triangles in
all, the largest deviation 9.0e-5 of the radius.
"""
import argparse
import itertools
import os

import numpy as np
from PIL import Image

PHI = (1 + 5**0.5) / 2


def vertices_600_cell():
    """The 120 unit quaternions (w, x, y, z) of the binary icosahedral group."""
    points = []
    for i in range(4):
        for sign in (1, -1):
            v = [0.0] * 4
            v[i] = sign
            points.append(v)
    points += [list(s) for s in itertools.product((0.5, -0.5), repeat=4)]
    base = (PHI / 2, 0.5, 1 / (2 * PHI), 0.0)
    for perm in itertools.permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        if inversions % 2:
            continue
        for signs in itertools.product((1, -1), repeat=3):
            v = [0.0] * 4
            for k in range(4):
                v[perm[k]] = base[k] * (signs[k] if k < 3 else 1)
            points.append(v)
    points = np.unique(np.round(np.array(points), 12), axis=0)
    assert len(points) == 120
    return points


def faces_and_cells(vertices):
    """Faces (vertex triples) and cells (quadruples) of mutually adjacent vertices; adjacent
    means at the smallest nonzero distance, the edge length 1 / phi."""
    distance = np.linalg.norm(vertices[:, None] - vertices[None], axis=2)
    edge = distance[distance > 1e-9].min()
    adjacent = np.abs(distance - edge) < 1e-9
    n = len(vertices)
    neighbours = [set(np.nonzero(adjacent[i])[0]) for i in range(n)]
    faces = sorted(
        (i, j, k)
        for i in range(n)
        for j in neighbours[i]
        if j > i
        for k in neighbours[i] & neighbours[j]
        if k > j
    )
    cells = sorted(
        (i, j, k, l)
        for (i, j, k) in faces
        for l in neighbours[i] & neighbours[j] & neighbours[k]
        if l > k
    )
    assert (len(faces), len(cells), adjacent.sum() // 2) == (1200, 600, 720)
    return faces, cells


def quaternion_product(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array(
        [
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        ]
    )


def centre_on_a_cell(vertices, cell):
    """Rotate S^3 so that `cell`'s centre is the north pole (1, 0, 0, 0) and its vertices point
    along (1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)."""
    centre = vertices[list(cell)].sum(axis=0)
    centre /= np.linalg.norm(centre)
    # Left multiplication by a unit quaternion is an isometry of S^3; this one takes the
    # centre to 1.
    conjugate = centre * np.array([1, -1, -1, -1])
    rotated = np.array([quaternion_product(conjugate, v) for v in vertices])
    # Then a rotation of the tangent space at the pole (Kabsch), which keeps the pole.
    directions = rotated[list(cell), 1:]
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    targets = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / 3**0.5
    best = None
    for order in itertools.permutations(range(4)):
        u, _, vt = np.linalg.svd(directions.T @ targets[list(order)])
        d = np.sign(np.linalg.det(vt.T @ u.T))
        rotation = vt.T @ np.diag([1, 1, d]) @ u.T
        error = np.linalg.norm(directions @ rotation.T - targets[list(order)])
        if best is None or error < best[0]:
            best = (error, rotation)
    assert best[0] < 1e-9
    rotated[:, 1:] = rotated[:, 1:] @ best[1].T
    return rotated


def normalise(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def grid(n):
    """Barycentric grid of a face: points (i, j) with weights (n - i - j, i, j) / n, and the
    n^2 small triangles as index triples into it, oriented like the face."""
    points = [(i, j) for j in range(n + 1) for i in range(n + 1 - j)]
    index = {p: k for k, p in enumerate(points)}
    triangles = []
    for j in range(n):
        for i in range(n - j):
            triangles.append((index[i, j], index[i + 1, j], index[i, j + 1]))
            if i + j < n - 1:
                triangles.append((index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]))
    return np.array(points, dtype=float), np.array(triangles)


def from_chart(u, south):
    """Points of the unit 3-sphere at stereographic coordinates u (north or south chart)."""
    uu = (u * u).sum(axis=-1, keepdims=True)
    w = (1 - uu) / (1 + uu)
    return np.concatenate([np.where(south[..., None], -w, w), 2 * u / (1 + uu)], axis=-1)


def subdivide(a, b, c, n):
    """The face (a, b, c) subdivided n times: Cartesian-view vertices, barycentric uvs, small
    triangles, and the largest flatness deviation among them."""
    ij, triangles = grid(n)
    weights = np.column_stack([n - ij.sum(axis=1), ij[:, 0], ij[:, 1]]) / n
    on_sphere = normalise(weights @ np.array([a, b, c]))
    north = on_sphere[:, 1:] / (1 + on_sphere[:, :1])
    south = on_sphere[:, 1:] / (1 - on_sphere[:, :1])
    # Home chart per small triangle: the one whose origin is nearer the centroid.
    in_south = (north[triangles].mean(axis=1) ** 2).sum(axis=1) > 1
    home = np.where(in_south[:, None, None], south[triangles], north[triangles])
    sphere = on_sphere[triangles]
    deviation = np.zeros(len(triangles))
    for corners in ([0, 1], [1, 2], [2, 0], [0, 1, 2]):
        home_mean = home[:, corners].mean(axis=1)
        geodesic = normalise(sphere[:, corners].sum(axis=1))
        off = np.linalg.norm(from_chart(home_mean, in_south) - geodesic, axis=1)
        deviation = np.maximum(deviation, off)
    return north, ij / n, triangles, deviation.max()


def write_mesh(path, vertices, faces, tolerance, level):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    uv_offsets = {}
    uv_lines = []
    total_triangles = 0
    worst = 0.0
    levels = []
    with open(path, "w") as out:
        out.write("# The 600-cell on the 3-sphere, by scripts/meshes/generate_600_cell.py.\n")
        out.write("# Vertices in the Cartesian view of HyperSphere, uvs barycentric per face.\n")
        vertex_count = 0
        face_lines = []
        for a, b, c in faces:
            corners = vertices[[a, b, c]]
            n = level or 1
            while True:
                north, uv, triangles, deviation = subdivide(*corners, n)
                if level or deviation <= tolerance:
                    break
                # The deviation falls with the square of n; aim just below the tolerance.
                n = max(n + 1, int(np.ceil(n * (deviation / tolerance) ** 0.5)))
            # The estimate can overshoot by one or two levels.
            while not level and n > 1:
                coarser = subdivide(*corners, n - 1)
                if coarser[3] > tolerance:
                    break
                n -= 1
                north, uv, triangles, deviation = coarser
            levels.append(n)
            worst = max(worst, deviation)
            if n not in uv_offsets:
                uv_offsets[n] = len(uv_lines)
                uv_lines.extend(f"vt {u:.6g} {v:.6g}\n" for u, v in uv)
            for x, y, z in north:
                out.write(f"v {x:.10g} {y:.10g} {z:.10g}\n")
            for t in triangles:
                face_lines.append(
                    "f "
                    + " ".join(
                        f"{vertex_count + k + 1}/{uv_offsets[n] + k + 1}" for k in t
                    )
                    + "\n"
                )
            vertex_count += len(north)
            total_triangles += len(triangles)
        out.writelines(uv_lines)
        out.writelines(face_lines)
    return total_triangles, worst, levels


def write_texture(path, size, band, gold, cyan, fill, fill_alpha):
    """Bands of width `band` (in barycentric units) along the three edges, antialiased over a
    texel, shading from `gold` at the vertices to `cyan` at mid-edge, over a faint `fill`."""
    u, v = np.meshgrid(np.arange(size) / size, np.arange(size) / size)
    w = 1 - u - v
    # Distance to each edge and the position along it (0 at the ends, 1 at the middle).
    edges = [(u, v), (v, u), (w, u)]
    distance = np.min([d for d, _ in edges], axis=0)
    nearest = np.argmin([d for d, _ in edges], axis=0)
    along = np.choose(nearest, [s / np.maximum(1 - d, 1e-9) for d, s in edges])
    middle = 1 - np.abs(2 * np.clip(along, 0, 1) - 1)
    coverage = np.clip((band - distance) * size + 0.5, 0, 1)
    # Brightest at the centre line of the band, like a glowing tube.
    glow = 0.6 + 0.4 * np.clip(1 - distance / band, 0, 1)
    edge = ((1 - middle)[..., None] * gold + middle[..., None] * cyan) * glow[..., None]
    # The band over the fill, in straight (not premultiplied) alpha as the renderer reads it.
    alpha = coverage + (1 - coverage) * fill_alpha
    rgb = (coverage[..., None] * edge + ((1 - coverage) * fill_alpha)[..., None] * fill)
    rgb = np.clip(rgb / np.maximum(alpha, 1e-9)[..., None], 0, 255)
    rgba = np.dstack([rgb, 255 * alpha]).round().astype(np.uint8)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    Image.fromarray(rgba, "RGBA").save(path, optimize=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--tolerance", type=float, default=1e-4,
                        help="flatness tolerance each small triangle must meet; the renderer's "
                             "default is 1e-4 (default: %(default)s)")
    parser.add_argument("--margin", type=float, default=0.9,
                        help="aim for this fraction of the tolerance (default: %(default)s)")
    parser.add_argument("--level", type=int, default=None,
                        help="subdivide every face n x n instead of choosing n per face")
    parser.add_argument("--mesh", default="data/600-cell.obj")
    parser.add_argument("--texture", default="resources/600-cell-wireframe.png")
    parser.add_argument("--texture-size", type=int, default=1024)
    parser.add_argument("--band", type=float, default=0.025,
                        help="width of the edge bands in barycentric units (default: %(default)s)")
    parser.add_argument("--fill-alpha", type=float, default=0.05,
                        help="opacity of the faces between the bands; a little haze that dims "
                             "far edges like fog, and what rays between the edges show "
                             "(default: %(default)s)")
    args = parser.parse_args()

    vertices = vertices_600_cell()
    faces, cells = faces_and_cells(vertices)
    vertices = centre_on_a_cell(vertices, cells[0])
    print(f"farthest vertex from the camera: {np.degrees(np.arccos(vertices[:, 0].min())):.2f} deg"
          f" (the south pole is at 180)")

    triangles, worst, levels = write_mesh(
        args.mesh, vertices, faces, args.margin * args.tolerance, args.level
    )
    counts = np.bincount(levels)
    histogram = ", ".join(f"{n}: {c}" for n, c in enumerate(counts) if c)
    print(f"{args.mesh}: {triangles} triangles from {len(faces)} faces, "
          f"{os.path.getsize(args.mesh) / 1e6:.1f} MB")
    print(f"subdivision levels (n: faces): {histogram}")
    print(f"largest flatness deviation {worst:.3e} (tolerance {args.tolerance:g})")

    write_texture(args.texture, args.texture_size, args.band,
                  gold=np.array([255, 196, 92]), cyan=np.array([72, 220, 255]),
                  fill=np.array([40, 70, 160]), fill_alpha=args.fill_alpha)
    print(f"{args.texture}: {os.path.getsize(args.texture) / 1e3:.0f} kB")


if __name__ == "__main__":
    main()
