#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pillow"]
# ///
"""The self-portrait character standing on an endless hyperbolic floor, with copies of it
farther out, for the plain Hyperbolic geometry (curvature radius R = 1).

The floor is the hyperbolic plane y = 0 through the origin of the Poincare ball. A plane
through the ball's centre is a flat disc there, and the ball's metric restricted to it is the
Poincare disc's, so the floor is an exact flat mesh and its texture is drawn in the Poincare
disc model: the tiling {5,4} by regular right-angled pentagons, four around each vertex, in two
colours. In the flat plane a regular pentagon's angles are 108 degrees and pentagons do not
tile it; here their angles are right angles, and tiles shrink exponentially towards the floor's
edge, the circle where it meets the sphere at infinity.

The character (resources/character/, metres, up -y, forward +z) is scaled to HEIGHT R and
stands at the origin facing +z; COPIES are the same figure farther along the floor, turned as
given, moved there by the isometries along the floor. Up is -y everywhere: the boosts along
directions in the plane keep it, as they keep the plane.

The sky is a gradient from a pale horizon to a deep zenith, in the renderer's celestial
coordinates (u from the azimuth about z, v from the polar angle from +z), drawn from each
texel's direction, so that it depends only on the height -y of the point at infinity.

    uv run scripts/meshes/generate_hyperbolic_floor.py
"""
import math
import os
import sys

import numpy as np
from PIL import Image

sys.path.insert(0, os.path.dirname(__file__))
from generate_s3_self_portrait import (  # noqa: E402
    PARTS, SINK, Character, boost, exp_hyperbolic, to_ball)

OUT = "resources/hyperbolic-floor"
HEIGHT = 0.4  # the figure's height in units of R
# (distance along the floor in R, direction in degrees to the right of +z, the figure's own
# turn in degrees: 180 faces back along the floor towards the origin)
COPIES = [(1.3, -24.0, 160.0), (2.4, 14.0, 200.0), (3.6, -6.0, 180.0), (4.8, 22.0, 150.0)]
# The pentagon of {5,4}: interior angle 90 degrees, cos(45) = cosh(inradius) sin(36).
INRADIUS = math.acosh(math.cos(math.pi / 4) / math.sin(math.pi / 5))
FLOOR_REACH = 12.0  # the floor's mesh out to this distance in R; tiles are sub-pixel beyond


def turn_about_up(degrees):
    """The rotation about the vertical through the origin by `degrees`, +z towards +x."""
    a = math.radians(degrees)
    m = np.eye(4)
    m[1, 1], m[1, 3], m[3, 1], m[3, 3] = math.cos(a), math.sin(a), -math.sin(a), math.cos(a)
    return m


def figure_parts(character):
    """Every part of the character, for the figure at the origin and each copy, in the ball."""
    everything = np.vstack([v for v, _, _ in character.parts.values()])
    scale = HEIGHT / (everything[:, 1].max() - everything[:, 1].min())
    placements = [np.eye(4)] + [
        boost([math.sin(math.radians(d)), 0.0, math.cos(math.radians(d))], r)
        @ turn_about_up(turn) for r, d, turn in COPIES]
    parts = {}
    for name in PARTS:
        vertices, uvs, faces = character.parts[name]
        # Normal coordinates around the foot point: the soles a little below the floor.
        p = scale * (vertices - np.array([0.0, character.soles, 0.0]))
        p[:, 1] += scale * SINK
        on_hyperboloid = exp_hyperbolic(p)
        pieces = [(to_ball(on_hyperboloid @ m.T), uvs, faces) for m in placements]
        parts[name] = pieces
    return parts


def write_obj(path, pieces, comment):
    lines, offset = [f"# {comment}"], 0
    for vertices, uvs, faces in pieces:
        lines += ["v %.9f %.9f %.9f" % tuple(v) for v in vertices]
        lines += ["vt %.6f %.6f" % tuple(uv) for uv in uvs]
        lines += ["f %d/%d %d/%d %d/%d" % (a + offset + 1, a + offset + 1, b + offset + 1,
                                           b + offset + 1, c + offset + 1, c + offset + 1)
                  for a, b, c in faces]
        offset += len(vertices)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def floor_mesh(rings=120, sectors=360):
    """The disc y = 0 of the ball out to FLOOR_REACH, in rings evenly spaced in distance, with
    texture coordinates (x, z) mapped onto the unit square."""
    radii = np.tanh(np.linspace(0.0, FLOOR_REACH, rings + 1)[1:] / 2)
    angles = 2 * math.pi * np.arange(sectors) / sectors
    vertices = [np.zeros(3)]
    for r in radii:
        vertices += [np.array([r * math.sin(a), 0.0, r * math.cos(a)]) for a in angles]
    vertices = np.array(vertices)
    uvs = np.stack([(vertices[:, 0] + 1) / 2, (vertices[:, 2] + 1) / 2], axis=1)
    faces = [(0, 1 + (k + 1) % sectors, 1 + k) for k in range(sectors)]
    for i in range(rings - 1):
        inner, outer = 1 + i * sectors, 1 + (i + 1) * sectors
        for k in range(sectors):
            k1 = (k + 1) % sectors
            faces += [(inner + k, inner + k1, outer + k1), (inner + k, outer + k1, outer + k)]
    return vertices, uvs, np.array(faces)


def pentagon_sides():
    """The five sides of the central pentagon in the Poincare disc, as circles meeting the unit
    circle at right angles: (centre, radius). One vertex points along +z of the floor."""
    t = math.tanh(INRADIUS / 2)
    distance, radius = (1 + t * t) / (2 * t), (1 - t * t) / (2 * t)
    return [(distance * np.array([math.sin(a), math.cos(a)]), radius)
            for a in (2 * math.pi * (k + 0.5) / 5 for k in range(5))]


def floor_texture(path, size=8192, supersample=2):
    """The {5,4} tiling in the Poincare disc: each pixel is reflected into the central pentagon
    across the side it lies beyond until it lies inside; the parity of the reflections picks
    its colour, and its distance from the nearest side draws the tile edges."""
    sides = pentagon_sides()
    n = size * supersample
    accumulated = np.zeros((size, size, 3))
    light, dark, line = np.array([0.93, 0.86, 0.72]), np.array([0.36, 0.55, 0.62]), 0.08
    for row0 in range(0, n, 2048):
        rows = np.arange(row0, min(row0 + 2048, n))
        # Texture v = (z + 1) / 2 from the bottom of the image, u = (x + 1) / 2.
        z = 1 - 2 * (rows + 0.5) / n
        x = 2 * (np.arange(n) + 0.5) / n - 1
        p = np.stack(np.broadcast_arrays(x[None, :], z[:, None]), axis=-1).astype(float)
        inside = (p ** 2).sum(-1) < 1
        parity = np.zeros(p.shape[:2], int)
        for _ in range(60):
            moved = False
            for centre, radius in sides:
                d = p - centre
                d2 = (d ** 2).sum(-1)
                beyond = inside & (d2 < radius * radius)
                if beyond.any():
                    p[beyond] = centre + radius * radius * d[beyond] / d2[beyond][:, None]
                    parity[beyond] += 1
                    moved = True
            if not moved:
                break
        # Hyperbolic distance to the nearest side, from the Euclidean one scaled by the disc's
        # conformal factor at the point, in units of R.
        edge = np.min([np.abs(np.sqrt(((p - c) ** 2).sum(-1)) - r) for c, r in sides], axis=0)
        edge = edge * 2 / np.maximum(1 - (p ** 2).sum(-1), 1e-9)
        colour = np.where((parity % 2 == 0)[..., None], light, dark)
        # A faint darkening towards the edges of each tile, and a dark line along them.
        colour = colour * (0.82 + 0.18 * np.clip(edge / 0.35, 0, 1))[..., None]
        colour = np.where((edge < line / 2)[..., None], 0.18, colour)
        colour = np.where(inside[..., None], colour, 0.0)
        block = colour.reshape(len(rows) // supersample, supersample, size, supersample, 3)
        accumulated[row0 // supersample:(row0 + len(rows)) // supersample] = block.mean((1, 3))
    image = (np.clip(accumulated, 0, 1) ** (1 / 2.2) * 255).astype(np.uint8)
    Image.fromarray(image).save(path)


def sky_texture(path, width=2048, height=1024):
    """A gradient by the height -y of each direction: pale at the horizon, deep at the zenith."""
    v = (np.arange(height) + 0.5) / height
    u = (np.arange(width) + 0.5) / width
    theta = math.pi * v[:, None]
    phi = 2 * math.pi * (1 - u[None, :]) - math.pi
    up = -np.sin(theta) * np.sin(phi)
    h = np.clip(up, 0, 1) ** 0.6
    horizon, zenith = np.array([0.80, 0.86, 0.92]), np.array([0.10, 0.22, 0.48])
    colour = horizon + (zenith - horizon) * h[..., None]
    colour = np.where((up < 0)[..., None], horizon * 0.6, colour)
    Image.fromarray((colour ** (1 / 2.2) * 255).astype(np.uint8)).save(path)


def main():
    os.makedirs(OUT, exist_ok=True)
    character = Character()
    for name, pieces in figure_parts(character).items():
        write_obj(f"{OUT}/{name}.obj", pieces,
                  f"{name}: the figure at the origin and {len(COPIES)} copies, Poincare ball")
    write_obj(f"{OUT}/floor.obj", [floor_mesh()], "the plane y = 0, Poincare ball")
    floor_texture(f"{OUT}/floor.png")
    sky_texture(f"{OUT}/sky.png")
    print(f"{OUT}: figure {HEIGHT} R tall, pentagons of inradius {INRADIUS:.6f} R")


if __name__ == "__main__":
    main()
