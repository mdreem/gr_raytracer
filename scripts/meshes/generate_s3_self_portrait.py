#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pillow"]
# ///
"""Build the meshes and textures of the 3-sphere self-portrait: a figure on a
small planet, the camera at the eye inside an open helmet-like head.

Optics. On the 3-sphere every geodesic from the eye returns to the eye after
2 pi R, arriving from behind with its original direction. A ray leaving in
direction d therefore shows, unless it hits something on the way out, what
lies at -d just behind the eye: the image is the point reflection of the
surroundings, everything behind the eye seen upside down and mirrored. Looking
ahead, rays leave through the head's front opening and come back to hit the
back of the head, crown at the bottom of the frame. Rays that rise more than
the planet's dip angle delta (cos delta = sin rho / sin(rho + H) for planet
radius rho and eye height H, both in units of R) come back from below and hit
the planet, whose far side then fills the top of the frame; rays that fall
more than delta hit the ground ahead. The shoulders only show where a ray's
return leg reaches them while still too shallow to hit the planet behind them,
so they are broad and the head sits low between them.

The camera sits at the north pole, the origin of the Cartesian view, and looks
along +z by default; image up is -y there. The planet lies along +y. All
lengths are in units of R. Geodesic spheres around points of S^3 are round
spheres of the stereographic chart, but with another centre and radius, so
every vertex is placed on S^3 first (planet and head as exact geodesic
spheres, body parts in normal coordinates around the eye) and then projected.

Output (default directory resources/s3-self-portrait/, committed, 2.5 MB):
  planet.obj, head.obj (outer shell), helmet.obj (inner shell, the olive
  lining seen from inside), torso.obj (a boxy superellipsoid set back behind
  the head), legs.obj (two capsules); fine enough that facets stay below
  about half a pixel at 640 x 640, and far below the flatness tolerance
  (largest deviation 7e-7 R). Steps near the eye are longer than the head, so
  each of its meshes is tested whole there: more triangles cost time, not
  accuracy.
And the textures:
  planet.png  equirectangular continents and oceans with a 15 degree grid; the
              poles lie left and right of the figure, which stands on the
              equator, facing along it.
  hair.png    an azimuthal map centred on the back of the head, its rim the
              edge of the face opening: auburn hair whose strands spiral out of
              a crown whorl, skin below the nape hairline.
  helmet.png  the padded inside of the head, olive quilted fabric, apart from
              hair, skin, clothes and planet.
  shirt.png, trousers.png  striped clothing, so the curvature reads.

Usage:
  uv run scripts/meshes/generate_s3_self_portrait.py [--planet-radius 0.1]
      [--dip 32] [--opening 70] [--resolution 1.0]
      [--map forward|up|back|upright]

--map prints which object each ray of a coarse grid over that view ends on,
traced along great circles against the exact shapes, without writing
anything. The views are those of the render commands in the README:
forward (+z), up (tilted 30 degrees up), back (the lining) and upright
(forward, rolled by 180 degrees so the head is upright).
"""
import argparse
import os

import numpy as np
from PIL import Image

# The figure in units of the head radius, below the eye at the head's centre.
# y points down (image up is -y), z forward, x right.
SHOULDER_DROP = 0.95  # top of the torso below the eye
TORSO = (1.95, 2.3, 1.5)  # half-axes: width, height, depth
TORSO_BACK = 1.2  # torso centre behind the eye: the head sits forward over the chest
TORSO_EXPONENT = 8  # superellipsoid: boxy, with flat broad shoulders
LEG_RADIUS = 0.5
LEG_SPREAD = 0.62  # distance of each leg's axis from the centre line
INNER_SHELL = 0.94  # helmet lining radius relative to the head


def normalise(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def exp_north(p):
    """Points of the unit 3-sphere at normal coordinates p (tangent vectors at the north pole)."""
    p = np.asarray(p, dtype=float)
    r = np.linalg.norm(p, axis=-1, keepdims=True)
    direction = np.divide(p, r, out=np.zeros_like(p), where=r > 0)
    return np.concatenate([np.cos(r), np.sin(r) * direction], axis=-1)


def log_north(x):
    """Normal coordinates around the north pole of points of the unit 3-sphere."""
    spatial = x[..., 1:]
    norm = np.linalg.norm(spatial, axis=-1, keepdims=True)
    angle = np.arctan2(norm, x[..., :1])
    return np.divide(spatial * angle, norm, out=np.zeros_like(spatial), where=norm > 0)


def to_view(x):
    """The Cartesian view: north stereographic coordinates."""
    return x[..., 1:] / (1 + x[..., :1])


class Figure:
    def __init__(self, planet_radius, dip_degrees, opening_degrees):
        self.rho = planet_radius
        dip = np.radians(dip_degrees)
        # Tangent from the eye to the planet: cos(dip) = sin(rho) / sin(D), D the distance
        # between eye and planet centre.
        self.distance = np.arcsin(np.sin(planet_radius) / np.cos(dip))
        self.eye_height = self.distance - planet_radius
        torso_bottom = SHOULDER_DROP + 2 * TORSO[1]
        # Eye height = (torso bottom + legs) head radii; the legs take up the rest, at least
        # one torso height.
        self.head = self.eye_height / (torso_bottom + 2 * TORSO[1])
        self.opening = np.radians(opening_degrees)
        h = self.head
        self.torso_centre = np.array([0.0, (SHOULDER_DROP + TORSO[1]) * h, -TORSO_BACK * h])
        self.torso_axes = np.array(TORSO) * h
        self.leg_top = (torso_bottom - 0.5 * TORSO[1]) * h
        # Legs end on the ground, the planet's surface below the eye (at depth H; the sphere
        # is round enough at their footprint to ignore its curvature, they sink in a bit).
        self.leg_bottom = self.eye_height + 0.2 * h
        planet_centre_direction = np.array([0.0, 1.0, 0.0])
        self.planet_centre = exp_north(self.distance * planet_centre_direction)

    def describe(self):
        h = self.head
        return (
            f"planet radius {self.rho:g} R, eye height {self.eye_height:.5f} R, distance "
            f"eye-planet centre {self.distance:.5f} R, head radius {h:.5f} R, opening "
            f"{np.degrees(self.opening):.0f} deg; figure {self.leg_bottom / h + 1:.1f} head radii "
            f"tall, shoulders {2 * TORSO[0]:.1f} wide, top {SHOULDER_DROP} below the eye"
        )

    # Signed distances (negative inside) along arrays of points x on the unit 3-sphere.
    def planet_f(self, x):
        return np.arccos(np.clip(x @ self.planet_centre, -1, 1)) - self.rho

    def head_f(self, x):
        return np.arccos(np.clip(x[..., 0], -1, 1)) - self.head

    def in_opening(self, x):
        p = log_north(x)
        return normalise(p)[..., 2] > np.cos(self.opening)

    def torso_f(self, x):
        p = log_north(x)
        q = np.abs((p - self.torso_centre) / self.torso_axes) ** TORSO_EXPONENT
        return q.sum(axis=-1) ** (1 / TORSO_EXPONENT) - 1

    def legs_f(self, x):
        p = log_north(x)
        result = np.inf
        for side in (-1, 1):
            a = np.array([side * LEG_SPREAD * self.head, self.leg_top, self.torso_centre[2]])
            b = np.array([side * LEG_SPREAD * self.head, self.leg_bottom, self.torso_centre[2]])
            t = np.clip(((p - a) @ (b - a)) / ((b - a) @ (b - a)), 0, 1)
            closest = a + t[..., None] * (b - a)
            result = np.minimum(result, np.linalg.norm(p - closest, axis=-1) - LEG_RADIUS * self.head)
        return result


# ---------------------------------------------------------------------------- composition map


def camera_directions(n, theta, phi, psi):
    """Ray directions of an n x n grid of the renderer's camera at the north pole (see
    Camera::get_direction_for): the image is a stereographic projection with vertical half
    angle pi / 4 at the edges, image right e_x and image down e_y."""
    x, y, z = np.eye(3)
    a1, b1 = np.cos(phi) * x + np.sin(phi) * y, -np.sin(phi) * x + np.cos(phi) * y
    ez, a2 = np.cos(theta) * z + np.sin(theta) * a1, -np.sin(theta) * z + np.cos(theta) * a1
    ex, ey = np.cos(psi) * a2 + np.sin(psi) * b1, -np.sin(psi) * a2 + np.cos(psi) * b1
    scale = 2 * np.tan(np.pi / 8) / n
    k = np.arange(n) + 1 - (n + 1) / 2
    j, i = np.meshgrid(scale * k, scale * k, indexing="ij")
    w = ez + i[..., None] * ex + j[..., None] * ey
    return normalise(-ez + 2 * w / (1 + i**2 + j**2)[..., None])


def composition(figure, directions, samples=40000):
    """The object each ray ends on: the first surface it crosses along its great circle within
    one circuit, tracing from the eye."""
    s = np.linspace(0, 2 * np.pi, samples)[1:]
    names = np.full(directions.shape[:2], " ", dtype="<U1")
    for index in np.ndindex(directions.shape[:2]):
        d = np.concatenate([[0.0], directions[index]])
        x = np.cos(s)[:, None] * np.array([1.0, 0, 0, 0]) + np.sin(s)[:, None] * d
        candidates = []
        for f, symbol in ((figure.planet_f, "P"), (figure.torso_f, "T"), (figure.legs_f, "L")):
            value = f(x)
            enter = np.nonzero((value[:-1] > 0) & (value[1:] <= 0))[0]
            if len(enter):
                candidates.append((enter[0], symbol))
        value = figure.head_f(x)
        cross = np.nonzero(np.sign(value[:-1]) != np.sign(value[1:]))[0]
        shell = [c for c in cross if not figure.in_opening(x[c : c + 1])[0]]
        if shell:
            c = shell[0]
            candidates.append((c, "H" if value[c] > 0 else "i"))
        names[index] = min(candidates)[1] if candidates else "."
    return names


VIEWS = {
    # name: (theta, phi, psi) for the renderer's --theta, --phi, --psi
    "forward": (0.0, 0.0, 0.0),
    "up": (np.pi / 6, -np.pi / 2, np.pi / 2),
    "back": (np.pi, 0.0, 0.0),
    "upright": (0.0, 0.0, np.pi),
}

# ---------------------------------------------------------------------------- meshes


def write_obj(path, vertices, uvs, triangles, comment):
    # Drop the slivers of lat-long grids at their poles: the renderer rejects triangles
    # without area.
    a, b, c = (vertices[triangles[:, k]] for k in range(3))
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1)
    triangles = triangles[area > 1e-6 * np.median(area)]
    with open(path, "w") as out:
        out.write(f"# {comment}, by scripts/meshes/generate_s3_self_portrait.py.\n")
        out.write("# Vertices in the Cartesian view of HyperSphere (units of R).\n")
        out.writelines(f"v {x:.10g} {y:.10g} {z:.10g}\n" for x, y, z in vertices)
        out.writelines(f"vt {u:.6g} {v:.6g}\n" for u, v in uvs)
        out.writelines(
            f"f {a + 1}/{a + 1} {b + 1}/{b + 1} {c + 1}/{c + 1}\n" for a, b, c in triangles
        )
    return os.path.getsize(path), len(triangles)


def grid_triangles(rows, cols):
    """Two triangles per cell of a (rows + 1) x (cols + 1) vertex grid, row-major."""
    triangles = []
    for r in range(rows):
        for c in range(cols):
            a, b = r * (cols + 1) + c, r * (cols + 1) + c + 1
            d, e = a + cols + 1, b + cols + 1
            triangles += [(a, b, e), (a, e, d)]
    return np.array(triangles)


def lat_long(rows, cols, axis_poles, polar_range=(0.0, np.pi)):
    """Unit directions on a latitude-longitude grid: polar angle from axis_poles[0] over
    polar_range, azimuth from axis_poles[1] towards axis_poles[2]; and uvs in [0, 1]^2."""
    pole, zero, quarter = (np.array(a, dtype=float) for a in axis_poles)
    theta = np.linspace(*polar_range, rows + 1)
    phi = np.linspace(-np.pi, np.pi, cols + 1)
    t, p = np.meshgrid(theta, phi, indexing="ij")
    directions = (
        np.cos(t)[..., None] * pole
        + (np.sin(t) * np.cos(p))[..., None] * zero
        + (np.sin(t) * np.sin(p))[..., None] * quarter
    )
    uv = np.stack([(p + np.pi) / (2 * np.pi), (t - polar_range[0]) / (polar_range[1] - polar_range[0])], axis=-1)
    return directions.reshape(-1, 3), uv.reshape(-1, 2), grid_triangles(rows, cols)


def planet_mesh(figure, resolution):
    rows, cols = int(64 * resolution), int(128 * resolution)
    # Poles to the figure's left and right, azimuth zero at the figure's feet (towards -y from
    # the centre), increasing towards the front.
    directions, uv, triangles = lat_long(rows, cols, ([1, 0, 0], [0, -1, 0], [0, 0, 1]))
    # Exact geodesic sphere: rotate the north pole onto the planet's centre in the plane of
    # e_0 and e_y; tangent directions at the pole go along.
    d = figure.distance
    centre = figure.planet_centre
    frame = {
        0: np.array([0.0, 1.0, 0.0, 0.0]),
        1: np.array([-np.sin(d), 0.0, np.cos(d), 0.0]),
        2: np.array([0.0, 0.0, 0.0, 1.0]),
    }
    tangent = sum(directions[:, k : k + 1] * frame[k] for k in range(3))
    points = np.cos(figure.rho) * centre + np.sin(figure.rho) * tangent
    return to_view(points), uv, triangles


def head_mesh(figure, radius, resolution):
    """The head without its front cap: rings around the back of the head (-z) out to the
    opening. uv is an azimuthal map centred on the back of the head, the rim at radius 0.5,
    image up (-y) towards v = 0, the head's right (+x) towards u = 0, as seen from behind."""
    rings, segments = int(24 * resolution), int(64 * resolution)
    beta_max = np.pi - figure.opening
    vertices, uvs = [np.array([0.0, 0.0, -1.0])], [(0.5, 0.5)]
    for k in range(1, rings + 1):
        beta = beta_max * k / rings
        for m in range(segments):
            gamma = 2 * np.pi * m / segments
            # gamma = 0 straight up (-y), increasing towards +x.
            direction = np.array(
                [np.sin(beta) * np.sin(gamma), -np.sin(beta) * np.cos(gamma), -np.cos(beta)]
            )
            vertices.append(direction)
            r = 0.5 * k / rings
            # Seen from behind the head's right (+x) is on the left of the picture.
            uvs.append((0.5 - r * np.sin(gamma), 0.5 - r * np.cos(gamma)))
    triangles = [(0, 1 + (m + 1) % segments, 1 + m) for m in range(segments)]
    for k in range(rings - 1):
        for m in range(segments):
            a = 1 + k * segments + m
            b = 1 + k * segments + (m + 1) % segments
            triangles += [(a, b, b + segments), (a, b + segments, a + segments)]
    points = exp_north(radius * np.array(vertices))
    return to_view(points), np.array(uvs), np.array(triangles)


def torso_mesh(figure, resolution):
    rows, cols = int(24 * resolution), int(48 * resolution)
    # Polar axis up (-y), seam at the front (+z), stripes along latitude.
    directions, uv, triangles = lat_long(rows, cols, ([0, -1, 0], [0, 0, -1], [1, 0, 0]))
    # The superellipsoid |x/a|^n + |y/b|^n + |z/c|^n = 1, each direction scaled onto it.
    scale = (np.abs(directions / figure.torso_axes) ** TORSO_EXPONENT).sum(axis=-1)
    p = figure.torso_centre + directions * scale[:, None] ** (-1 / TORSO_EXPONENT)
    return to_view(exp_north(p)), uv, triangles


def legs_mesh(figure, resolution):
    rows, cols = int(24 * resolution), int(24 * resolution)
    vertices, uvs, triangles = [], [], []
    r = LEG_RADIUS * figure.head
    length = figure.leg_bottom - figure.leg_top
    for side in (-1, 1):
        offset = len(vertices)
        x0 = side * LEG_SPREAD * figure.head
        # A capsule: hemisphere caps of radius r on a cylinder, parametrised by arc length
        # along the profile from top to bottom.
        profile_length = np.pi * r + length
        for k in range(rows + 1):
            arc = profile_length * k / rows
            if arc < np.pi * r / 2:
                a = arc / r
                y, radial = figure.leg_top - r * np.cos(a), r * np.sin(a)
            elif arc > np.pi * r / 2 + length:
                a = (arc - np.pi * r / 2 - length) / r
                y, radial = figure.leg_bottom + r * np.sin(a), r * np.cos(a)
            else:
                y, radial = figure.leg_top + arc - np.pi * r / 2, r
            for m in range(cols + 1):
                phi = 2 * np.pi * m / cols - np.pi
                z0 = figure.torso_centre[2]
                vertices.append((x0 + radial * np.sin(phi), y, z0 - radial * np.cos(phi)))
                uvs.append((m / cols, arc / profile_length))
        triangles += [tuple(t + offset) for t in grid_triangles(rows, cols)]
    return to_view(exp_north(np.array(vertices))), np.array(uvs), np.array(triangles)


# ---------------------------------------------------------------------------- textures


def fractal_noise(shape, seed, falloff=1.8, periodic_axes=(0, 1)):
    """Smooth random field in [0, 1] from 1/f^falloff spectrum noise (periodic)."""
    rng = np.random.default_rng(seed)
    spectrum = np.fft.fft2(rng.normal(size=shape))
    fy = np.fft.fftfreq(shape[0])[:, None]
    fx = np.fft.fftfreq(shape[1])[None, :]
    f = np.sqrt(fx**2 + fy**2)
    f[0, 0] = 1
    field = np.real(np.fft.ifft2(spectrum / f**falloff))
    return (field - field.min()) / (field.max() - field.min())


def save(path, rgb, alpha=None):
    rgb = np.clip(rgb, 0, 255).round().astype(np.uint8)
    if alpha is None:
        Image.fromarray(rgb, "RGB").save(path, optimize=True)
    else:
        a = np.clip(alpha * 255, 0, 255).round().astype(np.uint8)
        Image.fromarray(np.dstack([rgb, a]), "RGBA").save(path, optimize=True)


def planet_texture(path, width=1024):
    height = width // 2
    lon = np.linspace(-np.pi, np.pi, width, endpoint=False)[None, :]
    lat = np.linspace(0, np.pi, height)[:, None]
    noise = fractal_noise((height, width), seed=7)
    # Land around the figure's feet (azimuth zero on the equator).
    feet = np.exp(-((lon / 0.35) ** 2) - (((lat - np.pi / 2) / 0.35) ** 2))
    noise = np.maximum(noise, 0.6 * feet)
    land = noise > 0.52
    elevation = np.clip((noise - 0.52) / 0.3, 0, 1)
    ocean = np.array([30, 70, 150]) + (noise[..., None] / 0.52) * np.array([20, 60, 70])
    grass = np.array([70, 140, 60]) * (1 - elevation[..., None]) + np.array([150, 130, 90]) * elevation[..., None]
    rgb = np.where(land[..., None], grass, ocean)
    # A 15 degree grid of thin light lines.
    step = np.radians(15)
    def line(angle, scale):
        d = np.abs((angle / step + 0.5) % 1 - 0.5) * step * scale
        return np.clip(1.5 - d * width / (2 * np.pi), 0, 1)
    # Meridians stop short of the poles, where they would merge.
    meridians = line(lon, np.sin(lat)) * (np.abs(lat - np.pi / 2) < np.radians(76))
    grid = np.maximum(meridians, line(lat - np.pi / 2, 1.0))
    rgb = rgb * (1 - 0.6 * grid[..., None]) + 240 * 0.6 * grid[..., None]
    save(path, rgb)


def hair_texture(path, opening, size=1024):
    """Azimuthal map centred on the back of the head (see head_mesh): radius 0.5 is the rim of
    the opening, an angle pi - opening from the back."""
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)
    # Back to head directions: polar angle beta from the back (-z), gamma from up towards +x.
    du, dv = 0.5 - u, 0.5 - v
    r = np.hypot(du, dv)
    beta = np.clip(r / 0.5, 0, 1) * (np.pi - opening)
    gamma = np.arctan2(du, dv)
    point = np.stack(
        [np.sin(beta) * np.sin(gamma), -np.sin(beta) * np.cos(gamma), -np.cos(beta)], axis=-1
    )
    # Crown whorl on the upper back, slightly to the right, low enough to lie within the
    # band of the head that the forward view shows.
    crown = normalise(np.array([0.12, -0.45, -0.88]))
    to_crown = np.arccos(np.clip(point @ crown, -1, 1))
    # Strands spiral out of the crown: the phase is constant along log-spirals around it.
    side = normalise(np.cross(crown, [0.0, 0.0, -1.0]))
    other = np.cross(crown, side)
    around = np.arctan2(point @ other, point @ side)
    phase = around + 0.9 * np.log(to_crown + 0.05)
    rng = np.random.default_rng(3)
    strands = np.zeros_like(phase)
    # Broad strands: the head is seen hugely magnified, so fine ones read as noise.
    for frequency, weight in ((13, 0.5), (29, 0.3), (61, 0.2)):
        offset = rng.uniform(0, 2 * np.pi)
        wobble = 4 * fractal_noise(phase.shape, frequency, falloff=1.5)
        strands += weight * np.sin(frequency * phase + offset + wobble)
    # Locks: slow variation of brightness across the strands.
    locks = fractal_noise(phase.shape, 11, falloff=1.2)
    shade = (0.7 + 0.28 * strands) * (0.7 + 0.6 * locks)
    hair = np.array([140, 62, 30]) * shade[..., None]  # auburn
    # Sheen: a soft band of highlight across the upper back of the head.
    band = np.exp(-((point[..., 1] + 0.35) / 0.18) ** 2)[..., None]
    hair = hair * (1 + 0.35 * band) + 21 * band
    # Hairline: skin below the nape (y > 0.35 at the back) and along the rim of the face.
    nape = point[..., 1] - 0.35 - 0.06 * np.cos(4 * gamma)
    hairline = np.clip(0.5 - nape * 25, 0, 1) * np.clip((0.97 - r / 0.5) * 30, 0, 1)
    skin = np.array([222, 176, 146]) * (0.9 + 0.1 * point[..., 1:2].clip(-1, 1))
    rgb = hair * hairline[..., None] + skin * (1 - hairline[..., None])
    # Ears, low on both sides.
    for x_side in (-1, 1):
        ear = normalise(np.array([x_side * 1.0, 0.12, 0.05]))
        d = np.arccos(np.clip(point @ ear, -1, 1))
        rgb = np.where((d < 0.2)[..., None], np.array([205, 150, 125]) * (0.8 + 0.2 * (d / 0.2))[..., None], rgb)
    save(path, rgb)


def helmet_texture(path, size=256):
    u, v = np.meshgrid(np.arange(size) / size, np.arange(size) / size)
    quilt = 0.5 + 0.5 * np.cos(2 * np.pi * 12 * (u + v)) * np.cos(2 * np.pi * 12 * (u - v))
    seam = (np.abs(np.cos(2 * np.pi * 12 * (u + v))) < 0.08) | (
        np.abs(np.cos(2 * np.pi * 12 * (u - v))) < 0.08
    )
    rgb = np.array([98, 108, 62]) * (0.7 + 0.3 * quilt[..., None])  # olive quilted fabric
    rgb[seam] *= 0.75
    save(path, rgb)


def stripes_texture(path, colours, count, size=256, vertical=False):
    u, v = np.meshgrid(np.arange(size) / size, np.arange(size) / size)
    t = u if vertical else v
    index = (np.floor(t * count).astype(int)) % len(colours)
    rgb = np.array(colours, dtype=float)[index]
    seam = np.abs((t * count) % 1 - 0.5) > 0.46
    rgb[seam] *= 0.8
    save(path, rgb)


# ---------------------------------------------------------------------------- main


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--planet-radius", type=float, default=0.1,
                        help="planet radius in units of R (default: %(default)s)")
    parser.add_argument("--dip", type=float, default=32.0,
                        help="the planet's horizon dip below the horizontal seen from the eye, "
                             "in degrees; sets the eye height (default: %(default)s)")
    parser.add_argument("--opening", type=float, default=70.0,
                        help="half-angle of the head's front opening in degrees; the view's "
                             "corners are 61 degrees off its axis (default: %(default)s)")
    parser.add_argument("--resolution", type=float, default=1.0,
                        help="mesh resolution factor (default: %(default)s)")
    parser.add_argument("--meshes", default="resources/s3-self-portrait")
    parser.add_argument("--textures", default="resources/s3-self-portrait")
    parser.add_argument("--map", choices=sorted(VIEWS), help="print a composition map and exit")
    parser.add_argument("--map-size", type=int, default=41)
    args = parser.parse_args()

    figure = Figure(args.planet_radius, args.dip, args.opening)
    print(figure.describe())
    if args.map:
        names = composition(figure, camera_directions(args.map_size, *VIEWS[args.map]))
        print("P planet, H back of the head (hair), i inside of the head, T torso, L legs, "
              ". nothing (back to the eye)")
        for row in names:
            print(" ".join(row))
        return

    os.makedirs(args.meshes, exist_ok=True)
    parts = {
        "planet": (planet_mesh(figure, args.resolution), "The planet"),
        "head": (head_mesh(figure, figure.head, args.resolution), "The head, open at the front"),
        "helmet": (head_mesh(figure, INNER_SHELL * figure.head, args.resolution),
                   "The inside of the head"),
        "torso": (torso_mesh(figure, args.resolution), "The torso"),
        "legs": (legs_mesh(figure, args.resolution), "The legs"),
    }
    for name, ((vertices, uvs, triangles), comment) in parts.items():
        path = os.path.join(args.meshes, f"{name}.obj")
        size, count = write_obj(path, vertices, uvs, triangles, comment)
        print(f"{path}: {count} triangles, {size / 1e6:.1f} MB")

    os.makedirs(args.textures, exist_ok=True)
    planet_texture(os.path.join(args.textures, "planet.png"))
    hair_texture(os.path.join(args.textures, "hair.png"), figure.opening)
    helmet_texture(os.path.join(args.textures, "helmet.png"))
    stripes_texture(os.path.join(args.textures, "shirt.png"),
                    [(200, 40, 40), (235, 225, 205)], count=14)
    stripes_texture(os.path.join(args.textures, "trousers.png"),
                    [(40, 60, 110), (34, 52, 98)], count=24, vertical=True)
    for name in ("planet", "hair", "helmet", "shirt", "trousers"):
        path = os.path.join(args.textures, f"{name}.png")
        print(f"{path}: {os.path.getsize(path) / 1e3:.0f} kB")


if __name__ == "__main__":
    main()
