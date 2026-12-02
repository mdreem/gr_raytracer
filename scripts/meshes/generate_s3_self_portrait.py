#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pillow"]
# ///
"""Place the self-portrait character on a small planet in each of the renderer's closed (and
open) universes, and draw the textures.

The character is modelled in Blender by scripts/meshes/blender/character.py, which writes one
OBJ per material to resources/character/ in a local frame: the camera point (on the face's
midline at eye height, 1 cm in front of the nose tip) at the origin, forward +z, up -y, right
+x, in metres. This script scales it so that its feet stand on a planet of radius rho whose
horizon dips by `dip` below the horizontal seen from the eye, places it with the eye at the
camera position, and maps every vertex into the space's Cartesian view: through normal
coordinates around the eye, so that on the 3-sphere and in hyperbolic space the figure is
undistorted and the planet an exact geodesic sphere.

Optics on the 3-sphere. Every geodesic from the eye returns to the eye after 2 pi R, arriving
from behind with its original direction. A ray leaving in direction d therefore shows, unless
it hits something on the way out, what lies at -d just behind the eye: the image is the point
reflection of the surroundings. Ahead the rays come back to hit the back of the head, hair with
the crown at the bottom of the frame; rays that rise come back from below and meet the shoulders
and upper back, and rising more than the planet's dip (cos dip = sin rho / sin(rho + H) for
planet radius rho and eye height H) the planet's far side fills the top of the frame; rays that
fall more than the dip hit the ground ahead.

Spaces (--space) and their figures, written to resources/<space>-self-portrait/:
  s3             the 3-sphere of radius R = 1: planet 0.1 R, dip 32 degrees, eye at the north
                 pole, the origin of the Cartesian view;
  flat           flat space for FlatQuotient: dip 75 degrees, the figure and planet scaled to
                 fill --fill of a cube of side --cube centred on them (size and centre printed);
  poincare       the 3-sphere for the Poincare dodecahedral space: planet 0.05 R, dip 75, the
                 eye at the centre of the dodecahedron, the figure within 0.24 R of it;
  quaternionic   the 3-sphere for the quaternionic space: the Poincare figure scaled to its
                 larger cube (planet 0.125 R), so that a turned copy shows straight ahead;
  hyperbolic     hyperbolic space of curvature radius R = 1, the Poincare ball: planet 0.16 R,
                 dip 75, and row.obj, planets of 0.3 R at 1, 2, 3 and 4 R ahead;
  seifert-weber  hyperbolic space: a planet of 0.45 R (dip 60) at the centre of the
                 Seifert-Weber dodecahedron, the figure on top (eye position printed);
  sheet          the character alone in Euclidean space, centred on the origin at mid-height,
                 in metres, for the character sheet; to resources/character-sheet/.
The character's textures go to resources/character/: skin.png (with brows and lips),
hair.png (auburn strands and locks flowing out of a crown whorl on the upper back, in the hair
cap's azimuthal layout), eyes.png, shirt.png (red and cream horizontal stripes), trousers.png (navy
twill), shoes.png (brown leather); and planet.png to resources/s3-self-portrait/.

--map VIEW prints which part each ray of a coarse grid ends on, without writing anything: the
ray directions come from the renderer's own camera (render-ray with --renderer, by default
target/release/gr_raytracer) or, on the 3-sphere, its model (camera_directions); each ray is
followed through the space (great circles; the cube's tiling, --kind; the 120 copies of the
Poincare dodecahedron; the Seifert-Weber walls, crossed as the renderer does), carried into
the figure's frame copy by copy and intersected with the meshes there.
"""
import argparse
import os

import numpy as np
from PIL import Image

CHARACTER = "resources/character"
PARTS = ("hair", "skin", "eyes", "shirt", "trousers", "shoes")
LETTERS = {"planet": "P", "hair": "H", "skin": "S", "eyes": "E", "shirt": "T", "trousers": "L",
           "shoes": "F"}
LEGEND = ("P planet, H hair, S skin (face, neck, arms), E eyes, T shirt, L trousers, F shoes")
# Extra depth of the soles below the ground, in metres of the character: the feet stand in it.
SINK = 0.006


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
    """The Cartesian view of the 3-sphere: north stereographic coordinates."""
    return x[..., 1:] / (1 + x[..., :1])


def exp_hyperbolic(p):
    """Points of the hyperboloid X_0^2 - |X|^2 = 1 of hyperbolic space of unit curvature radius
    at normal coordinates p around its origin (1, 0, 0, 0)."""
    p = np.asarray(p, dtype=float)
    r = np.linalg.norm(p, axis=-1, keepdims=True)
    direction = np.divide(p, r, out=np.zeros_like(p), where=r > 0)
    return np.concatenate([np.cosh(r), np.sinh(r) * direction], axis=-1)


def log_hyperbolic(x):
    """Normal coordinates around the origin of points of the hyperboloid."""
    spatial = x[..., 1:]
    norm = np.linalg.norm(spatial, axis=-1, keepdims=True)
    distance = np.arccosh(np.maximum(x[..., :1], 1.0))
    return np.divide(spatial * distance, norm, out=np.zeros_like(spatial), where=norm > 0)


def minkowski(a, b):
    return a[..., 0] * b[..., 0] - (a[..., 1:] * b[..., 1:]).sum(axis=-1)


def boost(direction, rapidity):
    """The Lorentz boost along the unit vector `direction`: the hyperbolic translation along the
    geodesic through the origin in that direction, by `rapidity`."""
    n = np.asarray(direction, dtype=float)
    n = n / np.linalg.norm(n)
    m = np.eye(4)
    m[0, 0] = np.cosh(rapidity)
    m[0, 1:] = m[1:, 0] = np.sinh(rapidity) * n
    m[1:, 1:] += (np.cosh(rapidity) - 1) * np.outer(n, n)
    return m


def to_ball(x):
    """The Cartesian view of hyperbolic space: the Poincare ball."""
    return x[..., 1:] / (1 + x[..., :1])


def rotation4(axis, angle):
    """The rotation by `angle` about `axis` through the origin, acting on (X_0, X_1, X_2, X_3)."""
    a = np.asarray(axis, dtype=float)
    a = a / np.linalg.norm(a)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    m = np.eye(4)
    m[1:, 1:] = np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k
    return m


def quaternion_product(a, b):
    """Products of quaternions (w, x, y, z), broadcast over leading axes."""
    w1, x1, y1, z1 = np.moveaxis(a, -1, 0)
    w2, x2, y2, z2 = np.moveaxis(b, -1, 0)
    return np.stack([
        w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
        w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
        w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
    ], axis=-1)


# ---------------------------------------------------------------------------- the character


def load_obj(path):
    """Vertices, texture coordinates (one per vertex) and triangles of an OBJ file written by
    character.py, whose faces use matching v and vt indices."""
    vertices, uvs, faces = [], [], []
    with open(path) as source:
        for line in source:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "v":
                vertices.append([float(x) for x in fields[1:4]])
            elif fields[0] == "vt":
                uvs.append([float(x) for x in fields[1:3]])
            elif fields[0] == "f":
                faces.append([int(f.split("/")[0]) - 1 for f in fields[1:4]])
    return np.array(vertices), np.array(uvs), np.array(faces)


class Character:
    """The Blender character's parts, in its local frame (camera point at the origin, metres)."""

    def __init__(self, directory=CHARACTER):
        self.parts = {name: load_obj(os.path.join(directory, f"{name}.obj")) for name in PARTS}
        everything = np.vstack([v for v, _, _ in self.parts.values()])
        self.top, self.soles = everything[:, 1].min(), everything[:, 1].max()
        # The footprint: how far the soles reach from the vertical through the eye.
        shoes = self.parts["shoes"][0]
        bottom = shoes[shoes[:, 1] > self.soles - 0.02]
        self.reach = np.hypot(bottom[:, 0], bottom[:, 2]).max()
        self.centre = (everything.min(axis=0) + everything.max(axis=0)) / 2
        self.radius = np.linalg.norm(everything - self.centre, axis=1).max()


# ---------------------------------------------------------------------------- the figure


class Figure:
    """The character standing on its planet, in one of the spaces: "s3" (the unit 3-sphere),
    "flat" or "hyperbolic" (unit curvature radius). Shapes are built in normal coordinates p
    around the eye, which in flat space are the points themselves, then placed by `place`."""

    def __init__(self, character, planet_radius, dip_degrees, space):
        self.character = character
        self.space = space
        self.flat = space == "flat"
        self.hyperbolic = space == "hyperbolic"
        # Flat scenes: scene units per unit of the figure's own (set to fill the cube).
        self.unit = 1.0
        # Where a hyperbolic figure is placed: an isometry of the hyperboloid applied to the
        # figure built around the eye at the origin.
        self.frame = np.eye(4)
        self.rho = planet_radius
        dip = np.radians(dip_degrees)
        # Tangent from the eye to the planet: cos(dip) = sin(rho) / sin(D) on S^3, D the
        # distance between eye and planet centre; rho / D in flat space, sinh(rho) / sinh(D) in
        # hyperbolic space.
        if self.flat:
            self.distance = planet_radius / np.cos(dip)
        elif self.hyperbolic:
            self.distance = np.arcsinh(np.sinh(planet_radius) / np.cos(dip))
        else:
            self.distance = np.arcsin(np.sin(planet_radius) / np.cos(dip))
        self.eye_height = self.distance - planet_radius
        # Metres of the character to units of the space: the soles a little below the planet's
        # surface under the outermost point of the footprint, so that the feet stand in it.
        scale = self.eye_height / character.soles
        r = character.reach * scale
        drop = planet_radius - np.sqrt(planet_radius**2 - r**2)
        self.scale = (self.eye_height + drop) / (character.soles - SINK)
        planet_centre_direction = np.array([0.0, 1.0, 0.0])
        if self.flat:
            self.planet_centre = self.distance * planet_centre_direction
        elif self.hyperbolic:
            self.planet_centre = exp_hyperbolic(self.distance * planet_centre_direction)
        else:
            self.planet_centre = exp_north(self.distance * planet_centre_direction)

    def coordinates(self, x):
        """Normal coordinates around the eye of points x of the scene's model (S^3 in R^4, the
        hyperboloid, or flat scene coordinates)."""
        if self.hyperbolic:
            return log_hyperbolic(x @ np.linalg.inv(self.frame).T)
        return x / self.unit if self.flat else log_north(x)

    def place(self, p):
        """The scene's Cartesian view of the points at normal coordinates p."""
        if self.hyperbolic:
            return to_ball(exp_hyperbolic(p) @ self.frame.T)
        return self.unit * p if self.flat else to_view(exp_north(p))

    def planet_f(self, x):
        """Signed distance from the planet (negative inside) of points x of the scene's model."""
        if self.flat:
            return np.linalg.norm(x / self.unit - self.planet_centre, axis=-1) - self.rho
        if self.hyperbolic:
            x = x @ np.linalg.inv(self.frame).T
            return np.arccosh(np.maximum(minkowski(x, self.planet_centre), 1.0)) - self.rho
        return np.arccos(np.clip(x @ self.planet_centre, -1, 1)) - self.rho

    def part(self, name):
        """A part of the character, placed: vertices in the Cartesian view, uvs, triangles."""
        vertices, uvs, faces = self.character.parts[name]
        return self.place(self.scale * vertices), uvs, faces

    def describe(self):
        unit = "(flat units)" if self.flat else "R"
        u = self.unit
        height = (self.character.soles - self.character.top) * self.scale * u
        head = 0.235 * self.scale * u
        return (
            f"planet radius {self.rho * u:.5g}, eye height {self.eye_height * u:.5g}, distance "
            f"eye-planet centre {self.distance * u:.5g} {unit}; the character "
            f"{height:.5g} tall, head {head:.5g}, {self.scale * u:.5g} {unit} per metre"
        )


# ---------------------------------------------------------------------------- intersection


class Caster:
    """The character's triangles in normal coordinates around the eye, for intersecting
    straight segments with them."""

    def __init__(self, figure):
        names, triangles = [], []
        for index, name in enumerate(PARTS):
            vertices, _, faces = figure.character.parts[name]
            triangles.append(figure.scale * vertices[faces])
            names += [index] * len(faces)
        self.triangles = np.vstack(triangles)
        self.part = np.array(names)
        self.low = self.triangles.min(axis=1)
        self.high = self.triangles.max(axis=1)
        self.centre = figure.scale * figure.character.centre
        self.radius = figure.scale * figure.character.radius

    def near(self, p0, p1):
        """Whether the segments p0 -> p1 (arrays) may meet the character."""
        length = np.linalg.norm(p1 - p0, axis=-1)
        return np.linalg.norm(p0 - self.centre, axis=-1) < self.radius + length

    def segment(self, p0, p1):
        """The first triangle the segment p0 -> p1 meets: (fraction along it, part), or None."""
        low, high = np.minimum(p0, p1), np.maximum(p0, p1)
        candidates = np.nonzero(np.all((self.low <= high) & (self.high >= low), axis=1))[0]
        if len(candidates) == 0:
            return None
        t = self.triangles[candidates]
        d = p1 - p0
        e1, e2 = t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]
        h = np.cross(d, e2)
        a = (e1 * h).sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = 1.0 / a
            s = p0 - t[:, 0]
            u = f * (s * h).sum(axis=1)
            q = np.cross(s, e1)
            v = f * (q * d).sum(axis=1)
            w = f * (q * e2).sum(axis=1)
        hit = (np.abs(a) > 1e-30) & (u >= 0) & (v >= 0) & (u + v <= 1) & (w >= 0) & (w <= 1)
        if not hit.any():
            return None
        best = np.argmin(np.where(hit, w, np.inf))
        return w[best], PARTS[self.part[candidates[best]]]


def first_event(figure, caster, s, x, copies):
    """What a ray sampled at arc lengths s, model points x (each already carried into the
    domain, its copy's frame) and copy labels `copies` meets first: (index of the sample before
    it, name), or None. Only consecutive samples within one copy count."""
    p = figure.coordinates(x)
    f = figure.planet_f(x)
    # Normal coordinates jump where a copy's frame does not reach (the antipode on S^3).
    length = np.linalg.norm(p[1:] - p[:-1], axis=-1)
    same = (copies[:-1] == copies[1:]) & (length < 4 * np.median(length))
    events = []
    enter = np.nonzero(same & (f[:-1] > 0) & (f[1:] <= 0))[0]
    if len(enter):
        events.append((s[enter[0]], enter[0], "planet"))
    for k in np.nonzero(same & caster.near(p[:-1], p[1:]))[0]:
        if events and s[k] > events[0][0]:
            break
        hit = caster.segment(p[k], p[k + 1])
        if hit:
            events.append((s[k] + hit[0] * (s[k + 1] - s[k]), k, hit[1]))
            break
    if not events:
        return None
    _, k, name = min(events)
    return k, name


# ---------------------------------------------------------------------------- composition maps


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


VIEWS = {
    # name: (theta, phi, psi) for the renderer's --theta, --phi, --psi on the 3-sphere
    "forward": (0.0, 0.0, 0.0),
    "up": (np.pi / 6, -np.pi / 2, np.pi / 2),
    "upright": (0.0, 0.0, np.pi),
}

# The flat views, for a camera at the origin of Euclidean space, whose tetrad there differs from
# the 3-sphere's: forward along +z with image up -y, and 50 degrees to the right (+x) and 15
# degrees up, with a level horizon. As the README's render commands give them.
FLAT_VIEWS = {
    "forward": ("3.1416", "0", "1.5708"),
    "diagonal": ("2.2407", "-1.9073", "-0.2139"),
}

# The same views for a camera in the Poincare space or hyperbolic space, whose tetrads are the
# 3-sphere's.
CURVED_VIEWS = {
    "forward": ("0", "0", "0"),
    "diagonal": ("0.9009", "-0.3365", "0.2139"),
}
POINCARE_RADIUS = 10.0
SEIFERT_WEBER_RADIUS = 1.0


def renderer_directions(renderer, n, angles, geometry, camera="0,0,0"):
    """The ray directions of an n x n grid of pixels, read off the renderer's own camera at
    `camera` (Cartesian view): the first step of `render-ray` for each pixel, in a scene without
    objects whose geometry is the TOML table `geometry`. The cameras are conformal, so these
    are also the directions in normal coordinates around the camera."""
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        scene = os.path.join(tmp, "empty.toml")
        with open(scene, "w") as out:
            out.write(
                "celestial_temperature = 0.0\nobjects = []\n[celestial_texture.BlackBody]\n"
                f"beaming_exponent = 0.0\n{geometry}"
            )
        theta, phi, psi = angles
        csv = os.path.join(tmp, "ray.csv")
        directions = np.zeros((n, n, 3))
        for row in range(n):
            for col in range(n):
                subprocess.run(
                    [renderer, f"--width={n}", f"--height={n}", f"--camera-position={camera}",
                     f"--theta={theta}", f"--phi={phi}", f"--psi={psi}", "--config-file", scene,
                     "render-ray", "--row", str(row), "--col", str(col), "--filename", csv],
                    check=True, capture_output=True,
                )
                steps = np.loadtxt(csv, delimiter=",", skiprows=1)
                directions[row, col] = normalise(steps[1, 3:6] - steps[0, 3:6])
    return directions


def s3_trace(figure, caster):
    """Along the great circle, one circuit from the eye."""
    ds = caster.radius / 40
    s = np.arange(ds, 2 * np.pi + ds, ds)

    def trace(d):
        x = np.cos(s)[:, None] * np.array([1.0, 0, 0, 0]) + np.sin(s)[:, None] * np.concatenate([[0.0], d])
        event = first_event(figure, caster, s, x, np.zeros(len(s), dtype=int))
        return (event[1], " ") if event else (None, ".")

    return trace


def flat_twist(kind):
    """The linear part of the z faces' gluing of a FlatQuotient of this kind."""
    return {
        "ThreeTorus": np.diag([1.0, 1.0, 1.0]),
        "HalfTurn": np.diag([-1.0, -1.0, 1.0]),
        "MirrorFlip": np.diag([-1.0, 1.0, 1.0]),
    }[kind]


def flat_trace(figure, caster, kind, size, centre, max_distance):
    """Straight through the cover, each sample carried into the cube by the gluings of the copy
    it is in. The copy label is its distance in cubes (the largest offset along the axes), the
    part's letter lower case in copies turned or mirrored by the z faces' gluing."""
    twist = flat_twist(kind)
    centre = np.asarray(centre)
    ds = caster.radius * figure.unit / 40
    s = np.arange(0.0, max_distance, ds)

    def trace(d):
        p = s[:, None] * d
        cell = np.round((p - centre) / size).astype(int)
        q = p - centre - size * cell * np.array([1, 1, 0])
        odd = (cell[:, 2] % 2 == 1)[:, None]
        q = np.where(odd, q @ twist.T, q)
        x = centre + q - size * cell * np.array([0, 0, 1])
        labels = cell[:, 0] * 1_000_000 + cell[:, 1] * 1000 + cell[:, 2]
        event = first_event(figure, caster, s, x, labels)
        if not event:
            return None, "."
        k, name = event
        if kind != "ThreeTorus" and cell[k, 2] % 2 == 1:
            name = name + "~"
        return name, str(min(np.abs(cell[k]).max(), 9))

    return trace


def binary_icosahedral():
    """The 120 elements of I*, turned as SphericalQuotientKind::PoincareDodecahedral turns them:
    by a rotation about x that takes (0, 1, 1/phi), the direction of a face, to +z."""
    import itertools

    golden = (1 + 5 ** 0.5) / 2
    elements = [s * np.eye(4)[a] for a in range(4) for s in (1, -1)]
    elements += [np.array(signs) / 2 for signs in itertools.product((1, -1), repeat=4)]
    values = (golden, 1.0, 1 / golden, 0.0)
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j] for i in range(4) for j in range(i + 1, 4))
        if inversions % 2:
            continue
        for signs in itertools.product((1, -1), repeat=3):
            element = np.zeros(4)
            for slot, value in zip(permutation, values):
                element[slot] = value / 2
            for slot, sign in zip(permutation[:3], signs):
                element[slot] *= sign
            elements.append(element)
    towards = np.array([0.0, 1.0, 1 / golden])
    angle = np.arccos(towards[2] / np.linalg.norm(towards))
    r = np.array([np.cos(angle / 2), np.sin(angle / 2), 0.0, 0.0])
    conjugate = r * np.array([1, -1, -1, -1])
    return np.array([quaternion_product(quaternion_product(r, g), conjugate) for g in elements])


def poincare_trace(figure, caster):
    """Along the great circle for half a turn, after which the ray is back at the eye (-1 is in
    I*): each sample carried into the dodecahedron by the inverse of the nearest group element.
    The copy label is the ring of that element around 1: 0 the eye's own, 1 the 12 across the
    faces, then those at 60, 72, 90, 108, 120 and 144 degrees, 8 the copy centred on the
    antipode, the eye's own seen from behind."""
    group = binary_icosahedral()
    rings = np.array([1.0, np.cos(np.pi / 5), 0.5, np.cos(2 * np.pi / 5), 0.0,
                      -np.cos(2 * np.pi / 5), -0.5, -np.cos(np.pi / 5), -1.0])
    ds = caster.radius / 30
    s = np.arange(ds, np.pi + ds, ds)

    def trace(d):
        x = np.cos(s)[:, None] * np.array([1.0, 0, 0, 0]) + np.sin(s)[:, None] * np.concatenate([[0.0], d])
        nearest = np.argmax(x @ group.T, axis=1)
        here = quaternion_product(group[nearest] * np.array([1, -1, -1, -1]), x)
        event = first_event(figure, caster, s, here, nearest)
        if not event:
            return None, "."
        k, name = event
        return name, str(np.argmin(np.abs(rings - group[nearest[k]][0])))

    return trace


def seifert_weber():
    """Inward unit normals N (<X, N> >= 0 inside) and pairings of the faces of the Seifert-Weber
    dodecahedron, as HyperbolicQuotientKind::SeifertWeber builds them: one face facing +z,
    opposite faces glued by the translation along the face's axis by twice the inradius after
    three tenths of a turn about it."""
    golden = (1 + 5 ** 0.5) / 2
    axes = []
    for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        axes += [(0, a, b / golden), (a / golden, 0, b), (a, b / golden, 0)]
    axes = normalise(np.array(axes, dtype=float))
    towards = normalise(np.array([0.0, 1.0, 1 / golden]))
    turn = rotation4([1, 0, 0], np.arccos(towards[2]))[1:, 1:]
    axes = axes @ turn.T
    inradius = np.arccosh(np.sqrt((1 + np.cos(2 * np.pi / 5)) / (1 - 1 / 5 ** 0.5)))
    normals = np.array([np.concatenate([[np.sinh(inradius)], np.cosh(inradius) * a]) for a in axes])
    pairings = [boost(a, -2 * inradius) @ rotation4(a, 3 * np.pi / 5) for a in axes]
    return normals, pairings


def seifert_weber_trace(figure, caster, max_distance):
    """Copy by copy: the geodesic followed through the dodecahedron, carried back across each
    wall by the face's pairing as the renderer does. The copy label is the number of walls
    crossed (9: nine or more)."""
    normals, pairings = seifert_weber()
    ds = caster.radius / 30

    def trace(d):
        # The eye and its ray: the camera's coordinate frame is the ball's, and the figure's
        # frame is a boost along y, which keeps directions at the eye.
        x = figure.frame @ np.array([1.0, 0, 0, 0])
        v = figure.frame @ np.concatenate([[0.0], d])
        travelled, crossed, entered = 0.0, 0, None
        while travelled < max_distance:
            a, b = minkowski(x, normals), minkowski(v, normals)
            with np.errstate(divide="ignore", invalid="ignore"):
                exits = np.where((b < 0) & (-a / b < 1), np.arctanh(np.clip(-a / b, 0, 1)), np.inf)
            if entered is not None:
                exits[entered] = np.inf
            face = int(np.argmin(exits))
            length = min(exits[face], max_distance - travelled)
            s = np.linspace(0.0, length, max(2, int(length / ds) + 2))
            points = np.cosh(s)[:, None] * x + np.sinh(s)[:, None] * v
            event = first_event(figure, caster, s, points, np.zeros(len(s), dtype=int))
            if event:
                return event[1], str(min(crossed, 9))
            x, v = np.cosh(length) * x + np.sinh(length) * v, np.sinh(length) * x + np.cosh(length) * v
            travelled += length
            if length == exits[face]:
                x, v = pairings[face] @ x, pairings[face] @ v
                entered = int(np.argmin(np.linalg.norm(normals[:, 1:] + normals[face, 1:], axis=1)))
                crossed += 1
                x = x / np.sqrt(minkowski(x, x))
        return None, "."

    return trace


# ---------------------------------------------------------------------------- meshes

# The planets of the plain hyperbolic scene, as (distance from the eye, degrees to the right of
# ahead), at eye level; and their radius, in units of R.
HYPERBOLIC_ROW = [(1.0, -28.0), (2.0, -5.0), (3.0, 10.0), (4.0, 22.0)]
HYPERBOLIC_ROW_RADIUS = 0.3


def write_obj(path, vertices, uvs, triangles, comment, units):
    # Drop the slivers of lat-long grids at their poles: the renderer rejects triangles
    # without area.
    a, b, c = (vertices[triangles[:, k]] for k in range(3))
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1)
    triangles = triangles[area > 1e-6 * np.median(area)]
    with open(path, "w") as out:
        out.write(f"# {comment}, by scripts/meshes/generate_s3_self_portrait.py.\n")
        out.write(f"# Vertices {units}.\n")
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
    if figure.flat:
        return figure.place(figure.planet_centre + figure.rho * directions), uv, triangles
    if figure.hyperbolic:
        # Exact geodesic sphere: the sphere around the origin, translated along y.
        points = exp_hyperbolic(figure.rho * directions) @ boost([0, 1, 0], figure.distance).T
        return to_ball(points @ figure.frame.T), uv, triangles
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


def row_mesh(resolution):
    """The planets of the plain hyperbolic scene: exact spheres of radius
    HYPERBOLIC_ROW_RADIUS, at their distances ahead, at eye level."""
    rows, cols = int(32 * resolution), int(64 * resolution)
    directions, uv, triangles = lat_long(rows, cols, ([0, -1, 0], [0, 0, -1], [1, 0, 0]))
    vertices, uvs, faces = [], [], []
    for distance, degrees in HYPERBOLIC_ROW:
        angle = np.radians(degrees)
        towards = [np.sin(angle), 0.0, np.cos(angle)]
        points = exp_hyperbolic(HYPERBOLIC_ROW_RADIUS * directions) @ boost(towards, distance).T
        faces.append(triangles + sum(len(v) for v in vertices))
        vertices.append(to_ball(points))
        uvs.append(uv)
    return np.vstack(vertices), np.vstack(uvs), np.vstack(faces)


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


# The character's texture layouts (see scripts/meshes/blender/character.py), in metres: what
# a texel spans decides how fine the drawn detail may be. At 640 x 640 the character sheet's
# full-length views show about 3.2 mm per pixel and the head close-ups about 0.45 mm; the
# renderer samples textures bilinearly without mipmaps, so detail much finer than a pixel at the
# distance it is seen from shows as noise and is kept faint.
HAIR_REACH = np.radians(162)  # the rim of the hair map, from the back of the head
# Charts and shapes, as in character.py (heights there are above the soles, Blender's z; the
# camera point is at CAMERA_POINT in its frame, x to the figure's left, y back, z up).
CAMERA_POINT = (0.0, -0.128, 1.629)
SKIN_TOP, SKIN_HEAD_SPAN, SKIN_HEAD_V = -0.12, 0.37, 0.5  # head and neck: metres below the camera
WRIST_BELOW_CAMERA = 1.629 - 0.862
SHIRT_TOP, SHIRT_SPAN = 1.49, 0.62
SHIRT_TORSO_V, SHIRT_SLEEVE_V, SHIRT_LINING_V = 0.66, 0.68, 0.95
SHIRT_SLEEVE_SPAN, SLEEVE_CAP, SLEEVE_LENGTH, SLEEVE_TILT = 0.27, 0.04, 0.19, 0.018
SHIRT_HEM, COLLAR_Z, COLLAR_DROP = 0.885, 1.466, 0.012
ARMHOLE_POINT = np.array([0.160, 0.0, 1.40])
ARMHOLE_NORMAL = np.array([1.0, 0.0, -0.32]) / np.hypot(1.0, 0.32)
SLEEVE_ORIGIN = np.array([0.168, 0.012, 1.388])  # the shoulder joint; the upper arm to the elbow
SLEEVE_AXIS = np.array([0.058, 0.022, -0.288]) / np.linalg.norm([0.058, 0.022, -0.288])
TROUSERS_TOP, TROUSERS_SPAN, TROUSERS_LINING_V, TROUSERS_ROUND = 1.03, 1.0, 0.95, 0.42
HEM_FRONT, HEM_BACK = 0.075, 0.038
SHOE_UPPER_V = 0.14
HEAD_CENTRE_BELOW_CAMERA = 0.002
HEAD_AXES = np.array([0.079, 0.099, 0.118])
# How far from the back of the head the hair reaches (degrees) against the angle from up, as
# HAIRLINE in character.py.
HAIRLINE = [(0, 156), (30, 152), (55, 141), (75, 121), (90, 99), (105, 81), (125, 71),
            (150, 66), (180, 65)]
# The eyes' opening between the lids (degrees from the eye's axis): half its width, the upper
# and the lower lid in the middle, as EYE_OPENING in character.py.
EYE_OPENING = (52.0, 24.0, 25.0)


def smoothstep(edge0, edge1, x):
    t = np.clip((x - edge0) / (edge1 - edge0), 0, 1)
    return t * t * (3 - 2 * t)


def hairline(gamma):
    """The hair's reach from the back of the head at gamma (radians from up), as character.py
    draws it: a monotone cubic through HAIRLINE, flat at the top and the nape, with the locks'
    tips."""
    g = np.degrees(np.abs(np.arctan2(np.sin(gamma), np.cos(gamma))))
    knots = np.array(HAIRLINE, dtype=float)
    xs, ys = knots[:, 0], knots[:, 1]
    slopes = np.diff(ys) / np.diff(xs)
    inner = np.where(slopes[:-1] * slopes[1:] > 0, (slopes[:-1] + slopes[1:]) / 2, 0.0)
    tangents = np.concatenate([[0.0], inner, [0.0]])
    i = np.clip(np.searchsorted(xs, g) - 1, 0, len(xs) - 2)
    w = xs[i + 1] - xs[i]
    t = (g - xs[i]) / w
    value = ((2 * t**3 - 3 * t**2 + 1) * ys[i] + (t**3 - 2 * t**2 + t) * w * tangents[i]
             + (-2 * t**3 + 3 * t**2) * ys[i + 1] + (t**3 - t**2) * w * tangents[i + 1])
    return np.radians(value + hair_tips(g, np.degrees(np.arctan2(np.sin(gamma), np.cos(gamma)))))


def hair_tips(g, signed):
    """The locks' tips past the smooth hairline (degrees), as hair_tips in character.py."""
    nape = smoothstep(135.0, 165.0, g) * 2.5 * ((1 + np.cos(2 * np.pi * signed / 17.0)) / 2) ** 2
    return nape


def lid_edges(h):
    """The lower and upper lids' edges (degrees up from the eye's axis) at h degrees across."""
    half, upper, lower = EYE_OPENING
    t = np.clip(np.abs(h) / half, 0, 1)
    return -lower * (1 - t * t) ** 0.8, upper * (1 - t * t) ** 0.6


def noise(shape, seed, falloff):
    """fractal_noise centred on zero, unit standard deviation."""
    field = fractal_noise(shape, seed, falloff)
    return (field - field.mean()) / field.std()


def load_obj_extra(path):
    """load_obj with the bake key and ambient occlusion character.py writes after each texture
    coordinate (key 0, occlusion 1 where missing), and the marks in its comments: (name,
    centre, axis, normal, length, width) in the renderer's frame."""
    keys, ao, marks = [], [], []
    with open(path) as source:
        for line in source:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "vt":
                keys.append(float(fields[3]) if len(fields) > 3 else 0.0)
                ao.append(float(fields[4]) if len(fields) > 4 else 1.0)
            elif fields[:2] == ["#", "mark"]:
                values = [float(x) for x in fields[3:]]
                marks.append((fields[2], np.array(values[0:3]), np.array(values[3:6]),
                              np.array(values[6:9]), values[9], values[10]))
    vertices, uvs, faces = load_obj(path)
    return vertices, uvs, faces, np.array(keys), np.array(ao), marks


def bake(part, size, light, outer=None, occlusion=0.0):
    """Soft light painted into a part's texture, since the renderer shows the textures as they
    are. Each texel takes the outermost surface that maps to it (the largest bake key written
    with the texture coordinates, or `outer` of the points), its smoothly interpolated normal,
    a light mostly from above (`light`: weights of the normal's components up and forward, a
    function of the points, normals and texture coordinates and its weight, and the weight of a
    cavity term that darkens hollows such as the eye sockets, under the nose and the lips and
    the hair's edge, and lifts ridges a little), and the ambient occlusion character.py
    computed, darkening by `occlusion` where it is enclosed (under the arms, between the
    fingers and the legs, under the shirt's hem and the collar). Returns the shade (1 where no
    triangle covers a texel), and the texels' points and normals (NaN where none)."""
    vertices, uvs, faces, keys, ao, _ = load_obj_extra(os.path.join(CHARACTER, f"{part}.obj"))
    e1 = vertices[faces[:, 1]] - vertices[faces[:, 0]]
    e2 = vertices[faces[:, 2]] - vertices[faces[:, 0]]
    face_normals = np.cross(e1, e2)
    # Vertices at the same place (copies along the texture's seams) share their normal.
    _, same = np.unique(np.round(vertices, 7), axis=0, return_inverse=True)
    same = same.ravel()
    shared = np.zeros((same.max() + 1, 3))
    for k in range(3):
        np.add.at(shared, same[faces[:, k]], face_normals)
    normals = normalise(shared[same] + 1e-30)
    # Cavities: how far each vertex stands out of its mesh smoothed over a few millimetres.
    neighbours = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    neighbours = same[np.concatenate([neighbours, neighbours[:, ::-1]])]
    count = np.bincount(neighbours[:, 0], minlength=len(shared))[:, None]
    places = np.zeros((len(shared), 3))
    places[same] = vertices
    smooth = places.copy()
    for _ in range(12):
        total = np.zeros_like(places)
        np.add.at(total, neighbours[:, 0], smooth[neighbours[:, 1]])
        smooth = np.where(count > 0, total / np.maximum(count, 1), smooth)
    cavity = np.clip(((places - smooth)[same] * normals).sum(axis=1) / 0.0015, -1, 0.25)
    up, forward = -normals[:, 1], normals[:, 2]
    out = light[2](vertices, normals, uvs)
    level = 1 + light[0] * up + light[1] * forward + light[3] * out + light[4] * cavity
    level = level * (1 - occlusion * (1 - ao))
    key = outer(vertices) if outer else keys
    shade = np.ones((size, size))
    position = np.full((size, size, 3), np.nan)
    normal = np.full((size, size, 3), np.nan)
    depth = np.full((size, size), -np.inf)
    texel = uvs * size - 0.5
    for f in faces:
        t = texel[f].copy()
        if t[:, 0].max() - t[:, 0].min() > size / 2:  # across the u seam
            t[t[:, 0] < size / 2, 0] += size
        x0, y0 = np.floor(t.min(axis=0)).astype(int)
        x1, y1 = np.ceil(t.max(axis=0)).astype(int)
        xs, ys = np.meshgrid(np.arange(x0, x1 + 1), np.arange(y0, y1 + 1))
        d = (t[1, 0] - t[0, 0]) * (t[2, 1] - t[0, 1]) - (t[2, 0] - t[0, 0]) * (t[1, 1] - t[0, 1])
        if abs(d) < 1e-12:
            continue
        b1 = ((xs - t[0, 0]) * (t[2, 1] - t[0, 1]) - (t[2, 0] - t[0, 0]) * (ys - t[0, 1])) / d
        b2 = ((t[1, 0] - t[0, 0]) * (ys - t[0, 1]) - (xs - t[0, 0]) * (t[1, 1] - t[0, 1])) / d
        b0 = 1 - b1 - b2
        inside = (b0 >= -0.02) & (b1 >= -0.02) & (b2 >= -0.02) & (ys >= 0) & (ys < size)
        if not inside.any():
            continue
        b = np.stack([b0[inside], b1[inside], b2[inside]], axis=-1)
        px, py = np.clip(xs[inside], 0, None) % size, ys[inside]
        k = b @ key[f]
        nearer = k > depth[py, px]
        px, py, k, b = px[nearer], py[nearer], k[nearer], b[nearer]
        depth[py, px] = k
        shade[py, px] = b @ level[f]
        position[py, px] = b @ vertices[f]
        normal[py, px] = b @ normals[f]
    return shade, position, normalise(normal)


def head_light(vertices, normals, uvs):
    """The normal's component out from the head's vertical axis, on the head and neck."""
    radial = vertices * np.array([1.0, 0.0, 1.0]) - np.array([0.0, 0.0, HEAD_CENTRE_Z])
    return (normalise(radial + 1e-12) * normals).sum(axis=1) * (uvs[:, 1] < SKIN_HEAD_V)


def no_light(vertices, normals, uvs):
    return 0.0


def figure_point(p):
    """Points of the renderer's frame in Blender's (x to the figure's left, y back, z up from the
    soles), as character.py builds the body."""
    return np.stack([-p[..., 0], -p[..., 2] + CAMERA_POINT[1], CAMERA_POINT[2] - p[..., 1]], axis=-1)


# The head's centre in the character's frame: behind the camera point (forward is +z).
HEAD_CENTRE_Z = -0.128


def flow_lic(field, flow, steps, step):
    """Line integral convolution: `field` averaged along the streamlines of `flow` (unit
    vectors in texels, (du, dv)), `steps` each way of `step` texels, with a tapered kernel."""
    size = field.shape[0]
    ys, xs = np.mgrid[0:size, 0:size].astype(float)
    total = field.copy()
    weights = 1.0
    for sign in (1.0, -1.0):
        x, y = xs.copy(), ys.copy()
        for i in range(1, steps + 1):
            ix = np.clip(x.round().astype(int), 0, size - 1)
            iy = np.clip(y.round().astype(int), 0, size - 1)
            x = x + sign * step * flow[0][iy, ix]
            y = y + sign * step * flow[1][iy, ix]
            x0, y0 = np.floor(x).astype(int), np.floor(y).astype(int)
            fx, fy = x - x0, y - y0
            x0c, x1c = np.clip(x0, 0, size - 1), np.clip(x0 + 1, 0, size - 1)
            y0c, y1c = np.clip(y0, 0, size - 1), np.clip(y0 + 1, 0, size - 1)
            sample = ((field[y0c, x0c] * (1 - fx) + field[y0c, x1c] * fx) * (1 - fy)
                      + (field[y1c, x0c] * (1 - fx) + field[y1c, x1c] * fx) * fy)
            w = np.cos(0.5 * np.pi * i / (steps + 1)) ** 2
            total += w * sample
            weights += w
    return total / weights


def hair_texture(path, size=2048):
    """The hair cap's azimuthal map, centred on the back of the head: radius 0.5 is HAIR_REACH
    from the back; the polar angle beta from the back (-z), gamma from up (-y) towards +x.

    The hair grows out of a crown whorl on the upper back: it turns round the whorl close to it
    and then runs away from it, down the back and the sides and forward over the top, where it
    is combed a little to the figure's left; the direction wanders slowly. Strands and locks are
    noise smeared along that flow (line integral convolution), so they keep their width
    everywhere instead of fanning out from the crown. The colour darkens towards the roots at the
    crown and lightens towards the tips, drifts between copper and a deeper auburn, and a sheen
    of bright strands runs across the upper back; light from above and the cap's shape are
    painted in (bake)."""
    shape = (size, size)
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)

    def to_point(u, v):
        du, dv = 0.5 - u, 0.5 - v
        beta = np.clip(np.hypot(du, dv) / 0.5, 0, 1) * HAIR_REACH
        gamma = np.arctan2(du, dv)
        return np.stack([np.sin(beta) * np.sin(gamma), -np.sin(beta) * np.cos(gamma),
                         -np.cos(beta)], axis=-1), beta, gamma

    def to_uv(p):
        beta = np.arccos(np.clip(-p[..., 2], -1, 1))
        gamma = np.arctan2(p[..., 0], -p[..., 1])
        r = 0.5 * beta / HAIR_REACH
        return 0.5 - r * np.sin(gamma), 0.5 - r * np.cos(gamma)

    point, beta, gamma = to_point(u, v)
    crown = normalise(np.array([0.12, -0.55, -0.83]))
    to_crown = np.arccos(np.clip(point @ crown, -1, 1))
    away = normalise(point * (point @ crown)[..., None] - crown + 1e-9)
    # Combed to the figure's left over the front of the top.
    top_front = smoothstep(0.0, 0.5, -point[..., 1]) * smoothstep(0.0, 0.6, point[..., 2])
    away = away + (0.45 * top_front)[..., None] * np.array([-1.0, 0.0, 0.0])
    away = normalise(away - point * (away * point).sum(-1, keepdims=True))
    # The whorl: the hair turns round the crown only close to it, more on one side than the
    # other, and the direction wanders, so that it does not read as a drawn spiral.
    ref = normalise(np.cross(crown, [1.0, 0.0, 0.0]))
    around = np.arctan2(point @ np.cross(crown, ref), point @ ref)
    twist = (0.95 * np.exp(-to_crown / 0.17) * (1 + 0.35 * np.sin(around + 0.7))
             + 0.3 * noise(shape, 25, 2.2))
    side = np.cross(point, away)
    direction = away * np.cos(twist)[..., None] + side * np.sin(twist)[..., None]
    # The flow in texels: the texture coordinates a short step along it.
    eps = 1e-3
    u1, v1 = to_uv(normalise(point + eps * direction))
    flow = np.stack([u1 - u, v1 - v])
    flow /= np.maximum(np.hypot(flow[0], flow[1]), 1e-12)
    rng = np.random.default_rng(3)
    fine = rng.normal(size=shape)
    fine = (fine + np.roll(fine, 1, 0) + np.roll(fine, 1, 1) + np.roll(np.roll(fine, 1, 0), 1, 1)) / 4
    strands = flow_lic(fine, flow, 24, 1.5)
    strands = (strands - strands.mean()) / strands.std()
    # Locks about 6 mm wide: noise of that scale, smeared along the flow much further.
    spectrum = np.fft.fft2(rng.normal(size=shape))
    f2 = np.fft.fftfreq(size)[:, None] ** 2 + np.fft.fftfreq(size)[None, :] ** 2
    coarse = np.real(np.fft.ifft2(spectrum * np.exp(-2 * (np.pi * 7) ** 2 * f2)))
    coarse /= coarse.std()
    locks = flow_lic(np.tanh(1.5 * coarse), flow, 40, 4.0)
    locks = (locks - locks.mean()) / locks.std()
    shade = 1 + 0.16 * np.tanh(strands) + 0.12 * np.tanh(locks)
    # Darker between locks, where they part.
    shade *= 1 - 0.08 * smoothstep(-0.8, -1.8, locks)
    reach = beta / np.maximum(hairline(gamma), 1e-6)
    shade *= 0.82 + 0.16 * smoothstep(0.0, 0.5, to_crown) + 0.08 * smoothstep(0.6, 1.0, reach)
    hue = smoothstep(-1.5, 1.5, noise(shape, 24, 2.4))[..., None]
    base = np.array([168, 74, 34]) * (1 - hue) + np.array([126, 54, 28]) * hue
    rgb = base * shade[..., None]
    band = np.exp(-((point[..., 1] + 0.45) / 0.18) ** 2)
    glints = np.clip(strands, 0, None) ** 2 / 4
    sheen = (band * (0.3 + 0.7 * np.clip(glints, 0, 1)) * smoothstep(-1.0, 0.5, locks))[..., None]
    rgb = rgb * (1 + 0.25 * sheen) + 26 * sheen
    centre = np.array([0.0, HEAD_CENTRE_BELOW_CAMERA, HEAD_CENTRE_Z])
    light, _, _ = bake("hair", size, (0.16, 0.0, no_light, 0.0, 0.10),
                       outer=lambda p: np.linalg.norm(p - centre, axis=1))
    save(path, rgb * light[..., None])


def skin_texture(path, size=2048):
    """Skin, in two charts (character.py): the head and neck above SKIN_HEAD_V, cylindrical
    around the head's axis (the face at u = 0.5), v down over SKIN_HEAD_SPAN from SKIN_TOP below
    the camera point; both arms below, u around each arm's axis, v along it. An even tone with
    faint mottling and pores; on the face warmer cheeks, nose and ears, lips and brows and a
    soft shadow along the hairline; on the hands pinker palms and knuckles and nails with pale
    free edges (marked in skin.obj); light from above, the face's hollows and ambient occlusion
    darker (bake)."""
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)
    shape = (size, size)
    height = SKIN_TOP + v / SKIN_HEAD_V * SKIN_HEAD_SPAN  # metres below the camera point
    rgb = np.array([226, 180, 150]) * np.ones(shape)[..., None]
    rgb *= (1 + 0.025 * noise(shape, 5, 1.6) + 0.012 * noise(shape, 6, 0.6))[..., None]
    def patch(cu, ch, wu, wh):
        return np.exp(-(((u - cu) / wu) ** 2) - (((height - ch) / wh) ** 2))[..., None]
    def blend(weight, colour):
        nonlocal rgb
        rgb = rgb * (1 - weight) + np.array(colour) * weight
    warm = (214, 140, 118)
    for side in (-1, 1):
        blend(0.35 * patch(0.5 + side * 0.075, 0.035, 0.035, 0.022), warm)  # cheeks
        blend(0.3 * patch(0.5 + side * 0.25, 0.016, 0.035, 0.03), warm)  # ears
    blend(0.3 * patch(0.5, 0.03, 0.02, 0.018), warm)  # nose
    # Lips, 6.4 cm below the eyes (MOUTH in character.py): the upper one thinner, with a
    # cupid's bow, and a little darker; the line between them fading towards the corners.
    mouth = 0.064
    across = (u - 0.5) / 0.03
    bow = 0.0012 * np.exp(-((np.abs(across) - 0.18) / 0.15) ** 2)
    upper = np.clip(1.6 - ((across ** 2) + ((height - mouth + 0.0026 + 0.5 * bow) / (0.0028 + bow)) ** 2), 0, 1)
    lower = np.clip(1.6 - ((across / 0.9) ** 2 + ((height - mouth - 0.0034) / 0.0038) ** 2), 0, 1)
    blend(np.clip(upper, 0, 1)[..., None] * 0.9, (160, 82, 80))
    blend(np.clip(lower, 0, 1)[..., None] * 0.85, (180, 96, 90))
    line = np.exp(-((height - mouth) / 0.0008) ** 2) * np.clip(1 - across ** 2, 0, 1) ** 0.5
    blend(0.55 * line[..., None], (110, 56, 54))
    # Brows, 2 cm above the eyes, arched, of fine hairs.
    hairs = 0.75 + 0.25 * np.sin(2 * np.pi * u * 2048 / 3 + 3 * noise(shape, 7, 1.0))
    for side in (-1, 1):
        across = (u - 0.5 - side * 0.057) / 0.032
        arch = -0.0175 - 0.0035 * (1 - across**2) + 0.0015 * side * across
        thick = 0.0036 * (1.2 - 0.4 * (side * across + 1) / 2)
        brow = np.clip(1.2 - (across**2 + ((height - arch) / thick) ** 2), 0, 1)
        blend(np.clip(1.4 * brow * hairs, 0, 1)[..., None], (110, 50, 26))
    # The hairline's shadow: the point of the head at each texel, and its distance in angle
    # from the hair's edge there; it peaks under the hair, so only its tail shows at the edge.
    up = -(height - HEAD_CENTRE_BELOW_CAMERA) / HEAD_AXES[2]
    around = np.sqrt(np.clip(1 - up**2, 0, 1))
    phi = 2 * np.pi * u
    back, right = around * np.cos(phi), around * np.sin(phi)
    beta = np.arccos(np.clip(back, -1, 1))
    gamma = np.arctan2(right, up)
    edge = beta - hairline(gamma)
    shadow = np.exp(-((edge + 0.01) / 0.02) ** 2) * (np.abs(up) < 1)
    blend(0.25 * shadow[..., None], (150, 100, 80))
    light, position, normal = bake("skin", size, (0.16, 0.04, head_light, 0.12, 0.2),
                                   occlusion=0.55)
    # The hands: the back of the hand faces the nails' way; palms and the fingers' undersides
    # lighter and pinker, knuckles a little red, the nails pink with pale free edges.
    _, _, _, _, _, marks = load_obj_extra(os.path.join(CHARACTER, "skin.obj"))
    arm = (v >= SKIN_HEAD_V) & np.isfinite(position[..., 0])
    p = np.where(arm[..., None], position, 0.0)
    n = np.where(arm[..., None], normal, 0.0)
    nails = [m for m in marks if m[0] == "nail"]
    hand = arm & (p[..., 1] > WRIST_BELOW_CAMERA + 0.01)
    for sign in (-1, 1):
        mine = [m for m in nails if np.sign(m[1][0]) == sign]
        backs = normalise(np.mean([m[3] for m in mine], axis=0))
        palm = hand & (np.sign(p[..., 0]) == sign) & ((n @ backs) < -0.3)
        blend((0.3 * smoothstep(-0.3, -0.7, n @ backs) * palm)[..., None], (238, 182, 162))
    for name, centre, axis, facing, length, width in marks:
        d = p - centre
        s, t = d @ axis, d @ normalise(np.cross(facing, axis))
        h = d @ facing
        near = arm & (np.abs(h) < 0.005)
        if name == "knuckle":
            weight = np.exp(-(s / length) ** 2 - (t / (0.5 * width)) ** 2) * near
            blend((0.22 * weight)[..., None], (206, 132, 116))
            continue
        # A rounded rectangle along the finger, facing out of its back.
        r = (np.abs(2 * s / length) ** 4 + np.abs(2 * t / width) ** 4) ** 0.25
        weight = smoothstep(1.0, 0.85, r) * near * smoothstep(0.1, 0.4, n @ facing)
        tip = smoothstep(0.25, 0.5, s / length)
        colour = (np.array([226, 168, 158]) * (1 - tip)[..., None]
                  + np.array([246, 230, 216]) * tip[..., None])
        rim = np.exp(-((r - 0.97) / 0.06) ** 2) * near
        rgb = rgb * (1 - weight[..., None]) + colour * weight[..., None]
        blend((0.25 * rim)[..., None], (170, 110, 96))
    save(path, rgb * light[..., None] / 1.1)


def eyes_texture(path, size=512):
    """Eyes, v the angle from the eye's axis over pi: a hazel iris (26 degrees round the axis)
    with radial fibres, a darker rim and a lighter ring round the pupil, a highlight up and to
    the side; the white beyond it, warmer towards the corners. The upper lid casts a soft shadow
    and its lashes draw a dark line along its edge (EYE_OPENING), the lower lid a fainter one."""
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)
    shape = (size, size)
    angle = v * 180.0
    theta, around = np.radians(angle), 2 * np.pi * u
    # Degrees across (either way from the axis) and up, on the eye (y runs down).
    across = np.degrees(np.arctan2(np.abs(np.sin(theta) * np.cos(around)), np.cos(theta)))
    up = np.degrees(np.arcsin(np.clip(-np.sin(theta) * np.sin(around), -1, 1)))
    fibres = noise(shape, 9, 1.0) * 0.5 + np.sin(2 * np.pi * u * 48 + 2 * noise(shape, 10, 1.5)) * 0.5
    white = np.array([240, 236, 228]) - np.array([4, 26, 30]) * smoothstep(30, 50, across)[..., None]
    iris = np.array([92, 120, 64]) * (0.8 + 0.15 * fibres)[..., None]
    iris = iris * (1 - 0.5 * smoothstep(21, 26, angle))[..., None]  # limbal ring
    iris = iris * (1 + 0.3 * np.exp(-((angle - 14) / 3) ** 2))[..., None]  # lighter collarette
    rgb = np.where((angle < 26)[..., None], iris, white)
    rgb = np.where((angle < 10.5)[..., None], np.array([16, 12, 10]), rgb)
    lower, upper = lid_edges(across)
    below_upper, above_lower = upper - up, up - lower
    shadow = 1 - 0.45 * np.exp(-np.clip(below_upper, 0, None) / 4) - 0.12 * np.exp(-np.clip(above_lower, 0, None) / 2.5)
    rgb = rgb * shadow[..., None]
    lashes = smoothstep(2.2, 0.8, below_upper) * smoothstep(52, 30, across) ** 0.3
    rgb = rgb * (1 - 0.8 * lashes[..., None]) + np.array([40, 24, 18]) * 0.8 * lashes[..., None]
    highlight = np.exp(-(((angle - 9) / 2.6) ** 2) - ((((u - 0.83 + 0.5) % 1 - 0.5) / 0.05) ** 2))
    save(path, rgb * (1 - highlight[..., None]) + 245 * highlight[..., None])


def shirt_stripes(distance, period=0.0385):
    """1 on the cream stripes, 0 on the red, softened over a millimetre."""
    phase = (distance / period) % 1.0
    return smoothstep(0.52, 0.54, phase) * smoothstep(1.0, 0.98, phase)


def shirt_texture(path, size=1024):
    """A striped knit T-shirt in character.py's charts: the torso (u around the body from
    behind, v down from SHIRT_TOP), the sleeves (u around each sleeve from behind by the
    outside, v down its length) and the insides of the hems and collar. Red and cream stripes
    of 3.9 cm, round the body and round each sleeve from its hem; a fine knit; a ribbed crew
    collar band, folded hems with a row of stitching, side seams, shoulder and armhole seams;
    light from above, the folds and ambient occlusion baked in."""
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)
    shape = (size, size)
    phi = 2 * np.pi * u
    torso = v < SHIRT_TORSO_V
    sleeve = (v >= SHIRT_SLEEVE_V) & (v < SHIRT_LINING_V)
    z = SHIRT_TOP - v / SHIRT_TORSO_V * SHIRT_SPAN  # torso: height above the soles
    s = (v - SHIRT_SLEEVE_V) / (SHIRT_LINING_V - 0.01 - SHIRT_SLEEVE_V) * SHIRT_SLEEVE_SPAN - SLEEVE_CAP
    to_hem = SLEEVE_LENGTH + SLEEVE_TILT * (0.5 + 0.5 * np.sin(phi)) - s
    cream = np.where(torso, shirt_stripes(SHIRT_TOP - z), shirt_stripes(to_hem + 0.0385 * 0.47))
    red, white = np.array([194, 40, 42]), np.array([236, 226, 204])
    rgb = red * (1 - cream[..., None]) + white * cream[..., None]
    # Knit: wales 6 mm apart round the body or the sleeve, courses 5 mm down it.
    girth = np.where(torso, 0.95, 0.38)
    along = np.where(torso, SHIRT_TOP - z, s)
    knit = 0.5 + 0.5 * np.cos(2 * np.pi * u * girth / 0.006) * (0.7 + 0.3 * np.cos(2 * np.pi * along / 0.005))
    rgb *= (0.95 + 0.07 * knit + 0.03 * noise(shape, 31, 2.0))[..., None]
    # Folded hems, 2.2 cm, with their stitching; on the sleeves over the stripes' run.
    hem = np.where(torso, z - SHIRT_HEM, np.where(sleeve, to_hem, 1.0))
    rgb *= (1 - 0.1 * smoothstep(0.024, 0.021, hem))[..., None]
    stitch = np.exp(-(((hem - 0.019) / 0.0008) ** 2)) * (np.sin(2 * np.pi * u * girth / 0.004) > 0)
    rgb *= (1 - 0.25 * stitch)[..., None]
    # The ribbed collar band, 1.6 cm, red.
    collar = torso & (z > COLLAR_Z + COLLAR_DROP * np.cos(phi) - 0.016)
    rib = 0.88 + 0.12 * np.cos(2 * np.pi * u * 0.45 / 0.003)
    rgb = np.where(collar[..., None], red * 0.92 * rib[..., None], rgb)
    edge = torso & (np.abs(z - (COLLAR_Z + COLLAR_DROP * np.cos(phi) - 0.016)) < 0.0012)
    rgb = np.where(edge[..., None], rgb * 0.8, rgb)
    # Side seams.
    for seam in (0.25, 0.75):
        d = np.abs(u - seam) * 0.95
        line = torso * np.exp(-((d / 0.0012) ** 2))
        rgb *= (1 - 0.3 * line)[..., None]
    light, position, normal = bake("shirt", size, (0.22, 0.06, no_light, 0.0, 0.25), occlusion=0.6)
    # Armhole and shoulder seams, at the points where they run.
    q = figure_point(np.nan_to_num(position))
    q[..., 0] = np.abs(q[..., 0])
    covered = np.isfinite(position[..., 0])
    r = q - SLEEVE_ORIGIN
    r = r - np.einsum("...i,i->...", r, SLEEVE_AXIS)[..., None] * SLEEVE_AXIS
    armhole = (np.abs((q - ARMHOLE_POINT) @ ARMHOLE_NORMAL) + 1.0 * (q[..., 2] < 1.17)
               + 1.0 * (np.linalg.norm(r, axis=-1) > 0.075))
    shoulder = np.abs(q[..., 1] - 0.012) + 1.0 * (q[..., 2] < 1.40) + 1.0 * (q[..., 0] < 0.075)
    for d in (armhole, shoulder):
        line = covered * np.exp(-((d / 0.0013) ** 2))
        rgb *= (1 - 0.35 * line)[..., None]
        dots = covered * np.exp(-(((d - 0.004) / 0.0007) ** 2)) * (np.sin(2 * np.pi * (q[..., 2] + q[..., 0]) / 0.004) > 0)
        rgb *= (1 - 0.2 * dots)[..., None]
    lining = v >= SHIRT_LINING_V
    rgb = np.where(lining[..., None], (0.6 * red + 0.4 * white) * 0.7, rgb)
    save(path, rgb * light[..., None])


def trousers_texture(path, size=1024):
    """Navy twill trousers in character.py's chart: each leg u around it from behind by the
    outside, v down from TROUSERS_TOP; the hems' insides in a band below. Diagonal wales 8 mm
    apart (finer ones would flicker at full length), slight fading, outside and inside seams with
    topstitching, a pressed crease down the front, the hem's turn-up, patch pockets behind;
    light from above, the knee's folds, the break and ambient occlusion baked in."""
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)
    shape = (size, size)
    leg = v < TROUSERS_LINING_V
    z = TROUSERS_TOP - v / (TROUSERS_LINING_V - 0.01) * TROUSERS_SPAN
    x, y = u * TROUSERS_ROUND, TROUSERS_TOP - z
    twill = np.sin(2 * np.pi * (x + y) / 0.008)
    fade = noise(shape, 41, 2.2)
    rgb = np.array([40, 54, 92]) * (1 + 0.05 * twill + 0.06 * fade + 0.015 * noise(shape, 42, 1.0))[..., None]
    # Seams 3 mm wide and soft, with their topstitching: anything finer would flicker at full
    # length, where a pixel spans 3 mm.
    for seam in (0.25, 0.75):
        d = np.abs(u - seam) * TROUSERS_ROUND
        rgb *= (1 - 0.25 * np.exp(-((d / 0.0015) ** 2)))[..., None]
        stitch = np.exp(-(((d - 0.0035) / 0.0012) ** 2)) * (0.6 + 0.4 * np.sin(2 * np.pi * y / 0.006))
        rgb = rgb * (1 - 0.3 * stitch)[..., None] + np.array([150, 120, 60]) * 0.3 * stitch[..., None]
    # The pressed crease, a lighter line down the front from the hip.
    crease = np.exp(-(((u - 0.5) * TROUSERS_ROUND / 0.0018) ** 2)) * smoothstep(0.9, 0.8, z)
    rgb *= (1 + 0.12 * crease)[..., None]
    phi = 2 * np.pi * u
    hem = z - ((HEM_FRONT + HEM_BACK) / 2 - (HEM_FRONT - HEM_BACK) / 2 * np.cos(phi))
    rgb *= (1 - 0.15 * smoothstep(0.03, 0.027, hem))[..., None]
    light, position, normal = bake("trousers", size, (0.2, 0.06, no_light, 0.0, 0.25),
                                   occlusion=0.6)
    # Patch pockets on the seat: a rounded shield with double topstitching.
    q = figure_point(np.nan_to_num(position))
    behind = np.isfinite(position[..., 0]) & (q[..., 1] > 0.05)
    px, pz = np.abs(q[..., 0]) - 0.078, q[..., 2] - 0.86
    shield = np.maximum(np.abs(px) / 0.065, np.where(pz > 0, pz / 0.06, -pz / 0.07 + 0.25 * np.abs(px) / 0.065))
    for r, k in ((1.0, 0.35), (0.93, 0.25)):
        line = behind * np.exp(-(((shield - r) / 0.03) ** 2))
        rgb = rgb * (1 - k * line)[..., None] + np.array([150, 120, 60]) * k * line[..., None]
    lining = ~leg
    rgb = np.where(lining[..., None], np.array([26, 32, 54]), rgb)
    save(path, rgb * light[..., None])


def shoes_texture(path, size=512):
    """Brown leather derby shoes in character.py's charts: the upper (u along the shoe from the
    heel, v round from the welt to the top's midline) and the sole below (v its height). Grained
    leather, a toe cap seam, the quarters' edge over the vamp, laces crossing between two rows
    of eyelets, a heel counter, a stitched welt; a dark sole; light and occlusion baked in."""
    u, v = np.meshgrid((np.arange(size) + 0.5) / size, (np.arange(size) + 0.5) / size)
    shape = (size, size)
    upper = v >= SHOE_UPPER_V
    t = u  # along the shoe
    w = (v - SHOE_UPPER_V) / (1 - SHOE_UPPER_V)  # 0 under the foot, 0.5 at the sides, 1 on top
    side = np.clip((w - 0.25) / 0.75, 0, 1)  # 0 at the welt
    rgb = np.array([104, 64, 38]) * (1 + 0.035 * noise(shape, 51, 1.2) + 0.08 * noise(shape, 52, 2.4))[..., None]
    def seam(distance, strength=0.35, width=0.004):
        nonlocal rgb
        line = np.exp(-((distance / width) ** 2)) * upper
        rgb *= (1 - strength * line)[..., None]
    # Toe cap, the quarters' curved edge from the welt round to the laces, the heel counter.
    seam(t - (0.80 - 0.05 * side ** 2), 0.35, 0.004)
    seam(t - (0.40 + 0.10 * (1 - side) ** 1.5) + 0.5 * (w > 0.86), 0.4, 0.004)
    seam(t - (0.16 + 0.04 * (1 - side)) + 0.5 * (w > 0.8), 0.3, 0.004)
    # Laces over the instep between two rows of eyelets.
    lace_area = upper & (t > 0.41) & (t < 0.62) & (w > 0.9)
    period = 0.04
    crossing = np.minimum(np.abs(((t + (1 - w) * 0.4) / period) % 1 - 0.5),
                          np.abs(((t - (1 - w) * 0.4) / period) % 1 - 0.5))
    laces = lace_area & (crossing < 0.16)
    rgb = np.where(laces[..., None], np.array([206, 186, 150]) * (0.85 + 0.15 * np.cos(crossing / 0.16 * np.pi / 2))[..., None], rgb)
    rgb = np.where((lace_area & ~laces)[..., None], rgb * 0.7, rgb)
    eyelet = upper & (np.abs(w - 0.885) < 0.012) & (np.abs(((t - 0.41) / 0.04) % 1 - 0.5) < 0.14) & (t > 0.41) & (t < 0.63)
    rgb = np.where(eyelet[..., None], np.array([40, 28, 20]), rgb)
    light, position, _ = bake("shoes", size, (0.2, 0.05, no_light, 0.0, 0.2), occlusion=0.5)
    # Welt: a lighter strip along the foot of the upper, just above the sole, with its stitches.
    q = figure_point(np.nan_to_num(position))
    sole_top = (0.014 + 0.010 * smoothstep(0.36, 0.26, t) + 0.010 * smoothstep(0.78, 1.0, t) ** 1.5)
    above = q[..., 2] - sole_top
    welt = upper & np.isfinite(position[..., 0]) & (above < 0.006)
    rgb = np.where(welt[..., None], np.array([128, 88, 56]), rgb)
    stitches = welt & (np.abs(above - 0.003) < 0.0012) & (np.sin(2 * np.pi * t * 0.27 / 0.004) > 0)
    rgb = np.where(stitches[..., None], rgb * 0.65, rgb)
    sole = ~upper
    edge = sole & (v > SHOE_UPPER_V * 0.75)
    rgb = np.where(sole[..., None], np.array([44, 34, 28]) * (1 + 0.05 * noise(shape, 53, 1.0))[..., None], rgb)
    rgb = np.where(edge[..., None], np.array([70, 50, 36]), rgb)
    save(path, rgb * light[..., None])


def character_textures(directory):
    os.makedirs(directory, exist_ok=True)
    for name, draw in (("hair", hair_texture), ("skin", skin_texture), ("eyes", eyes_texture),
                       ("shirt", shirt_texture), ("trousers", trousers_texture),
                       ("shoes", shoes_texture)):
        path = os.path.join(directory, f"{name}.png")
        draw(path)
        print(f"{path}: {Image.open(path).size[0]} px, {os.path.getsize(path) / 1e3:.0f} kB")


# ---------------------------------------------------------------------------- main

DEFAULTS = {
    # space: (planet radius, dip in degrees, geometry of the figure)
    "s3": (0.1, 32.0, "s3"),
    "flat": (0.1, 75.0, "flat"),
    "poincare": (0.05, 75.0, "s3"),
    "quaternionic": (0.125, 75.0, "s3"),
    "hyperbolic": (0.16, 75.0, "hyperbolic"),
    "seifert-weber": (0.45, 60.0, "hyperbolic"),
}


def write_sheet(character, directory):
    """The character alone in metres, centred on the origin at mid-height on its body axis."""
    os.makedirs(directory, exist_ok=True)
    everything = np.vstack([v for v, _, _ in character.parts.values()])
    shoes = character.parts["shoes"][0]
    middle = np.array([0.0, (everything[:, 1].min() + everything[:, 1].max()) / 2,
                       np.median(everything[everything[:, 1] > 0.3, 2])])
    for name in PARTS:
        vertices, uvs, faces = character.parts[name]
        path = os.path.join(directory, f"{name}.obj")
        size, count = write_obj(path, vertices - middle, uvs, faces, f"The character's {name}",
                                "in metres, the character centred on the origin")
        print(f"{path}: {count} triangles, {size / 1e6:.1f} MB")
    print(f"centre of the sheet in the character's frame: {middle}; height "
          f"{everything[:, 1].max() - everything[:, 1].min():.3f} m; shoes from "
          f"{shoes[:, 2].min() - middle[2]:.3f} to {shoes[:, 2].max() - middle[2]:.3f} in z")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--space", choices=[*DEFAULTS, "sheet"], default="s3")
    parser.add_argument("--planet-radius", type=float,
                        help="planet radius in units of R; in flat space only the proportions "
                             "matter (defaults: see the module documentation)")
    parser.add_argument("--dip", type=float,
                        help="the planet's horizon dip below the horizontal seen from the eye, "
                             "in degrees; sets the eye height")
    parser.add_argument("--cube", type=float, default=4.0,
                        help="flat: the side of the cube (default: %(default)s)")
    parser.add_argument("--fill", type=float, default=0.8,
                        help="flat: the figure's largest extent, the top of the head to the "
                             "bottom of the planet, as a fraction of the cube's side "
                             "(default: %(default)s)")
    parser.add_argument("--resolution", type=float, default=1.0,
                        help="planet mesh resolution factor (default: %(default)s)")
    parser.add_argument("--character", default=CHARACTER,
                        help="the Blender character's OBJs (default: %(default)s)")
    parser.add_argument("--meshes", help="default resources/<space>-self-portrait")
    parser.add_argument("--no-textures", action="store_true",
                        help="do not rewrite the character's textures")
    parser.add_argument("--map", help="print a composition map of this view and exit: "
                                      f"s3 {', '.join(VIEWS)}; otherwise "
                                      f"{', '.join(FLAT_VIEWS)}")
    parser.add_argument("--map-size", type=int, default=41)
    parser.add_argument("--kind", default="ThreeTorus",
                        choices=["ThreeTorus", "HalfTurn", "MirrorFlip"],
                        help="flat --map: how the cube's faces are glued (default: %(default)s)")
    parser.add_argument("--renderer", default="target/release/gr_raytracer",
                        help="--map outside s3: the renderer whose camera gives the ray "
                             "directions (default: %(default)s)")
    args = parser.parse_args()
    character = Character(args.character)
    if args.space == "sheet":
        write_sheet(character, args.meshes or "resources/character-sheet")
        return

    rho, dip, geometry = DEFAULTS[args.space]
    figure = Figure(character, args.planet_radius or rho, args.dip or dip, geometry)
    if args.space == "seifert-weber":
        # The planet at the centre of the dodecahedron, the eye above it.
        figure.frame = boost([0, 1, 0], -figure.distance)
        eye = to_ball(figure.frame @ np.array([1.0, 0, 0, 0]))
        print(f"eye (camera position) at {eye[0]:.6g},{eye[1]:.6g},{eye[2]:.6g}; the figure "
              f"reaches {figure.distance - character.top * figure.scale:.4f} R from the centre")
    centre = None
    if figure.flat:
        # Scale the figure to fill the cube and centre the cube on it: between the top of the
        # head and the bottom of the planet, the planet's sides, and the planet's front and back.
        low = np.array([-figure.rho, character.top * figure.scale, -figure.rho])
        high = np.array([figure.rho, figure.distance + figure.rho, figure.rho])
        figure.unit = args.fill * args.cube / (high - low).max()
        centre = figure.unit * (low + high) / 2
    print(figure.describe())
    if figure.flat:
        print(f"FlatQuotient: size = {args.cube}, centre = [{centre[0]:.6g}, {centre[1]:.6g}, "
              f"{centre[2]:.6g}]; margin to the cube's walls "
              f"{(1 - args.fill) * args.cube / 2:.4g} above and below")
    if args.map:
        caster = Caster(figure)
        if args.space == "s3":
            directions = camera_directions(args.map_size, *VIEWS[args.map])
            trace = s3_trace(figure, caster)
            note = ". nothing (back to the eye)"
        elif args.space == "flat":
            geometry = (f"[geometry_type.FlatQuotient]\nkind = \"{args.kind}\"\n"
                        f"size = {args.cube}\ncentre = [{centre[0]}, {centre[1]}, {centre[2]}]\n")
            directions = renderer_directions(args.renderer, args.map_size, FLAT_VIEWS[args.map],
                                             geometry)
            trace = flat_trace(figure, caster, args.kind, args.cube, centre, 8 * args.cube)
            note = (". nothing within about 8 cube sides; lower case: in a copy turned "
                    "(mirrored) by the z faces' gluing")
        elif args.space == "poincare":
            geometry = ("[geometry_type.SphericalQuotient]\nkind = \"PoincareDodecahedral\"\n"
                        f"radius = {POINCARE_RADIUS}\n")
            directions = renderer_directions(args.renderer, args.map_size,
                                             CURVED_VIEWS[args.map], geometry)
            trace = poincare_trace(figure, caster)
            note = ". nothing within half a great circle"
        elif args.space == "seifert-weber":
            geometry = ("[geometry_type.HyperbolicQuotient]\nkind = \"SeifertWeber\"\n"
                        f"radius = {SEIFERT_WEBER_RADIUS}\n")
            directions = renderer_directions(args.renderer, args.map_size,
                                             CURVED_VIEWS[args.map], geometry)
            trace = seifert_weber_trace(figure, caster, 12.0)
            note = ". nothing within 12 R"
        else:
            parser.error(f"--map is not available for {args.space}")

        def letter_case(result):
            name, copy = result
            if name and name.endswith("~"):
                return name[:-1], copy, True
            return name, copy, False

        names = np.full(directions.shape[:2], ".", dtype="<U1")
        copies = np.full(directions.shape[:2], ".", dtype="<U1")
        for index in np.ndindex(directions.shape[:2]):
            name, copy, turned = letter_case(trace(directions[index]))
            if name:
                names[index] = LETTERS[name].lower() if turned else LETTERS[name]
                copies[index] = copy
        print(LEGEND + ", " + note)
        for row in names:
            print(" ".join(row))
        if args.space != "s3":
            print({
                "flat": "Copy each ray ends in: its largest offset from the camera's cube along "
                        "the axes, in cube sides",
                "poincare": "Copy each ray ends in: its ring around the eye's dodecahedron, 1 "
                            "the 12 across its faces, 8 the one centred on the antipode",
                "seifert-weber": "Walls the ray crossed before its hit (9: nine or more)",
            }[args.space])
            for row in copies:
                print(" ".join(row))
        return

    directory = args.meshes or f"resources/{args.space}-self-portrait"
    os.makedirs(directory, exist_ok=True)
    units = ("in flat space, the cube of a FlatQuotient around them" if figure.flat
             else "in the Poincare ball of Hyperbolic" if figure.hyperbolic
             else "in the Cartesian view of HyperSphere (units of R)")
    parts = {"planet": (planet_mesh(figure, args.resolution), "The planet")}
    for name in PARTS:
        parts[name] = (figure.part(name), f"The character's {name}")
    if args.space == "hyperbolic":
        parts["row"] = (row_mesh(args.resolution),
                        "The planets at 1, 2, 3 and 4 R of the plain hyperbolic scene")
    for name, ((vertices, uvs, triangles), comment) in parts.items():
        path = os.path.join(directory, f"{name}.obj")
        size, count = write_obj(path, vertices, uvs, triangles, comment, units)
        print(f"{path}: {count} triangles, {size / 1e6:.1f} MB")
    if not args.no_textures:
        character_textures(CHARACTER)
        planet_texture("resources/s3-self-portrait/planet.png")


if __name__ == "__main__":
    main()
