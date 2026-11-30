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

Flat space (--space flat). The same figure for the flat closed universes
(FlatQuotient): built in flat space, the eye at the origin, and scaled so that
it fills --fill of a cube of side --cube centred on it, whose size and centre
it prints for the scene file. The planet is smaller (dip 75 degrees), so the
figure is not lost next to it, and the head more open (115 degrees), so that
views turned away from +z do not look into its lining. Meshes and hair.png go
to resources/flat-self-portrait/; the other textures are the 3-sphere's.

  uv run scripts/meshes/generate_s3_self_portrait.py --space flat
      [--cube 4] [--fill 0.8] [--map forward|diagonal] [--kind HalfTurn]

There --map reads each grid ray's direction off the renderer's own camera
(render-ray with --renderer, by default target/release/gr_raytracer) and
marches it straight through the tiling of the cube, glued as --kind says. It
prints the object each ray ends on, lower case in copies turned or mirrored
by the z faces' gluing, and how many cubes away that copy is.

The Poincare dodecahedral space (--space poincare). The 3-sphere's figure,
eye at the north pole, on a smaller planet (0.05 R, dip 75 degrees) so that
it reaches only 0.24 R below the eye, well inside the insphere of the
dodecahedron (pi R / 10), and with the flat scenes' open head. Meshes go to
resources/poincare-self-portrait/. --map forward|diagonal reads the ray
directions off the renderer's camera as for flat space and follows each
great circle for half a turn, carrying every sample into the dodecahedron by
the inverse of the nearest of the 120 elements of I*; it prints the object
and the ring of copies around the eye's dodecahedron it is in.

Hyperbolic space (--space hyperbolic, --space seifert-weber). The figure in
hyperbolic space of curvature radius R = 1, exact geodesic spheres for the
planets, the Cartesian view the Poincare ball. --space hyperbolic: the eye at
the origin on a planet of 0.16 R, and row.obj, planets of 0.3 R at 1, 2, 3
and 4 R ahead (HYPERBOLIC_ROW), to resources/hyperbolic-self-portrait/.
--space seifert-weber: a planet of 0.45 R (dip 60 degrees) at the centre of
the Seifert-Weber dodecahedron, the figure on top, all within 0.87 R of the
centre, to resources/seifert-weber-self-portrait/; it prints the eye's
position for --camera-position. Its --map follows each ray copy by copy,
carried back across the walls by the face pairings as the renderer does, and
prints the object it ends on within 12 R and how many walls it crossed.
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


class Figure:
    """The figure on its planet, on the unit 3-sphere or, with flat=True, in flat space. Shapes
    are built in normal coordinates p around the eye, which in flat space are the points
    themselves, then placed by `place`."""

    def __init__(self, planet_radius, dip_degrees, opening_degrees, flat=False, hyperbolic=False):
        self.flat = flat
        self.hyperbolic = hyperbolic
        # Where a hyperbolic figure is placed: an isometry of the hyperboloid applied to the
        # figure built around the eye at the origin.
        self.frame = np.eye(4)
        self.scale = 1.0
        self.rho = planet_radius
        dip = np.radians(dip_degrees)
        # Tangent from the eye to the planet: cos(dip) = sin(rho) / sin(D), D the distance
        # between eye and planet centre; in flat space cos(dip) = rho / D, in hyperbolic space
        # cos(dip) = sinh(rho) / sinh(D).
        if flat:
            self.distance = planet_radius / np.cos(dip)
        elif hyperbolic:
            self.distance = np.arcsinh(np.sinh(planet_radius) / np.cos(dip))
        else:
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
        # A small flat planet curves away faster under the feet.
        self.leg_bottom = self.eye_height + (0.45 if flat else 0.2) * h
        planet_centre_direction = np.array([0.0, 1.0, 0.0])
        if flat:
            self.planet_centre = self.distance * planet_centre_direction
        elif hyperbolic:
            self.planet_centre = exp_hyperbolic(self.distance * planet_centre_direction)
        else:
            self.planet_centre = exp_north(self.distance * planet_centre_direction)

    def coordinates(self, x):
        """Normal coordinates around the eye of points x (of S^3, H^3, or of flat space)."""
        if self.hyperbolic:
            return log_hyperbolic(x)
        return x if self.flat else log_north(x)

    def place(self, p):
        """The scene's coordinates of the points at normal coordinates p: the Cartesian view of
        HyperSphere or of Hyperbolic, or flat coordinates in units of `scale`."""
        if self.hyperbolic:
            return to_ball(exp_hyperbolic(p) @ self.frame.T)
        return self.scale * p if self.flat else to_view(exp_north(p))

    def describe(self):
        h = self.head
        unit = "R"
        if self.flat:
            h *= self.scale
            unit = "(flat units)"
            return (
                f"planet radius {self.rho * self.scale:.5f}, eye height "
                f"{self.eye_height * self.scale:.5f}, head radius {h:.5f} {unit}, opening "
                f"{np.degrees(self.opening):.0f} deg; figure {self.leg_bottom / self.head + 1:.1f} "
                f"head radii tall"
            )
        return (
            f"planet radius {self.rho:g} {unit}, eye height {self.eye_height:.5f} R, distance "
            f"eye-planet centre {self.distance:.5f} R, head radius {h:.5f} R, opening "
            f"{np.degrees(self.opening):.0f} deg; figure {self.leg_bottom / h + 1:.1f} head radii "
            f"tall, shoulders {2 * TORSO[0]:.1f} wide, top {SHOULDER_DROP} below the eye"
        )

    # Signed distances (negative inside) along arrays of points x on the unit 3-sphere, or of
    # flat space in the figure's own units (before `scale`).
    def planet_f(self, x):
        if self.flat:
            return np.linalg.norm(x - self.planet_centre, axis=-1) - self.rho
        if self.hyperbolic:
            return np.arccosh(np.maximum(minkowski(x, self.planet_centre), 1.0)) - self.rho
        return np.arccos(np.clip(x @ self.planet_centre, -1, 1)) - self.rho

    def head_f(self, x):
        if self.flat:
            return np.linalg.norm(x, axis=-1) - self.head
        if self.hyperbolic:
            return np.arccosh(np.maximum(x[..., 0], 1.0)) - self.head
        return np.arccos(np.clip(x[..., 0], -1, 1)) - self.head

    def in_opening(self, x):
        p = self.coordinates(x)
        return normalise(p)[..., 2] > np.cos(self.opening)

    def torso_f(self, x):
        p = self.coordinates(x)
        q = np.abs((p - self.torso_centre) / self.torso_axes) ** TORSO_EXPONENT
        return q.sum(axis=-1) ** (1 / TORSO_EXPONENT) - 1

    def legs_f(self, x):
        p = self.coordinates(x)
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

# The flat views, for a camera at the origin of Euclidean space, whose tetrad there differs from
# the 3-sphere's: forward along +z with image up -y, and 50 degrees to the right (+x) and 15
# degrees up, with a level horizon. As the README's render commands give them.
FLAT_VIEWS = {
    "forward": ("3.1416", "0", "1.5708"),
    "diagonal": ("2.2407", "-1.9073", "-0.2139"),
}


def flat_twist(kind):
    """The linear part of the z faces' gluing of a FlatQuotient of this kind."""
    return {
        "ThreeTorus": np.diag([1.0, 1.0, 1.0]),
        "HalfTurn": np.diag([-1.0, -1.0, 1.0]),
        "MirrorFlip": np.diag([-1.0, 1.0, 1.0]),
    }[kind]


def renderer_directions(renderer, n, angles, geometry):
    """The ray directions of an n x n grid of pixels, read off the renderer's own camera at the
    origin of the Cartesian view: the first step of `render-ray` for each pixel, in a scene
    without objects whose geometry is the TOML table `geometry`."""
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
                    [renderer, f"--width={n}", f"--height={n}", "--camera-position=0,0,0",
                     f"--theta={theta}", f"--phi={phi}", f"--psi={psi}", "--config-file", scene,
                     "render-ray", "--row", str(row), "--col", str(col), "--filename", csv],
                    check=True, capture_output=True,
                )
                steps = np.loadtxt(csv, delimiter=",", skiprows=1)
                directions[row, col] = normalise(steps[1, 3:6] - steps[0, 3:6])
    return directions


def flat_directions(renderer, n, view, kind, size, centre):
    """`renderer_directions` in a FlatQuotient."""
    geometry = (f"[geometry_type.FlatQuotient]\nkind = \"{kind}\"\nsize = {size}\n"
                f"centre = [{centre[0]}, {centre[1]}, {centre[2]}]\n")
    return renderer_directions(renderer, n, FLAT_VIEWS[view], geometry)


# ---------------------------------------------------------------------------- Poincare space

# The views of the Poincare scene, for the renderer's camera at the north pole: forward along +z,
# through the face of the dodecahedron facing it, image up -y; and 50 degrees right and 15 up.
POINCARE_VIEWS = {
    "forward": ("0", "0", "0"),
    "diagonal": ("0.9009", "-0.3365", "0.2139"),
}
POINCARE_RADIUS = 10.0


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


def poincare_composition(figure, directions, samples=40000):
    """The object and the copy of the dodecahedron each ray from the eye ends on, along its great
    circle over half a turn, after which it is back at the eye (-1 is in I*): each sample is
    carried into the dodecahedron by the inverse of the group element nearest to it, the copy it
    is in. Returns the object letters and each copy's ring around the north pole: 0 the eye's
    own, 1 the 12 neighbours across the faces at 36 degrees, then those at 60, 72, 90, 108, 120,
    144 and 180 degrees (8: centred on the antipode, the eye's own seen from behind)."""
    group = binary_icosahedral()
    rings = np.array([1.0, np.cos(np.pi / 5), 0.5, np.cos(2 * np.pi / 5), 0.0,
                      -np.cos(2 * np.pi / 5), -0.5, -np.cos(np.pi / 5), -1.0])
    s = np.linspace(0, np.pi, samples)[1:]
    names = np.full(directions.shape[:2], " ", dtype="<U1")
    copies = np.full(directions.shape[:2], " ", dtype="<U1")
    for index in np.ndindex(directions.shape[:2]):
        d = np.concatenate([[0.0], directions[index]])
        x = np.cos(s)[:, None] * np.array([1.0, 0, 0, 0]) + np.sin(s)[:, None] * d
        nearest = np.argmax(x @ group.T, axis=1)
        inverse = group[nearest] * np.array([1, -1, -1, -1])
        here = quaternion_product(inverse, x)
        ahead = quaternion_product(inverse, np.vstack([x[1:], x[-1:]]))
        candidates = []
        for f, symbol in ((figure.planet_f, "P"), (figure.torso_f, "T"), (figure.legs_f, "L")):
            a, b = f(here), f(ahead)
            enter = np.nonzero((a > 0) & (b <= 0))[0]
            if len(enter):
                candidates.append((enter[0], symbol))
        a, b = figure.head_f(here), figure.head_f(ahead)
        cross = np.nonzero(np.sign(a) != np.sign(b))[0]
        shell = [c for c in cross if not figure.in_opening(here[c : c + 1])[0]]
        if shell:
            c = shell[0]
            candidates.append((c, "H" if a[c] > 0 else "i"))
        if candidates:
            k, symbol = min(candidates)
            names[index] = symbol
            copies[index] = str(np.argmin(np.abs(rings - group[nearest[k]][0])))
        else:
            names[index] = "."
            copies[index] = "."
    return names, copies


def flat_composition(figure, directions, kind, size, centre, max_distance, ds=0.01):
    """The object and the copy of the cube each ray from the eye ends on, marching straight
    through the cover: each sample is carried into the cube by the gluings of the copy it is in.
    Returns the object letters, lower case in copies turned or mirrored by the z faces' gluing,
    and each copy's distance in cubes (the largest of its offsets along the axes)."""
    twist = flat_twist(kind)
    # In the figure's own units.
    size, centre = size / figure.scale, np.asarray(centre) / figure.scale
    s = np.arange(0.0, max_distance / figure.scale, ds)
    names = np.full(directions.shape[:2], " ", dtype="<U1")
    copies = np.full(directions.shape[:2], " ", dtype="<U1")
    for index in np.ndindex(directions.shape[:2]):
        p = s[:, None] * directions[index]
        cell = np.round((p - centre) / size).astype(int)

        def into_cube(points):
            # Undo the translations along x and y, then the z gluings, each turning (x, y).
            q = points - centre - size * cell * np.array([1, 1, 0])
            odd = (cell[:, 2] % 2 == 1)[:, None]
            q = np.where(odd, q @ twist.T, q)
            return centre + q - size * cell * np.array([0, 0, 1])

        here = into_cube(p)
        # The next sample in the same copy, so that crossings are found within one copy.
        ahead = into_cube(np.vstack([p[1:], p[-1:]]))
        candidates = []
        for f, symbol in ((figure.planet_f, "P"), (figure.torso_f, "T"), (figure.legs_f, "L")):
            a, b = f(here), f(ahead)
            enter = np.nonzero((a > 0) & (b <= 0))[0]
            if len(enter):
                candidates.append((enter[0], symbol))
        a, b = figure.head_f(here), figure.head_f(ahead)
        cross = np.nonzero(np.sign(a) != np.sign(b))[0]
        shell = [c for c in cross if not figure.in_opening(here[c : c + 1])[0]]
        if shell:
            c = shell[0]
            candidates.append((c, "H" if a[c] > 0 else "W"))
        if candidates:
            k, symbol = min(candidates)
            twisted = kind != "ThreeTorus" and cell[k, 2] % 2 == 1
            names[index] = symbol.lower() if twisted else symbol
            copies[index] = str(min(np.abs(cell[k]).max(), 9))
        else:
            names[index] = "."
            copies[index] = "."
    return names, copies

# ---------------------------------------------------------------------------- Seifert-Weber

SEIFERT_WEBER_RADIUS = 1.0
# The planets of the plain hyperbolic scene, as (distance from the eye, degrees to the right of
# ahead), at eye level; and their radius, in units of R.
HYPERBOLIC_ROW = [(1.0, -28.0), (2.0, -5.0), (3.0, 10.0), (4.0, 22.0)]
HYPERBOLIC_ROW_RADIUS = 0.3


def rotation4(axis, angle):
    """The rotation by `angle` about `axis` through the origin of the hyperboloid."""
    a = np.asarray(axis, dtype=float)
    a = a / np.linalg.norm(a)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    m = np.eye(4)
    m[1:, 1:] = np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k
    return m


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


def seifert_weber_composition(figure, directions, max_distance, ds=0.002):
    """The object each ray from the eye at the domain's centre ends on, and how many walls it
    crossed to get there: the geodesic followed copy by copy, carried back across each wall by
    the face's pairing as the renderer does, sampled within each copy against the figure."""
    normals, pairings = seifert_weber()
    origin = np.array([1.0, 0, 0, 0])
    # From the domain's coordinates to the figure's.
    to_figure = np.linalg.inv(figure.frame)
    names = np.full(directions.shape[:2], " ", dtype="<U1")
    walls = np.full(directions.shape[:2], " ", dtype="<U1")
    for index in np.ndindex(directions.shape[:2]):
        # The eye and its ray: the camera's coordinate frame is the ball's, and the figure's
        # frame is a boost along y, which keeps directions at the eye.
        x = figure.frame @ origin
        v = figure.frame @ np.concatenate([[0.0], directions[index]])
        travelled, crossed, entered, hit = 0.0, 0, None, None
        while travelled < max_distance and hit is None:
            # Where the geodesic cosh s x + sinh s v leaves the domain: through the face whose
            # <X(s), N> = a cosh s + b sinh s vanishes first.
            a, b = minkowski(x, normals), minkowski(v, normals)
            with np.errstate(divide="ignore", invalid="ignore"):
                exits = np.where((b < 0) & (-a / b < 1), np.arctanh(np.clip(-a / b, 0, 1)), np.inf)
            if entered is not None:
                exits[entered] = np.inf
            face = int(np.argmin(exits))
            length = min(exits[face], max_distance - travelled)
            s = np.arange(0.0, length + ds, ds)
            points = (np.cosh(s)[:, None] * x + np.sinh(s)[:, None] * v) @ to_figure.T
            candidates = []
            for f, symbol in ((figure.planet_f, "P"), (figure.torso_f, "T"), (figure.legs_f, "L")):
                values = f(points)
                enter = np.nonzero((values[:-1] > 0) & (values[1:] <= 0))[0]
                if len(enter):
                    candidates.append((enter[0], symbol))
            values = figure.head_f(points)
            cross = np.nonzero(np.sign(values[:-1]) != np.sign(values[1:]))[0]
            shell = [c for c in cross if not figure.in_opening(points[c : c + 1])[0]]
            if shell:
                candidates.append((shell[0], "H" if values[shell[0]] > 0 else "i"))
            if candidates:
                hit = min(candidates)[1]
                break
            x, v = np.cosh(length) * x + np.sinh(length) * v, np.sinh(length) * x + np.cosh(length) * v
            travelled += length
            if length == exits[face]:
                x, v = pairings[face] @ x, pairings[face] @ v
                # The face entered is the opposite one, whose normal is the opposite axis.
                entered = int(np.argmin(np.linalg.norm(normals[:, 1:] + normals[face, 1:], axis=1)))
                crossed += 1
                # Back onto the hyperboloid against rounding.
                x = x / np.sqrt(minkowski(x, x))
        names[index] = hit or "."
        walls[index] = str(min(crossed, 9)) if hit else "."
    return names, walls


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


# ---------------------------------------------------------------------------- meshes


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
    return figure.place(radius * np.array(vertices)), np.array(uvs), np.array(triangles)


def torso_mesh(figure, resolution):
    rows, cols = int(24 * resolution), int(48 * resolution)
    # Polar axis up (-y), seam at the front (+z), stripes along latitude.
    directions, uv, triangles = lat_long(rows, cols, ([0, -1, 0], [0, 0, -1], [1, 0, 0]))
    # The superellipsoid |x/a|^n + |y/b|^n + |z/c|^n = 1, each direction scaled onto it.
    scale = (np.abs(directions / figure.torso_axes) ** TORSO_EXPONENT).sum(axis=-1)
    p = figure.torso_centre + directions * scale[:, None] ** (-1 / TORSO_EXPONENT)
    return figure.place(p), uv, triangles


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
    return figure.place(np.array(vertices)), np.array(uvs), np.array(triangles)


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
    parser.add_argument("--space", choices=["s3", "flat", "poincare", "hyperbolic", "seifert-weber"],
                        default="s3",
                        help="the 3-sphere of radius R = 1; flat space with the figure in the "
                             "middle of a cube for FlatQuotient; or the 3-sphere with a figure "
                             "inside the dodecahedron of the Poincare space; or hyperbolic "
                             "space with a row of planets; or the Seifert-Weber dodecahedron "
                             "with a larger planet at its centre (default: %(default)s)")
    parser.add_argument("--planet-radius", type=float,
                        help="planet radius in units of R; in flat space only the proportions "
                             "matter (default: 0.1, poincare 0.05, hyperbolic 0.16, "
                             "seifert-weber 0.45)")
    parser.add_argument("--dip", type=float,
                        help="the planet's horizon dip below the horizontal seen from the eye, "
                             "in degrees; sets the eye height (default: 32, seifert-weber 60, "
                             "otherwise 75)")
    parser.add_argument("--opening", type=float,
                        help="half-angle of the head's front opening in degrees; the view's "
                             "corners are 61 degrees off its axis (default: 70, otherwise 115)")
    parser.add_argument("--cube", type=float, default=4.0,
                        help="flat: the side of the cube (default: %(default)s)")
    parser.add_argument("--fill", type=float, default=0.8,
                        help="flat: the figure's largest extent, eye to the bottom of the "
                             "planet, as a fraction of the cube's side (default: %(default)s)")
    parser.add_argument("--resolution", type=float, default=1.0,
                        help="mesh resolution factor (default: %(default)s)")
    parser.add_argument("--meshes", help="default resources/<space>-self-portrait")
    parser.add_argument("--textures", help="as --meshes")
    parser.add_argument("--map", help="print a composition map of this view and exit: "
                                      f"{', '.join(sorted(VIEWS))}; flat and poincare "
                                      f"{', '.join(sorted(FLAT_VIEWS))}")
    parser.add_argument("--map-size", type=int, default=41)
    parser.add_argument("--kind", default="ThreeTorus",
                        choices=["ThreeTorus", "HalfTurn", "MirrorFlip"],
                        help="flat --map: how the cube's faces are glued (default: %(default)s)")
    parser.add_argument("--renderer", default="target/release/gr_raytracer",
                        help="flat and poincare --map: the renderer whose camera gives the ray "
                             "directions "
                             "(default: %(default)s)")
    args = parser.parse_args()
    flat = args.space == "flat"
    poincare = args.space == "poincare"
    seifert_weber_space = args.space == "seifert-weber"
    hyperbolic = args.space in ("hyperbolic", "seifert-weber")
    dip = args.dip if args.dip is not None else (
        {"s3": 32.0, "seifert-weber": 60.0}.get(args.space, 75.0))
    planet_radius = args.planet_radius or {
        "poincare": 0.05, "hyperbolic": 0.16, "seifert-weber": 0.45}.get(args.space, 0.1)
    opening = args.opening if args.opening is not None else (70.0 if args.space == "s3" else 115.0)
    default_directory = f"resources/{args.space}-self-portrait"
    args.meshes = args.meshes or default_directory
    # The Poincare and hyperbolic scenes' hair, with the flat scenes' opening, is theirs.
    args.textures = args.textures or (
        "resources/flat-self-portrait" if poincare or hyperbolic else default_directory)

    figure = Figure(planet_radius, dip, opening, flat=flat, hyperbolic=hyperbolic)
    if seifert_weber_space:
        # The planet at the centre of the dodecahedron, the eye above it.
        figure.frame = boost([0, 1, 0], -figure.distance)
        eye = to_ball(figure.frame @ np.array([1.0, 0, 0, 0]))
        print(f"eye (camera position) at {eye[0]:.6g},{eye[1]:.6g},{eye[2]:.6g}; the figure "
              f"reaches {figure.distance + figure.head:.4f} R from the centre")
    centre = None
    if flat:
        # Scale the figure to fill the cube and centre the cube on it: between the top of the
        # head and the bottom of the planet, the planet's sides, and the planet's front and back.
        h = figure.head
        low = np.array([-figure.rho, -h, -figure.rho])
        high = np.array([figure.rho, figure.distance + figure.rho, figure.rho])
        figure.scale = args.fill * args.cube / (high - low).max()
        centre = figure.scale * (low + high) / 2
    print(figure.describe())
    if flat:
        print(f"FlatQuotient: size = {args.cube}, centre = [{centre[0]:.6g}, {centre[1]:.6g}, "
              f"{centre[2]:.6g}]; margin to the cube's walls "
              f"{(1 - args.fill) * args.cube / 2:.4g} above and below")
    if args.map:
        print("P planet, H back of the head (hair), "
              f"{'W' if flat else 'i'} inside of the head, T torso, L legs, ", end="")
        if seifert_weber_space:
            geometry = ("[geometry_type.HyperbolicQuotient]\nkind = \"SeifertWeber\"\n"
                        f"radius = {SEIFERT_WEBER_RADIUS}\n")
            directions = renderer_directions(args.renderer, args.map_size,
                                             POINCARE_VIEWS[args.map], geometry)
            names, copies = seifert_weber_composition(figure, directions, 12.0)
            print(". nothing within 12 R")
        elif poincare:
            geometry = ("[geometry_type.SphericalQuotient]\nkind = \"PoincareDodecahedral\"\n"
                        f"radius = {POINCARE_RADIUS}\n")
            directions = renderer_directions(args.renderer, args.map_size,
                                             POINCARE_VIEWS[args.map], geometry)
            names, copies = poincare_composition(figure, directions)
            print(". nothing within half a great circle")
        elif not flat:
            names = composition(figure, camera_directions(args.map_size, *VIEWS[args.map]))
            print(". nothing (back to the eye)")
        else:
            directions = flat_directions(args.renderer, args.map_size, args.map, args.kind,
                                         args.cube, centre)
            names, copies = flat_composition(figure, directions, args.kind, args.cube, centre,
                                             8 * args.cube)
            print(". nothing within about 8 cube sides; lower case: in a copy turned (mirrored) by "
                  "the z faces' gluing")
        for row in names:
            print(" ".join(row))
        if flat:
            print("Copy each ray ends in: its largest offset from the camera's cube along the "
                  "axes, in cube sides")
        if poincare:
            print("Copy each ray ends in: its ring around the eye's dodecahedron, 1 the 12 "
                  "across its faces, 8 the one centred on the antipode")
        if seifert_weber_space:
            print("Walls the ray crossed before its hit (9: nine or more)")
        if flat or poincare or seifert_weber_space:
            for row in copies:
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
    if args.space == "hyperbolic":
        parts["row"] = (row_mesh(args.resolution),
                        "The planets at 1, 2, 3 and 4 R of the plain hyperbolic scene")
    for name, ((vertices, uvs, triangles), comment) in parts.items():
        path = os.path.join(args.meshes, f"{name}.obj")
        units = ("in flat space, the cube of a FlatQuotient around them" if flat
                 else "in the Poincare ball of Hyperbolic" if hyperbolic
                 else "in the Cartesian view of HyperSphere (units of R)")
        size, count = write_obj(path, vertices, uvs, triangles, comment, units)
        print(f"{path}: {count} triangles, {size / 1e6:.1f} MB")

    os.makedirs(args.textures, exist_ok=True)
    hair_texture(os.path.join(args.textures, "hair.png"), figure.opening)
    # Only the hair depends on the figure (on the opening); the flat and Poincare scenes share the
    # others with the 3-sphere's.
    textures = (["planet", "hair", "helmet", "shirt", "trousers"] if args.space == "s3"
                else ["hair"])
    if args.space == "s3":
        planet_texture(os.path.join(args.textures, "planet.png"))
        helmet_texture(os.path.join(args.textures, "helmet.png"))
        stripes_texture(os.path.join(args.textures, "shirt.png"),
                        [(200, 40, 40), (235, 225, 205)], count=14)
        stripes_texture(os.path.join(args.textures, "trousers.png"),
                        [(40, 60, 110), (34, 52, 98)], count=24, vertical=True)
    for name in textures:
        path = os.path.join(args.textures, f"{name}.png")
        print(f"{path}: {os.path.getsize(path) / 1e3:.0f} kB")


if __name__ == "__main__":
    main()
