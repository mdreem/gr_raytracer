"""Model the self-portrait character in Blender and export one OBJ per material.

Run headless:
  /Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup \\
      -P scripts/meshes/blender/character.py -- [--out resources/character] [--snapshot DIR]

A stylised human, 1.75 m and 7.3 heads tall, arms hanging relaxed, in short sleeves:
  - body parts and clothes are skin-modifier skeletons (a vertex per joint with a radius),
    smoothed by subdivision: neck, forearms and hands (skin), shirt (torso and sleeves),
    trousers, shoes; only what is visible is modelled, the clothes are the surface;
  - the head follows stylised proportions (Loomis's thirds, the eyes a little below the middle,
    about five eyes wide): a sphere mesh, finest around the face, shaped in place into a
    skull with an upright face, a narrower, squarer jaw and chin, brow ridge, cheekbones, a
    nose with a bridge, tip and nostril wings, lips and the eye sockets; ears are flattened
    ellipsoids between the brow and the nose's base;
  - the eyes are patches of spheres seen through almond openings between eyelids, shells over
    the eyes in the sockets' cones;
  - the hair is a closed cap over the scalp, fullest on the crown and rounding smoothly over
    the sides and the back, its hairline a smooth curve with the locks' tips at the nape.

Blender's frame is Z up with the figure facing -Y, soles at Z = 0. The OBJs are written in the
renderer's frame: the camera point at the origin, forward +z, up -y, right (the figure's right
hand) +x, in metres. The camera point is on the face's midline at eye height, 1 cm in front of
the nose tip, so that rays from it start outside every mesh.

UV coordinates are projections, chosen per material so that the generated textures read:
  hair      azimuthal about the back of the head, as hair_texture in
            generate_s3_self_portrait.py draws it: radius 0.5 at HAIR_REACH from the back,
            the crown whorl on the upper back;
  shirt     u around the body, v the height: horizontal stripes run on round the torso and
            the sleeves;
  trousers  u around each leg, v the height;
  eyes      v the angle from the eye's axis, so the iris is a band of v;
  skin and shoes: cylindrical about the vertical, for plain textures.
Triangles across a seam where u wraps from 1 to 0 get their own vertices at u = 1.
With --snapshot, workbench renders from the front, side, back and three quarters go to DIR.
"""
import math
import os
import sys

import bmesh
import bpy
from mathutils import Matrix, Vector

# ---------------------------------------------------------------------------- proportions (m)

HEIGHT = 1.75
HEAD_TOP = HEIGHT
HEAD_CENTRE = Vector((0.0, 0.0, 1.627))
# Half-axes of the skull: width, depth, height.
HEAD_AXES = Vector((0.079, 0.099, 0.118))
# The face in thirds (Loomis): brow to nose base as nose base to chin; the eyes a little below
# the middle of the head, as stylised faces have them.
EYE_HEIGHT = 1.629
EYE_SPACING = 0.032  # from the midline
EYE_RADIUS = 0.0155
NOSE_TIP = Vector((0.0, -0.118, 1.596))
NOSE_BASE = 1.587
MOUTH = EYE_HEIGHT - 0.064
CHIN = 1.517
CAMERA_MARGIN = 0.01  # in front of the nose tip
HAIR_REACH = math.radians(162)  # from the back of the head to the forehead hairline

# Joints: (x, y, z) with the figure facing -Y; mirrored for the left side.
SHOULDER = (0.185, 0.01, 1.44)
ELBOW = (0.225, 0.03, 1.13)
WRIST = (0.245, 0.0, 0.87)
HIP = (0.09, 0.0, 0.90)
KNEE = (0.095, -0.01, 0.49)
ANKLE = (0.10, 0.02, 0.085)


def mirror(p):
    return (-p[0], p[1], p[2])


# ---------------------------------------------------------------------------- building blocks


def clear_scene():
    for obj in list(bpy.data.objects):
        bpy.data.objects.remove(obj, do_unlink=True)


def evaluated_mesh(obj):
    """The object's mesh with its modifiers applied, as a new object; the original is removed."""
    depsgraph = bpy.context.evaluated_depsgraph_get()
    mesh = bpy.data.meshes.new_from_object(obj.evaluated_get(depsgraph))
    name = obj.name
    bpy.data.objects.remove(obj, do_unlink=True)
    result = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(result)
    return result


def skin_object(name, joints, edges, radii, levels=2, roots=(0,)):
    """A smooth tube through `joints` along `edges`, with the radius (x, y) at each joint, by the
    skin modifier and subdivision; `roots` holds a joint of each connected part."""
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata([Vector(j) for j in joints], edges, [])
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    skin = obj.modifiers.new("skin", "SKIN")
    skin.use_smooth_shade = True
    for vertex, radius in zip(mesh.skin_vertices[0].data, radii):
        vertex.radius = radius if isinstance(radius, tuple) else (radius, radius)
    for root in roots:
        mesh.skin_vertices[0].data[root].use_root = True
    subsurf = obj.modifiers.new("subsurf", "SUBSURF")
    subsurf.levels = levels
    subsurf.render_levels = levels
    return evaluated_mesh(obj)


def bmesh_object(name, bm, levels=0):
    mesh = bpy.data.meshes.new(name)
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    if levels:
        subsurf = obj.modifiers.new("subsurf", "SUBSURF")
        subsurf.levels = levels
        subsurf.render_levels = levels
        obj = evaluated_mesh(obj)
    return obj


def ellipsoid(name, centre, axes, segments=24, rings=16, rotation=None, levels=0):
    bm = bmesh.new()
    bmesh.ops.create_uvsphere(bm, u_segments=segments, v_segments=rings, radius=1.0)
    transform = Matrix.Translation(centre) @ (rotation or Matrix()) @ Matrix.Diagonal(
        (*axes, 1.0)
    )
    bmesh.ops.transform(bm, matrix=transform, verts=bm.verts)
    return bmesh_object(name, bm, levels)


def bump(p, centre, size, height):
    """A Gaussian bump of `height` at `centre` with half-widths `size` (a vector)."""
    d = Vector(((p[i] - centre[i]) / size[i] for i in range(3)))
    return height * math.exp(-d.length_squared)


# ---------------------------------------------------------------------------- head


def smoothstep(edge0, edge1, x):
    t = min(max((x - edge0) / (edge1 - edge0), 0.0), 1.0)
    return t * t * (3 - 2 * t)


def skull(d):
    """The head's base shape, without the face's features, at the unit direction d from the
    head's centre (figure facing -Y), relative to the centre: an ellipsoid with a narrower jaw,
    a flat front whose lower part stays forward down to the chin (an upright face, not one
    tilted back), and a fuller back of the skull curving in to the nape."""
    p = Vector((d.x * HEAD_AXES.x, d.y * HEAD_AXES.y, d.z * HEAD_AXES.z))
    # Squarer below the front, a superellipse, so that the chin and the jaw stay forward.
    n = 2.0 + 0.75 * smoothstep(0.0, 0.35, -d.y) * smoothstep(0.0, 0.35, -d.z)
    p *= 1.0 / (abs(d.x) ** n + abs(d.y) ** n + abs(d.z) ** n) ** (1.0 / n)
    below = max(0.0, -d.z - 0.2) / 0.8  # 0 at the cheekbones, 1 under the chin
    p.x *= (1.0 - 0.40 * below ** 1.1) * (1.0 + 0.08 * max(0.0, d.z))
    p.z *= 1.0 - (0.04 * d.z if d.z > 0 else 0.08 * -d.z)
    if d.y < 0:
        p.y *= 0.93 * (1.0 + 0.2 * d.x * d.x)
    else:
        p.y *= (1.0 + 0.07 * max(0.0, d.z + 0.2)) * (1.0 - 0.12 * below)
    return p


def midline_front(z):
    """The point of the skull on the face's midline at the height z."""
    lo, hi = -math.pi / 2, math.pi / 2
    for _ in range(50):
        a = (lo + hi) / 2
        if (HEAD_CENTRE + skull(Vector((0.0, -math.cos(a), math.sin(a))))).z < z:
            lo = a
        else:
            hi = a
    return HEAD_CENTRE + skull(Vector((0.0, -math.cos(lo), math.sin(lo))))


def face(world, front):
    """How far the face's features stand out (along -Y) at the skull point `world`, `front`
    being how much the point faces forward."""
    offset = 0.0
    # Brow ridge, and an arch over each eye.
    offset += front * bump(world, (0.0, 0.0, EYE_HEIGHT + 0.021), (0.05, 1.0, 0.011), 0.005)
    for side in (-1, 1):
        offset += front * bump(world, (side * 0.031, 0.0, EYE_HEIGHT + 0.019),
                               (0.022, 1.0, 0.008), 0.003)
        # Cheekbones.
        offset += front * bump(world, (side * 0.047, 0.0, EYE_HEIGHT - 0.027),
                               (0.02, 1.0, 0.016), 0.004)
    # Nose: a narrow bridge from between the eyes widening to a rounded tip, its underside
    # turning back to the face at the nose's base, and the wings of the nostrils.
    root = EYE_HEIGHT + 0.004
    tip_height = midline_front(NOSE_TIP.z).y - NOSE_TIP.y
    t = (root - world.z) / (root - NOSE_TIP.z)
    if t > -0.3:
        if t <= 1.0:
            height = tip_height * (0.22 + 0.78 * max(t, 0.0) ** 1.2) * smoothstep(-0.3, 0.1, t)
            width = 0.0055 + 0.0045 * max(t, 0.0) ** 2
        else:
            u = (NOSE_TIP.z - world.z) / (NOSE_TIP.z - NOSE_BASE)
            height = tip_height * math.sqrt(max(0.0, 1.0 - u * u))
            width = 0.010
        offset += front ** 2 * height * math.exp(-((world.x / width) ** 2))
    for side in (-1, 1):
        offset += front ** 2 * bump(world, (side * 0.012, 0.0, NOSE_BASE + 0.007),
                                    (0.006, 1.0, 0.006), 0.007)
    # Mouth: the muzzle's gentle volume, the lips, and the line between them.
    offset += front * bump(world, (0.0, 0.0, MOUTH), (0.03, 1.0, 0.024), 0.004)
    offset += front ** 2 * bump(world, (0.0, 0.0, MOUTH + 0.0045), (0.02, 1.0, 0.0045), 0.0035)
    offset += front ** 2 * bump(world, (0.0, 0.0, MOUTH - 0.0055), (0.018, 1.0, 0.005), 0.004)
    offset -= front ** 2 * bump(world, (0.0, 0.0, MOUTH), (0.02, 1.0, 0.0012), 0.0015)
    # Chin.
    offset += front * bump(world, (0.0, 0.0, CHIN + 0.016), (0.018, 1.0, 0.012), 0.009)
    return offset


# The eye's opening between the lids, in degrees from the eye's axis: half its width, and how
# far the upper and lower lids stand from the axis in the middle. The iris is 26 degrees round
# the axis (see eyes_texture), so the upper lid covers its top a little and the lower one
# touches its bottom. EYE_OPENING in generate_s3_self_portrait.py must match.
EYE_OPENING = (52.0, 24.0, 25.0)
# The socket around each eye: a cone from the eye's centre whose half-angle (degrees) is given
# towards the ear, the nose, up and down; the face is cut back inside it, so that the lids
# (EYE_LID thick) show between the opening and the cone and the head hides the eye from behind.
EYE_SOCKET = (64.0, 55.0, 47.0, 40.0)
EYE_LID = 0.0013
EYE_RECESS = 0.0015  # the front of the eye behind the face's surface


def lid_edges(h):
    """The lower and upper lids' edges (degrees up from the axis) at h degrees across."""
    half, upper, lower = EYE_OPENING
    t = h / half
    if abs(t) >= 1.0:
        return 0.0, 0.0
    return -lower * (1 - t * t) ** 0.8, upper * (1 - t * t) ** 0.6


def eye_point(centre, side, h, v, radius):
    """The point at h degrees towards the ear and v up from the eye's axis."""
    h, v = math.radians(h), math.radians(v)
    return centre + radius * Vector((side * math.sin(h) * math.cos(v),
                                     -math.cos(h) * math.cos(v), math.sin(v)))


def seat_eyes():
    """The eyes' centres, EYE_RECESS behind the face's front in front of them."""
    centres = []
    for side in (-1, 1):
        target = Vector((side * EYE_SPACING, 0.0, EYE_HEIGHT))
        d = Vector((target.x, -1.0, target.z - HEAD_CENTRE.z)).normalized()
        for _ in range(20):
            point = head_surface(d, carve=False)
            d = (d + Vector((target.x - point.x, 0.0, target.z - point.z)) * 8).normalized()
        centres.append(Vector((target.x, point.y + EYE_RADIUS + EYE_RECESS, target.z)))
    return centres


def socket_carve(world, centres):
    """`world` moved back (+Y) out of the eyes' socket cones, with a soft rim."""
    tangents = [math.tan(math.radians(a)) for a in EYE_SOCKET]
    for centre, side in zip(centres, (-1, 1)):
        q = world - centre
        a, b, f = side * q.x, q.z, -q.y
        ta = tangents[0] if a > 0 else tangents[1]
        tb = tangents[2] if b > 0 else tangents[3]
        cone = math.hypot(a / ta, b / tb)
        k = 0.0015
        if f - cone > -12 * k:
            m = min(f, cone)
            soft = m - k * math.log(math.exp((m - f) / k) + math.exp((m - cone) / k))
            world = world + Vector((0.0, f - soft, 0.0))
    return world


CENTRES = []


def head_surface(direction, carve=True):
    """The point of the head's surface in the unit direction `direction` from the head's centre
    (figure facing -Y): the skull, the face's features, and the eye sockets."""
    d = Vector(direction).normalized()
    world = HEAD_CENTRE + skull(d)
    front = max(0.0, -d.y)
    world += Vector((0.0, -face(world, front), 0.0))
    if carve and front > 0:
        world = socket_carve(world, CENTRES)
    return world


def head():
    """A UV sphere, its rings and segments drawn together around the face (about 2 mm apart
    there), mapped onto head_surface."""
    bm = bmesh.new()
    bmesh.ops.create_uvsphere(bm, u_segments=144, v_segments=96, radius=1.0)
    for v in bm.verts:
        c = v.co.normalized()
        azimuth = math.atan2(c.x, -c.y)
        polar = math.acos(max(-1.0, min(1.0, c.z)))
        azimuth -= 0.55 * math.sin(azimuth)
        polar += 0.45 * math.sin(2 * polar) / 2
        v.co = head_surface((math.sin(polar) * math.sin(azimuth),
                             -math.sin(polar) * math.cos(azimuth), math.cos(polar)))
    return bmesh_object("head", bm)


def ears():
    """Flattened ellipsoids between the brow and the nose's base, set behind the head's middle,
    flaring out a little and leaning back."""
    parts = []
    for side in (-1, 1):
        rotation = (Matrix.Rotation(side * math.radians(20), 4, "Z")
                    @ Matrix.Rotation(math.radians(-12), 4, "X"))
        parts.append(
            ellipsoid(
                f"ear{side}",
                Vector((side * (HEAD_AXES.x - 0.005), 0.016, (EYE_HEIGHT + NOSE_BASE) / 2 + 0.002)),
                (0.010, 0.021, 0.031),
                rotation=rotation,
                levels=1,
            )
        )
    return parts


def grid_object(name, rows):
    """A quad grid through the rows of points."""
    bm = bmesh.new()
    verts = [[bm.verts.new(p) for p in row] for row in rows]
    for r0, r1 in zip(verts, verts[1:]):
        for i in range(len(r0) - 1):
            bm.faces.new([r0[i], r0[i + 1], r1[i + 1], r1[i]])
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    return bmesh_object(name, bm)


def lids(centres):
    """The eyelids, skin: shells EYE_LID thick over each eye beyond the opening, rounded down
    to the eye at their edges, reaching round the eye into the socket's walls."""
    parts = []
    hs = [-80 + 160 * i / 56 for i in range(57)]
    for centre, side in zip(centres, (-1, 1)):
        for upper in (True, False):
            rows = []
            for j in range(13):
                s = (j / 12) ** 1.6
                row = []
                for h in hs:
                    lo, hi = lid_edges(h)
                    edge = hi if upper else lo
                    v = edge + (80 - edge) * s if upper else edge - (80 + edge) * s
                    rise = min(1.0, abs(v - edge) / 5.0)
                    radius = EYE_RADIUS + 0.0002 + (EYE_LID - 0.0002) * math.sqrt(rise)
                    row.append(eye_point(centre, side, h, v, radius))
                rows.append(row)
            parts.append(grid_object(f"lid{side}{'u' if upper else 'l'}", rows))
    return parts


def eyes(head_object, centres):
    """The fronts of the eyeballs, as much as shows between the lids and a little more: a
    patch of the sphere around the opening. A ray that comes back to the camera point from
    behind, as on the 3-sphere, must not meet an eye before the head: every point of each patch
    must be hidden from behind by the head, as seen from the camera point; the sockets' cones
    see to that, and this checks it."""
    from mathutils.bvhtree import BVHTree

    depsgraph = bpy.context.evaluated_depsgraph_get()
    tree = BVHTree.FromObject(head_object, depsgraph)
    camera = camera_point()

    def hidden_from_behind(point):
        d = (point - camera).normalized()
        start = point + 0.5 * d
        hit = tree.ray_cast(start, -d, 0.5)
        return hit[0] is not None and (hit[0] - start).length < 0.5 - 1e-5

    parts = []
    half = EYE_OPENING[0] + 6
    for centre, side in zip(centres, (-1, 1)):
        rows = []
        for j in range(17):
            s = j / 16
            row = []
            for i in range(45):
                h = -half + 2 * half * i / 44
                lo, hi = lid_edges(h)
                row.append(eye_point(centre, side, h, (lo - 5) + (hi - lo + 10) * s, EYE_RADIUS))
            rows.append(row)
        eye = grid_object(f"eye{side}", rows)
        hidden = sum(hidden_from_behind(v.co) for v in eye.data.vertices)
        total = len(eye.data.vertices)
        if hidden < total:
            raise SystemExit(f"eye {side}: {total - hidden} of {total} points seen from behind")
        eye["centre"] = tuple(centre)
        print(f"eye {side}: centre {tuple(round(c, 4) for c in centre)}, all {total} points "
              "hidden from behind")
        parts.append(eye)
    return parts


# How far from the back of the head the hair reaches (degrees) against gamma (degrees from up,
# either side): to the forehead on top, behind and above the ears at the sides, to the nape.
# hairline() runs a smooth curve through them; HAIRLINE in generate_s3_self_portrait.py must
# match.
HAIRLINE = [(0, 156), (30, 152), (55, 141), (75, 121), (90, 99), (105, 81), (125, 71),
            (150, 66), (180, 65)]


def hairline(gamma):
    """How far from the back of the head the hair reaches in the direction gamma (from up
    towards the figure's right): a monotone cubic through HAIRLINE, flat at the top and the
    nape, so that the line has no corners and no bumps, and the locks' tips (hair_tips)."""
    g = math.degrees(abs(math.atan2(math.sin(gamma), math.cos(gamma))))
    xs = [k[0] for k in HAIRLINE]
    ys = [k[1] for k in HAIRLINE]
    slopes = [(ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i]) for i in range(len(xs) - 1)]
    tangents = [0.0] + [(a + b) / 2 if a * b > 0 else 0.0 for a, b in zip(slopes, slopes[1:])] + [0.0]
    for i in range(len(xs) - 1):
        if g <= xs[i + 1]:
            w = xs[i + 1] - xs[i]
            t = (g - xs[i]) / w
            value = ((2 * t**3 - 3 * t**2 + 1) * ys[i] + (t**3 - 2 * t**2 + t) * w * tangents[i]
                     + (-2 * t**3 + 3 * t**2) * ys[i + 1] + (t**3 - t**2) * w * tangents[i + 1])
            return math.radians(value + hair_tips(g, math.degrees(math.atan2(math.sin(gamma), math.cos(gamma)))))
    return math.radians(ys[-1])


def hair_tips(g, signed):
    """Degrees the hair's locks reach past the smooth hairline at g degrees from up (signed: the
    same towards the right): rounded tips at the nape."""
    nape = smoothstep(135.0, 165.0, g) * 2.5 * ((1 + math.cos(2 * math.pi * signed / 17.0)) / 2) ** 2
    return nape


def hair_direction(beta, gamma):
    """The unit direction at the angle beta from the back of the head (+Y in Blender, the
    figure facing -Y) and gamma from up (+Z) towards the figure's right (-X)."""
    return Vector((-math.sin(beta) * math.sin(gamma), math.cos(beta),
                   math.sin(beta) * math.cos(gamma)))


def hair(rings=30, segments=168):
    """A closed cap over the scalp on a grid of rings around the back of the head out to the
    hairline: an outer surface lifted off the skull, fullest on the crown and rounding smoothly
    over the sides and the back, an inner one just under it, and a band joining them along the
    hairline."""
    def surface(beta, gamma, lift):
        d = hair_direction(beta, gamma)
        base = HEAD_CENTRE + skull(d)
        up = 0.5 + 0.5 * d.z
        back = 0.5 + 0.5 * d.y
        fullness = (0.003 + 0.012 * up * up + 0.005 * back * up + 0.006 * d.x * d.x * up
                    + 0.003 * max(0.0, -d.y) * up)
        # Thinner towards the hairline.
        edge = min(1.0, beta / hairline(gamma))
        return base + d * lift * (fullness * (1 - 0.72 * edge ** 3) + 0.0012)

    bm = bmesh.new()
    layers = []
    for lift in (1.0, -0.6):
        grid = [[bm.verts.new(surface(0.0, 0.0, lift))]]
        for k in range(1, rings + 1):
            grid.append([
                bm.verts.new(surface(hairline(g) * k / rings, g, lift))
                for g in (2 * math.pi * m / segments for m in range(segments))
            ])
        layers.append(grid)
    outer, inner = layers
    for grid, flip in ((outer, False), (inner, True)):
        for m in range(segments):
            n = (m + 1) % segments
            face = [grid[0][0], grid[1][m], grid[1][n]]
            bm.faces.new(face[::-1] if flip else face)
            for k in range(1, rings):
                face = [grid[k][m], grid[k + 1][m], grid[k + 1][n], grid[k][n]]
                bm.faces.new(face[::-1] if flip else face)
    for m in range(segments):
        n = (m + 1) % segments
        bm.faces.new([outer[rings][m], inner[rings][m], inner[rings][n], outer[rings][n]])
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    return bmesh_object("hair", bm)

# ---------------------------------------------------------------------------- body and clothes


def neck():
    joints = [(0.0, 0.016, 1.42), (0.0, 0.016, 1.49), (0.0, 0.010, 1.55)]
    return skin_object("neck", joints, [(0, 1), (1, 2)], [0.056, 0.050, 0.047])


def shirt():
    """Torso and short sleeves: a spine from the hips to the collar, branching to the
    shoulders and down the upper arms to above the elbows."""
    joints = [
        (0.0, -0.01, 0.93),  # 0 hem
        (0.0, -0.025, 1.07),  # 1 waist
        (0.0, -0.05, 1.25),  # 2 chest: in front of the eyes' vertical, so looking down meets it
        (0.0, 0.005, 1.40),  # 3 upper chest
        (0.0, 0.012, 1.47),  # 4 collar
        (0.13, 0.008, 1.435),  # 5 right shoulder top
        SHOULDER,  # 6
        tuple(SHOULDER[i] + 0.55 * (ELBOW[i] - SHOULDER[i]) for i in range(3)),  # 7 sleeve end
        mirror((0.13, 0.008, 1.435)),  # 8
        mirror(SHOULDER),  # 9
        mirror(tuple(SHOULDER[i] + 0.55 * (ELBOW[i] - SHOULDER[i]) for i in range(3))),  # 10
        # 11, 12: just above the sleeves' ends, narrower, so that the ends read as cuffs.
        tuple(SHOULDER[i] + 0.47 * (ELBOW[i] - SHOULDER[i]) for i in range(3)),
        mirror(tuple(SHOULDER[i] + 0.47 * (ELBOW[i] - SHOULDER[i]) for i in range(3))),
    ]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (3, 5), (5, 6), (6, 11), (11, 7), (3, 8), (8, 9),
             (9, 12), (12, 10)]
    radii = [
        (0.165, 0.105),
        (0.150, 0.100),
        (0.168, 0.118),
        (0.150, 0.095),
        (0.068, 0.064),
        (0.060, 0.060),
        (0.058, 0.058),
        (0.057, 0.057),
        (0.060, 0.060),
        (0.058, 0.058),
        (0.057, 0.057),
        (0.052, 0.052),
        (0.052, 0.052),
    ]
    return skin_object("shirt", joints, edges, radii)


def arms():
    """Forearms and hands, skin, from inside the sleeves to the fingertips."""
    joints, edges, radii = [], [], []
    for side in (1, -1):
        point = (lambda p: p) if side == 1 else mirror
        start = tuple(SHOULDER[i] + 0.4 * (ELBOW[i] - SHOULDER[i]) for i in range(3))
        hand = (WRIST[0] + 0.005, WRIST[1] - 0.012, WRIST[2] - 0.09)
        tips = (WRIST[0] + 0.004, WRIST[1] - 0.02, WRIST[2] - 0.18)
        thumb = (WRIST[0] - 0.012, WRIST[1] - 0.035, WRIST[2] - 0.07)
        base = len(joints)
        joints += [point(p) for p in (start, ELBOW, WRIST, hand, tips, thumb)]
        edges += [(base, base + 1), (base + 1, base + 2), (base + 2, base + 3),
                  (base + 3, base + 4), (base + 2, base + 5)]
        radii += [0.045, 0.038, 0.028, (0.016, 0.042), (0.012, 0.032), 0.011]
    return skin_object("arms", joints, edges, radii, roots=(0, 6))


def trousers():
    """From the waist through the pelvis, branching at the crotch into the legs."""
    joints = [(0.0, -0.012, 1.00), (0.0, 0.0, 0.88)]
    edges = [(0, 1)]
    radii = [(0.152, 0.102), (0.16, 0.105)]
    for side in (1, -1):
        point = (lambda p: p) if side == 1 else mirror
        base = len(joints)
        # The hems reach down over the shoes' collars.
        joints += [point(p) for p in (HIP, KNEE, (ANKLE[0], ANKLE[1], ANKLE[2] - 0.005))]
        edges += [(1, base), (base, base + 1), (base + 1, base + 2)]
        radii += [0.08, 0.058, 0.05]
    return skin_object("trousers", joints, edges, radii)


# Shoes: heel and toe along y, the sole flat on the ground (z = 0).
SHOE_HEEL = ANKLE[1] + 0.05
SHOE_LENGTH = 0.27
SHOE_HEIGHT = 0.11


def shoe_point(v, x0):
    """The shoe's surface for the unit-sphere point v: a rounded last, wider at the ball,
    high at the heel collar and low at the toe, with a flat sole."""
    t = (1.0 - v.y) / 2  # 0 at the heel, 1 at the toe
    width = 0.041 + 0.008 * math.sin(math.pi * min(1.0, t * 1.2))
    step = min(max((t - 0.3) / 0.5, 0.0), 1.0)
    height = 0.05 + (SHOE_HEIGHT - 0.05) * (1 - step * step * (3 - 2 * step))
    z = height * max(0.0, v.z + 0.8) / 1.8
    return Vector((x0 + v.x * width, SHOE_HEEL - t * SHOE_LENGTH, z))


def shoes():
    parts = []
    for side in (1, -1):
        bm = bmesh.new()
        bmesh.ops.create_uvsphere(bm, u_segments=32, v_segments=16, radius=1.0)
        for v in bm.verts:
            v.co = shoe_point(v.co.normalized(), side * ANKLE[0])
        parts.append(bmesh_object(f"shoe{side}", bm, levels=1))
    return parts


# ---------------------------------------------------------------------------- export


def camera_point():
    return Vector((0.0, NOSE_TIP.y - CAMERA_MARGIN, EYE_HEIGHT))


def to_renderer(p):
    """Blender (Z up, facing -Y) to the renderer's frame around the camera point."""
    c = camera_point()
    return (-(p.x - c.x), -(p.z - c.z), -(p.y - c.y))


def triangles(objects):
    """Vertices in the renderer's frame and triangles of the objects' evaluated meshes."""
    vertices, faces = [], []
    for obj in objects:
        mesh = obj.data
        bm = bmesh.new()
        bm.from_mesh(mesh)
        bmesh.ops.triangulate(bm, faces=bm.faces)
        base = len(vertices)
        vertices += [to_renderer(obj.matrix_world @ v.co) for v in bm.verts]
        faces += [tuple(base + v.index for v in f.verts) for f in bm.faces]
        bm.free()
    return vertices, faces


def cylindrical_uv(p, centre, height_range):
    """u around the vertical axis through `centre` (renderer frame, up -y), from the back,
    v down the height range."""
    u = (math.atan2(p[0] - centre[0], -(p[2] - centre[2])) / (2 * math.pi)) % 1.0
    v = (p[1] - height_range[0]) / (height_range[1] - height_range[0])
    return u, min(max(v, 0.0), 1.0)


def hair_uv(p):
    """The azimuthal map of hair_texture: the angle beta from the back of the head (-z), radius
    0.5 at HAIR_REACH; gamma from up (-y) towards +x."""
    c = to_renderer(HEAD_CENTRE)
    d = Vector((p[0] - c[0], p[1] - c[1], p[2] - c[2])).normalized()
    beta = math.acos(max(-1.0, min(1.0, -d.z)))
    gamma = math.atan2(d.x, -d.y)
    r = 0.5 * min(beta / HAIR_REACH, 1.0)
    return 0.5 - r * math.sin(gamma), 0.5 - r * math.cos(gamma)


def shoe_uv(p):
    """u along the shoe from the heel to the toe, v up from the sole to the collar."""
    heel = to_renderer(Vector((0.0, SHOE_HEEL, 0.0)))[2]
    ground = to_renderer(Vector((0.0, 0.0, 0.0)))[1]
    u = (p[2] - heel) / SHOE_LENGTH
    v = (ground - p[1]) / SHOE_HEIGHT
    return min(max(u, 0.0), 1.0), min(max(v, 0.0), 1.0)


def eye_uv(p, centre):
    d = Vector((p[0] - centre[0], p[1] - centre[1], p[2] - centre[2])).normalized()
    return (math.atan2(d.y, d.x) / (2 * math.pi)) % 1.0, math.acos(max(-1.0, min(1.0, d.z))) / math.pi


def write_obj(path, objects, uv, comment):
    vertices, faces = triangles(objects)
    uvs = [uv(p) for p in vertices]
    # Triangles across the seam where u wraps from 1 to 0 would stretch over the whole texture:
    # their vertices on the u = 0 side get copies at the u = 1 edge.
    copies = {}
    for i, face in enumerate(faces):
        us = [uvs[k][0] for k in face]
        if max(us) - min(us) > 0.5:
            moved = []
            for k in face:
                if uvs[k][0] < 0.5:
                    if k not in copies:
                        copies[k] = len(vertices)
                        vertices.append(vertices[k])
                        uvs.append((1.0, uvs[k][1]))
                    k = copies[k]
                moved.append(k)
            faces[i] = tuple(moved)
    with open(path, "w") as out:
        out.write(f"# {comment}, by scripts/meshes/blender/character.py.\n")
        out.write("# Renderer frame: the camera point at the origin, forward +z, up -y, metres.\n")
        out.writelines(f"v {x:.7g} {y:.7g} {z:.7g}\n" for x, y, z in vertices)
        out.writelines(f"vt {u:.6g} {v:.6g}\n" for u, v in uvs)
        out.writelines(f"f {a + 1}/{a + 1} {b + 1}/{b + 1} {c + 1}/{c + 1}\n" for a, b, c in faces)
    return len(faces), os.path.getsize(path)


def snapshot(directory, parts):
    """Workbench renders for checking the model by eye."""
    colours = {
        "skin": (0.87, 0.66, 0.52), "hair": (0.55, 0.24, 0.11), "eyes": (0.95, 0.95, 0.95),
        "shirt": (0.78, 0.16, 0.16), "trousers": (0.16, 0.22, 0.42), "shoes": (0.25, 0.15, 0.1),
    }
    for material, objects in parts.items():
        mat = bpy.data.materials.new(material)
        mat.diffuse_color = (*colours[material], 1.0)
        for obj in objects:
            obj.data.materials.append(mat)
    scene = bpy.context.scene
    scene.render.engine = "BLENDER_WORKBENCH"
    scene.display.shading.color_type = "MATERIAL"
    scene.render.resolution_x, scene.render.resolution_y = 600, 900
    camera = bpy.data.objects.new("camera", bpy.data.cameras.new("camera"))
    scene.collection.objects.link(camera)
    scene.camera = camera
    camera.data.type = "ORTHO"
    os.makedirs(directory, exist_ok=True)
    for name, (angle, height, scale) in {
        "front": (0, 0.9, 2.0), "side": (90, 0.9, 2.0), "back": (180, 0.9, 2.0),
        "three-quarter": (35, 0.9, 2.0), "face": (20, 1.62, 0.36), "head-back": (200, 1.64, 0.36),
        "head-front": (0, 1.62, 0.32), "head-side": (90, 1.62, 0.32),
    }.items():
        a = math.radians(angle)
        camera.location = (5 * math.sin(a), -5 * math.cos(a), height)
        camera.rotation_euler = (math.pi / 2, 0, a)
        camera.data.ortho_scale = scale
        scene.render.resolution_x, scene.render.resolution_y = (600, 900) if scale > 1 else (600, 600)
        scene.render.filepath = os.path.join(directory, f"{name}.png")
        bpy.ops.render.render(write_still=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    out = "resources/character"
    shots = None
    for flag, value in zip(argv, argv[1:]):
        if flag == "--out":
            out = value
        if flag == "--snapshot":
            shots = value
    clear_scene()
    CENTRES[:] = seat_eyes()
    parts = {
        "skin": [head_object := head(), *lids(CENTRES), *ears(), neck(), arms()],
        "hair": [hair()],
        "eyes": eyes(head_object, CENTRES),
        "shirt": [shirt()],
        "trousers": [trousers()],
        "shoes": shoes(),
    }
    os.makedirs(out, exist_ok=True)
    head_centre = to_renderer(HEAD_CENTRE)
    eye_centres = [to_renderer(Vector(o["centre"])) for o in parts["eyes"]]
    uv = {
        "skin": lambda p: cylindrical_uv(p, head_centre, (-0.12, 1.75)),
        "hair": hair_uv,
        "eyes": lambda p: eye_uv(p, min(eye_centres, key=lambda c: abs(c[0] - p[0]))),
        "shirt": lambda p: cylindrical_uv(p, (0.0, 0.0, head_centre[2]), (0.18, 0.72)),
        "trousers": lambda p: cylindrical_uv(
            p, (0.1 if p[0] > 0 else -0.1, 0.0, head_centre[2]), (0.66, 1.58)
        ),
        "shoes": shoe_uv,
    }
    total = 0
    for material, objects in parts.items():
        count, size = write_obj(os.path.join(out, f"{material}.obj"), objects, uv[material],
                                f"The character's {material}")
        total += count
        print(f"{material}: {count} triangles, {size / 1e6:.2f} MB")
    print(f"total {total} triangles; camera point {tuple(camera_point())} (Blender frame)")
    if shots:
        snapshot(shots, parts)


main()
