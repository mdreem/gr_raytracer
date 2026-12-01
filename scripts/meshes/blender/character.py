"""Model the self-portrait character in Blender and export one OBJ per material.

Run headless:
  /Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup \\
      -P scripts/meshes/blender/character.py -- [--out resources/character] [--snapshot DIR]
      [--no-ao]

A stylised human, 1.75 m and 7.5 heads tall, arms hanging relaxed, in a striped T-shirt,
trousers and derby shoes; only what is visible is modelled, the clothes are the surface:
  - the body follows the average figure's proportions in heads (see "body and clothes"): broad
    shoulders, the shirt hanging straight from the chest to rest on the hips, arms reaching to
    mid-thigh, the knee half way down the leg;
  - each body part is lofted through cross-sections (superellipses with the part's widths and
    a few bumps for muscles and folds); shells that overlap are fused by voxel remeshing,
    smoothed and decimated: arm and hand, torso and sleeves, pelvis and legs;
  - the arms taper from the deltoid and biceps past the elbow's point and the forearm's
    muscles to a wrist wider front to back; the hands have a palm with its pads, four fingers
    of three phalanges on the knuckles' arc, curling a little more towards the little finger,
    and a thumb from low on the wrist lying along the index finger;
  - the T-shirt has a crew neck rolled in round the neck, set-in short sleeves rounding over
    the shoulders and flaring a little to openings that hang lower outside, loose folds to a
    rolled hem that stands off the trousers;
  - the trousers are slim and straight, with folds behind the knee and half a break: the hem
    rests on the shoe's instep in front and covers the heel behind;
  - the shoes have a last wider at the ball, a rounded toe box and an upright heel on a sole
    slab with a heel block and toe spring;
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

UV coordinates are projections into charts, chosen per material (and per triangle) so that the
generated textures read; both sides of the body share texels, mirrored:
  hair      azimuthal about the back of the head, as hair_texture in
            generate_s3_self_portrait.py draws it: radius 0.5 at HAIR_REACH from the back,
            the crown whorl on the upper back;
  skin      the head and neck cylindrical about the head's axis, v the height; the arms below,
            u around each arm's axis, v along it to the fingertips;
  shirt     the torso, u around the body, v the height, so the stripes run round it; the
            sleeves, u around each, v along it; the insides of hems and collar in a band;
  trousers  u around each leg, v the height; the hems' insides in a band;
  shoes     the upper, u from heel to toe, v round from the welt to the top; the sole below;
  eyes      v the angle from the eye's axis, so the iris is a band of v.
Triangles across a seam where u wraps from 1 to 0 get their own vertices at u = 1. Each texture
coordinate carries two more numbers for generate_s3_self_portrait.py (the renderer ignores
them): a key that is larger for the outer of the surfaces sharing a texel, and the ambient
occlusion of the vertex (1 open), from rays against every part and the ground. skin.obj also
lists the nails and knuckles in comments ("# mark"), for the texture.
With --snapshot, workbench renders of the whole figure and close-ups go to DIR.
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
#
# Proportions: 7.5 heads of 0.233 m (Richer's average figure, as Proko's notes give it): the
# nipples a head below the chin, the navel a head lower, the crotch at half the height; the
# shoulders two heads wide over the deltoids, the hips one and a half; the elbow by the navel,
# the wrist by the great trochanter, the hand as long as the face, the upper arm as long as
# the forearm and the palm; the knee half way from the hip to the sole; the foot a head and a
# little more.
#
# Each part is one or more closed shells, lofted through cross-sections (superellipses with the
# part's widths, a few bumps for muscles and folds). Shells of one part that overlap (palm and
# fingers, torso and sleeves, pelvis and legs) are fused by voxel remeshing, smoothed and
# decimated.


def monotone(keys, x):
    """The values at x of a monotone cubic through keys [(x, v0, v1, ...)], flat at the ends."""
    xs = [k[0] for k in keys]
    if x <= xs[0]:
        return keys[0][1:]
    if x >= xs[-1]:
        return keys[-1][1:]
    i = max(j for j in range(len(xs) - 1) if xs[j] <= x)
    w = xs[i + 1] - xs[i]
    t = (x - xs[i]) / w
    out = []
    for c in range(1, len(keys[0])):
        ys = [k[c] for k in keys]
        slopes = [(ys[j + 1] - ys[j]) / (xs[j + 1] - xs[j]) for j in range(len(xs) - 1)]
        tangents = [0.0] + [(a + b) / 2 if a * b > 0 else 0.0 for a, b in zip(slopes, slopes[1:])] + [0.0]
        out.append((2 * t**3 - 3 * t**2 + 1) * ys[i] + (t**3 - 2 * t**2 + t) * w * tangents[i]
                   + (-2 * t**3 + 3 * t**2) * ys[i + 1] + (t**3 - t**2) * w * tangents[i + 1])
    return tuple(out)


def catmull_rom(points, per_segment=24):
    """Points along the Catmull-Rom spline through `points`."""
    p = [Vector(q) for q in points]
    p = [2 * p[0] - p[1]] + p + [2 * p[-1] - p[-2]]
    out = []
    for i in range(1, len(p) - 2):
        a, b, c, d = p[i - 1:i + 3]
        for k in range(per_segment):
            t = k / per_segment
            out.append(0.5 * (2 * b + (c - a) * t + (2 * a - 5 * b + 4 * c - d) * t * t
                              + (3 * b - a - 3 * c + d) * t ** 3))
    out.append(p[-2])
    return out


class Path:
    """A polyline with its arc length: points and tangents at a distance along it (straight on
    beyond its ends), and the nearest point to a point."""

    def __init__(self, points):
        self.points = [Vector(q) for q in points]
        self.lengths = [0.0]
        for a, b in zip(self.points, self.points[1:]):
            self.lengths.append(self.lengths[-1] + (b - a).length)
        self.length = self.lengths[-1]

    def at(self, s):
        n = len(self.points) - 1
        i = 0
        while i < n - 1 and self.lengths[i + 1] < s:
            i += 1
        a, b = self.points[i], self.points[i + 1]
        tangent = (b - a).normalized()
        return a + tangent * (s - self.lengths[i]), tangent

    def nearest(self, q):
        best = None
        for i in range(len(self.points) - 1):
            a, b = self.points[i], self.points[i + 1]
            ab = b - a
            t = (q - a).dot(ab) / ab.length_squared
            if i > 0:
                t = max(t, 0.0)
            if i < len(self.points) - 2:
                t = min(t, 1.0)
            point = a + ab * t
            d = (q - point).length_squared
            if best is None or d < best[0]:
                best = (d, self.lengths[i] + t * ab.length, point, ab.normalized())
        return best[1:]


def frame(tangent, lateral, forward):
    """Unit vectors across the tangent: `lateral` and `forward` made perpendicular to it."""
    lat = (lateral - tangent * lateral.dot(tangent)).normalized()
    fwd = forward - tangent * forward.dot(tangent) - lat * forward.dot(lat)
    return lat, fwd.normalized()


def superellipse(phi, n):
    """(sin, cos) of phi raised to 2/n, keeping their signs: phi = 0 is +cos."""
    s, c = math.sin(phi), math.cos(phi)
    return (math.copysign(abs(s) ** (2 / n), s), math.copysign(abs(c) ** (2 / n), c))


def shell(bm, rows, start=None, end=None):
    """Add a closed shell to bm: rows of points (each a closed loop, the same count), closed by
    a pole at each end (or by the end rows' centroids)."""
    verts = [[bm.verts.new(p) for p in row] for row in rows]
    n = len(rows[0])
    for r0, r1 in zip(verts, verts[1:]):
        for i in range(n):
            bm.faces.new([r0[i], r0[(i + 1) % n], r1[(i + 1) % n], r1[i]])
    for row, pole, flip in ((verts[0], start, True), (verts[-1], end, False)):
        if pole is None:
            pole = sum((v.co for v in row), Vector()) / n
        p = bm.verts.new(pole)
        for i in range(n):
            face = [p, row[i], row[(i + 1) % n]]
            bm.faces.new(face[::-1] if flip else face)


def tube(bm, path, s0, s1, section, lateral, forward, around=32, step=0.004, caps=(0.0, 0.0),
         transform=None):
    """A closed shell along `path` from s0 to s1: section(s, phi) gives (x, y) across it in the
    frame (lateral, forward made perpendicular to the path); within caps[0] of s0 and caps[1] of
    s1 the sections shrink as an ellipsoid's do, rounding the ends."""
    stations = []
    c0, c1 = caps
    if c0 > 0:
        stations += [(s0 + c0 * (1 - math.cos(a)), math.sin(a))
                     for a in (math.pi / 2 * k / 8 for k in range(1, 8))]
    middle = max(2, int(math.ceil((s1 - c1 - s0 - c0) / step)))
    stations += [(s0 + c0 + (s1 - c1 - s0 - c0) * k / middle, 1.0) for k in range(middle + 1)]
    if c1 > 0:
        stations += [(s1 - c1 * (1 - math.cos(a)), math.sin(a))
                     for a in (math.pi / 2 * k / 8 for k in range(7, 0, -1))]
    rows = []
    for s, scale in stations:
        centre, tangent = path.at(s)
        lat, fwd = frame(tangent, lateral, forward)
        row = []
        for i in range(around):
            phi = 2 * math.pi * i / around
            x, y = section(s, phi)
            p = centre + lat * (x * scale) + fwd * (y * scale)
            row.append(transform(p) if transform else p)
        rows.append(row)
    ends = []
    for s in (s0, s1):
        p = path.at(s)[0]
        ends.append(transform(p) if transform else p)
    shell(bm, rows, ends[0] if c0 > 0 else None, ends[1] if c1 > 0 else None)


def fused(name, bm, voxel, smooth, triangles_wanted):
    """The shells in bm fused into one surface: voxel remeshed, smoothed and decimated to about
    `triangles_wanted` triangles."""
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    obj = bmesh_object(name, bm)
    remesh = obj.modifiers.new("remesh", "REMESH")
    remesh.mode = "VOXEL"
    remesh.voxel_size = voxel
    remesh.adaptivity = 0.0
    if smooth:
        smoothing = obj.modifiers.new("smooth", "SMOOTH")
        smoothing.factor = 0.5
        smoothing.iterations = smooth
    obj = evaluated_mesh(obj)
    count = sum(len(p.vertices) - 2 for p in obj.data.polygons)
    decimate = obj.modifiers.new("decimate", "DECIMATE")
    decimate.ratio = min(1.0, triangles_wanted / count)
    return evaluated_mesh(obj)


def mirrored(p):
    return Vector((-p.x, p.y, p.z))


X, Y, Z = Vector((1, 0, 0)), Vector((0, 1, 0)), Vector((0, 0, 1))
FORWARD = -Y


# ---------------------------------------------------------------------------- neck


def neck():
    """From inside the collar to inside the head, leaning a little forward, wider at its base
    where the trapezius runs into the shoulders, with the larynx."""
    keys = [  # z, centre y, half-width, front, back
        (1.385, 0.022, 0.070, 0.054, 0.062),
        (1.43, 0.018, 0.062, 0.050, 0.058),
        (1.47, 0.014, 0.056, 0.048, 0.053),
        (1.52, 0.011, 0.053, 0.047, 0.050),
        (1.565, 0.008, 0.051, 0.046, 0.049),
    ]
    rows = []
    for k in range(37):
        z = 1.385 + 0.18 * k / 36
        yc, w, front, back = monotone(keys, z)
        row = []
        for i in range(64):
            sx, cy = superellipse(2 * math.pi * i / 64, 2.2)
            y = yc + (back if cy > 0 else front) * cy
            x = w * sx
            if cy < 0:
                y -= 0.003 * math.exp(-((z - 1.505) / 0.012) ** 2 - (x / 0.011) ** 2)
            row.append(Vector((x, y, z)))
        rows.append(row)
    bm = bmesh.new()
    shell(bm, rows)
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    return bmesh_object("neck", bm)


# ---------------------------------------------------------------------------- shirt

# The torso's cross-sections from the hem to the shoulders: z, half-width, depth in front and
# behind (from y = 0), superellipse exponent. The shirt hangs straight past the waist, as a
# man's T-shirt does, and rests on the hips at the hem.
TORSO = [
    (0.885, 0.166, 0.100, 0.112, 2.3),
    (0.95, 0.160, 0.098, 0.106, 2.3),
    (1.05, 0.152, 0.100, 0.096, 2.4),
    (1.15, 0.158, 0.106, 0.097, 2.5),
    (1.25, 0.170, 0.116, 0.106, 2.6),
    (1.32, 0.174, 0.112, 0.112, 2.6),
    (1.40, 0.166, 0.094, 0.102, 2.4),
]
SHIRT_HEM = 0.885
SHOULDER_RING = 1.40
# The neckline: a crew neck round the neck's base, lower in front.
COLLAR = (0.069, 0.061, 0.062, 1.466, 0.012)  # half-width, front, back, middle z, front-back drop
# The shoulder joint (the deltoid's centre), the elbow and the wrist; the arm hangs slightly
# away from the body, the elbow a little behind, the forearm forward to the wrist.
SHOULDER = Vector((0.168, 0.012, 1.388))
ELBOW = Vector((0.226, 0.034, 1.100))
WRIST = Vector((0.243, -0.004, 0.862))
SLEEVE_LENGTH = 0.19  # from the shoulder joint, along the upper arm, on the sleeve's inner side
SLEEVE_TILT = 0.018  # how much longer it is on the outside
SLEEVE_CAP = 0.04
# The armhole seam: a plane through the shoulder, its normal out and down.
ARMHOLE = (Vector((0.160, 0.0, 1.40)), Vector((1.0, 0.0, -0.32)).normalized())


def collar_point(phi, inset=0.0):
    w, front, back, z, drop = COLLAR
    s, c = math.sin(phi), math.cos(phi)
    return Vector(((w - inset) * s, 0.012 + ((back if c > 0 else front) - inset) * c, z + drop * c))


def torso_point(z, phi):
    w, front, back, n = monotone(TORSO, z)
    sx, cy = superellipse(phi, n)
    x, y = w * sx, (back if cy > 0 else front) * cy
    # Chest and shoulder blades under the cloth.
    if cy < 0:
        for side in (-1, 1):
            y -= 0.006 * math.exp(-((x - side * 0.07) / 0.06) ** 2 - ((z - 1.27) / 0.045) ** 2)
    else:
        for side in (-1, 1):
            y += 0.005 * math.exp(-((x - side * 0.085) / 0.06) ** 2 - ((z - 1.33) / 0.06) ** 2)
    # Loose folds hanging to the hem.
    fold = 0.003 * smoothstep(1.12, 0.90, z) * math.sin(7 * phi + 0.8)
    return Vector((x + fold * math.sin(phi), y + fold * math.cos(phi), z))


def upper_torso_point(t, phi):
    """Over the shoulders, from the shoulder ring (t = 0, going straight up) to the collar (t = 1,
    coming in nearly level): the trapezius' slope at the sides, the upper chest and the back
    rising more steeply."""
    a = torso_point(SHOULDER_RING, phi)
    b = collar_point(phi)
    out = Vector((a.x - b.x, a.y - b.y, 0.0))
    run = out.length
    side = abs(math.sin(phi))
    slope = math.radians(27 + 28 * (1 - side) ** 2)
    p1 = a + Z * (0.35 * (b.z - a.z))
    p2 = b + out.normalized() * (0.45 * run * math.cos(slope)) - Z * (0.45 * run * math.sin(slope))
    u = 1 - t
    return u ** 3 * a + 3 * u * u * t * p1 + 3 * u * t * t * p2 + t ** 3 * b


def sleeve_axis():
    d = (ELBOW - SHOULDER).normalized()
    return SHOULDER, d


def sleeve_end(phi):
    """Where the sleeve ends along its axis, phi from its back (0) round by the outside."""
    return SLEEVE_LENGTH + SLEEVE_TILT * (0.5 + 0.5 * math.sin(phi))


def sleeve_shell(bm, side):
    """The short sleeve over the shoulder and upper arm: a rounded cap over the deltoid,
    slightly flared to an opening that hangs lower outside, rolled in at the hem."""
    origin, d = sleeve_axis()
    lat, fwd = frame(d, X, FORWARD)
    count = 64
    phis = [2 * math.pi * i / count for i in range(count)]

    def point(s, phi, inset=0.0, scale=1.0):
        a = monotone([(0.0, 0.054), (0.10, 0.056), (0.17, 0.057), (0.21, 0.060)], s)[0] - inset
        b = monotone([(0.0, 0.060), (0.10, 0.060), (0.17, 0.060), (0.21, 0.063)], s)[0] - inset
        sx, cy = superellipse(phi, 2.0)
        # phi from behind round by the outside.
        return origin + d * s + (lat * (a * sx) - fwd * (b * cy)) * scale

    rows = []
    for k in range(1, 9):  # the cap
        angle = math.pi / 2 * k / 8
        rows.append([point(-SLEEVE_CAP * math.cos(angle), phi, scale=math.sin(angle)) for phi in phis])
    for k in range(1, 41):
        rows.append([point(sleeve_end(phi) * k / 40, phi) for phi in phis])
    # The hem rolled in, and a lining a little way up inside.
    rows.append([point(sleeve_end(phi) + 0.003, phi, 0.003) for phi in phis])
    rows.append([point(sleeve_end(phi), phi, 0.006) for phi in phis])
    rows.append([point(sleeve_end(phi) - 0.02, phi, 0.006) for phi in phis])
    top = origin - d * SLEEVE_CAP
    if side < 0:
        rows = [[mirrored(p) for p in row] for row in rows]
        top = mirrored(top)
    shell(bm, rows, top)


def shirt():
    """Torso and short sleeves, fused; the hem and the collar rolled in, the hem standing a
    little off the trousers."""
    bm = bmesh.new()
    around = 96
    phis = [2 * math.pi * i / around for i in range(around)]
    rows = []

    def inward(p, distance):
        q = Vector((p.x, p.y - 0.006, 0.0))
        return p - q.normalized() * distance

    hem = [torso_point(SHIRT_HEM, phi) for phi in phis]
    rows.append([inward(p, 0.006) + Z * 0.025 for p in hem])
    rows.append([inward(p, 0.006) for p in hem])
    rows.append([inward(p, 0.003) - Z * 0.003 for p in hem])
    for k in range(72):
        z = SHIRT_HEM + (SHOULDER_RING - SHIRT_HEM) * k / 72
        rows.append([torso_point(z, phi) for phi in phis])
    for k in range(20):
        rows.append([upper_torso_point(k / 20, phi) for phi in phis])
    rows.append([collar_point(phi) for phi in phis])
    rows.append([collar_point(phi, 0.003) + Z * 0.003 for phi in phis])
    rows.append([collar_point(phi, 0.006) for phi in phis])
    rows.append([collar_point(phi, 0.006) - Z * 0.02 for phi in phis])
    shell(bm, rows)
    for side in (1, -1):
        sleeve_shell(bm, side)
    return fused("shirt", bm, 0.002, 2, 26000)


# ---------------------------------------------------------------------------- arms and hands

# Sections of the arm along its length from the shoulder joint: s, half-width out to the side,
# depth in front, depth behind. Deltoid and biceps, the elbow's point behind, the forearm's
# muscles below the elbow tapering to a wrist wider front to back than across.
ARM = [
    (0.00, 0.042, 0.044, 0.044),
    (0.10, 0.045, 0.046, 0.047),
    (0.17, 0.044, 0.048, 0.046),
    (0.25, 0.039, 0.041, 0.042),
    (0.30, 0.036, 0.035, 0.042),
    (0.35, 0.040, 0.039, 0.039),
    (0.42, 0.036, 0.036, 0.035),
    (0.50, 0.027, 0.031, 0.030),
    (0.55, 0.021, 0.029, 0.028),
    (0.58, 0.017, 0.028, 0.027),
]
HAND_TWIST = math.radians(18)  # the back of the hand turned from the side towards the front
# Fingers: base on the knuckle arc (along the hand, across from the little finger's side to the
# index's, out of the back), the phalanges' lengths, the radius at the base and at the tip,
# relaxed curl at each joint (degrees, the little finger most), and spread (degrees).
FINGERS = [
    ((0.090, 0.0275, 0.000), (0.040, 0.025, 0.020), 0.0102, 0.0084, (6, 14, 8), 4),
    ((0.095, 0.0090, 0.001), (0.044, 0.028, 0.021), 0.0105, 0.0086, (10, 18, 10), 0),
    ((0.091, -0.0095, 0.000), (0.041, 0.027, 0.020), 0.0098, 0.0081, (14, 22, 12), -4),
    ((0.081, -0.0270, -0.001), (0.032, 0.021, 0.018), 0.0088, 0.0073, (18, 26, 14), -9),
]
THUMB = ((0.010, 0.019, -0.008), (0.042, 0.031, 0.026), 0.0130, 0.0094)
MARKS = []  # nails and knuckles, written into skin.obj for the texture


def arm_path():
    return Path(catmull_rom([SHOULDER + (SHOULDER - ELBOW).normalized() * 0.05, SHOULDER,
                             ELBOW, WRIST, WRIST + (WRIST - ELBOW).normalized() * 0.04]))


def hand_frame():
    """The wrist and the hand's axes: along it to the fingers, across it from the little
    finger's side to the index's (forward), and out of its back (outwards and forward)."""
    path = arm_path()
    s, _, _ = path.nearest(WRIST)
    along = path.at(s)[1]
    lat, fwd = frame(along, X, FORWARD)
    back = lat * math.cos(HAND_TWIST) + fwd * math.sin(HAND_TWIST)
    across = fwd * math.cos(HAND_TWIST) - lat * math.sin(HAND_TWIST)
    return WRIST, along, across, back


def rotate(v, axis, degrees):
    return Matrix.Rotation(math.radians(degrees), 3, axis) @ v


def finger_shell(bm, base, lengths, r0, r1, curls, spread, back_axis, along, across, transform,
                 name):
    """A finger as a tube through its joints, curling towards the palm, with a rounded tip;
    records its nail and knuckles."""
    direction = rotate(along, back_axis, -spread)
    side = direction.cross(back_axis).normalized()
    joints = [base - direction * 0.018, base]
    dirs = []
    for length, curl in zip(lengths, curls):
        direction = rotate(direction, side, -curl)
        dirs.append(direction)
        joints.append(joints[-1] + direction * length)
    path = Path(catmull_rom(joints, 10))
    total = path.length
    s_joints = [path.nearest(j)[0] for j in joints[1:]]

    def section(s, phi):
        t = min(max((s - s_joints[0]) / (total - s_joints[0]), 0.0), 1.0)
        r = r0 + (r1 - r0) * t
        for sj in s_joints[1:3]:
            r *= 1 + 0.05 * math.exp(-((s - sj) / 0.005) ** 2)
        sx, cy = superellipse(phi, 2.2)
        return r * 1.06 * sx, r * (0.92 if cy > 0 else 1.0) * cy

    # The section's x runs across the finger, y out of its back.
    tube(bm, path, 0.0, total, section, across, back_axis, around=20, step=0.003,
         caps=(0.006, r1 * 1.1), transform=transform)
    tip, tangent = path.at(total - r1 * 1.1)
    lat, fwd = frame(tangent, across, back_axis)
    nail = tip - tangent * (0.35 * lengths[2]) + fwd * (r1 * 0.95)
    MARKS.append(("nail", transform(nail), transform(nail + tangent) - transform(nail),
                  transform(nail + fwd) - transform(nail), 0.55 * lengths[2], 1.25 * r1))
    for j, d in zip(joints[1:3], dirs[:2]):
        lat, fwd = frame(d, across, back_axis)
        MARKS.append(("knuckle", transform(j + fwd * r0), transform(j + d) - transform(j),
                      transform(j + fwd) - transform(j), 0.012, r0 * 1.6))


def arm(side):
    """Arm and hand, skin, from inside the sleeve to the fingertips: lofted upper arm and
    forearm, palm with the thenar and hypothenar pads, four fingers on the knuckles' arc and the
    thumb from low on the wrist, fused."""
    transform = (lambda p: p) if side > 0 else mirrored
    bm = bmesh.new()
    path = arm_path()
    start, _, _ = path.nearest(SHOULDER)
    wrist, _, _ = path.nearest(WRIST)

    def arm_section(s, phi):
        a, front, back = monotone(ARM, s - start)
        sx, cy = superellipse(phi, 2.1)
        # x out to the side, y forward: cy > 0 is the front.
        return a * cy, (front if sx > 0 else back) * sx

    tube(bm, path, start - 0.01, wrist + 0.035, arm_section, X, FORWARD, around=40, step=0.006,
         caps=(0.03, 0.02), transform=transform)
    origin, along, across, back = hand_frame()

    def at(l, a, d):
        return origin + along * l + across * a + back * d

    palm = Path([at(-0.02, 0.0, 0.0), at(0.10, 0.0, 0.0)])

    def palm_section(s, phi):
        l = s - 0.02
        half = monotone([(-0.02, 0.026), (0.0, 0.029), (0.05, 0.037), (0.085, 0.041)], l)[0]
        top, bottom = monotone([(-0.02, 0.015, 0.016), (0.01, 0.013, 0.015), (0.05, 0.011, 0.014), (0.085, 0.010, 0.011)], l)
        sx, cy = superellipse(phi, 2.8)
        return half * sx, (top if cy > 0 else bottom) * cy

    tube(bm, palm, 0.0, 0.12, palm_section, across, back, around=40, step=0.004,
         caps=(0.0, 0.014), transform=transform)
    # The pads of the palm: the thumb's ball and the little finger's side.
    for centre, axes in (((0.032, 0.020, -0.010), (0.032, 0.015, 0.011)),
                         ((0.048, -0.027, -0.008), (0.036, 0.011, 0.009))):
        pad = Path([at(centre[0] - axes[0], centre[1], centre[2]),
                    at(centre[0] + axes[0], centre[1], centre[2])])
        tube(bm, pad, 0.0, 2 * axes[0],
             lambda s, phi, axes=axes: (axes[1] * math.sin(phi), axes[2] * math.cos(phi)),
             across, back, around=20, step=0.004, caps=(axes[0], axes[0]), transform=transform)
    for (l, a, d), lengths, r0, r1, curls, spread in FINGERS:
        finger_shell(bm, at(l, a, d), lengths, r0, r1, curls, spread, back, along, across,
                     transform, "finger")
    # The thumb: from low on the wrist, out towards the index side and the palm, lying along the
    # index finger, its nail turned to face forward and out.
    (l, a, d), lengths, r0, r1 = THUMB
    thumb_dir = rotate(rotate(along, back, -26), across, -32).normalized()
    thumb_back = (back * 0.45 + across * 0.9)
    thumb_back = (thumb_back - thumb_dir * thumb_back.dot(thumb_dir)).normalized()
    thumb_across = thumb_dir.cross(thumb_back).normalized()
    finger_shell(bm, at(l, a, d), lengths, r0, r1, (0, 14, 16), 0, thumb_back, thumb_dir,
                 thumb_across, transform, "thumb")
    obj = fused(f"arm{side}", bm, 0.0016, 2, 12000)
    return obj


# ---------------------------------------------------------------------------- trousers

PELVIS = [  # z, half-width, depth in front, behind
    (0.805, 0.090, 0.060, 0.070),
    (0.825, 0.138, 0.080, 0.092),
    (0.84, 0.152, 0.086, 0.100),
    (0.88, 0.154, 0.086, 0.100),
    (0.95, 0.147, 0.086, 0.092),
    (1.03, 0.140, 0.086, 0.086),
]
HIP = Vector((0.088, 0.004, 0.93))
KNEE = Vector((0.095, -0.006, 0.49))
ANKLE = Vector((0.100, 0.018, 0.10))
LEG = [  # z, half-width outside, inside, depth in front, behind
    (0.06, 0.057, 0.055, 0.062, 0.062),
    (0.16, 0.056, 0.054, 0.060, 0.061),
    (0.28, 0.057, 0.054, 0.060, 0.062),
    (0.40, 0.058, 0.055, 0.062, 0.064),
    (0.49, 0.060, 0.057, 0.066, 0.064),
    (0.56, 0.062, 0.058, 0.066, 0.068),
    (0.70, 0.070, 0.066, 0.076, 0.080),
    (0.82, 0.071, 0.070, 0.076, 0.082),
    (0.93, 0.064, 0.066, 0.068, 0.072),
]
# The hem: half a break, resting on the shoe's instep in front and longer behind, over the heel.
HEM_FRONT, HEM_BACK = 0.075, 0.038


def leg_axis():
    return Path(catmull_rom([HIP + Z * 0.05, HIP, KNEE, ANKLE, Vector((0.100, 0.020, 0.0))]))


LEG_CENTRES = []


def leg_centre(z):
    """The leg's axis at the height z."""
    if not LEG_CENTRES:
        LEG_CENTRES[:] = sorted(leg_axis().points, key=lambda p: p.z)
    pts = LEG_CENTRES
    if z <= pts[0].z:
        return pts[0]
    for a, b in zip(pts, pts[1:]):
        if b.z >= z:
            t = (z - a.z) / max(b.z - a.z, 1e-9)
            return a + (b - a) * t
    return pts[-1]


def hem_height(phi):
    c = math.cos(phi)  # 1 behind
    return (HEM_FRONT + HEM_BACK) / 2 - (HEM_FRONT - HEM_BACK) / 2 * c


def leg_point(z, phi, inset=0.0):
    """The trouser leg at height z, phi from behind round by the outside."""
    centre = leg_centre(z)
    out, inside, front, back = monotone(LEG, z)
    s, c = math.sin(phi), math.cos(phi)
    sx, cy = superellipse(phi, 2.15)
    x = (out if s > 0 else inside) * sx
    y = (back if c > 0 else front) * cy
    if c < 0:
        # Half a break: the cloth folds forward above the shoe, a softer ripple above it, and
        # the knee pushes forward.
        y -= (0.007 * math.exp(-((z - 0.112) / 0.012) ** 2)
              - 0.002 * math.exp(-((z - 0.145) / 0.01) ** 2)
              + 0.003 * math.exp(-((z - 0.50) / 0.04) ** 2)) * (-c) ** 1.5
    else:
        # Folds gathered behind the knee.
        y -= (0.0018 * math.exp(-((z - 0.468) / 0.007) ** 2) + 0.0012 * math.exp(-((z - 0.497) / 0.006) ** 2)) * c * (1 + 0.5 * math.sin(3 * phi))
    r = math.hypot(x, y)
    if inset and r > 0:
        x, y = x * (r - inset) / r, y * (r - inset) / r
    return Vector((centre.x + x, centre.y + y, z))


def trousers():
    """The pelvis and both legs, fused; each leg's hem rolled in and recessed."""
    bm = bmesh.new()
    around = 72
    phis = [2 * math.pi * i / around for i in range(around)]
    rows = []
    for k in range(40):
        z = PELVIS[0][0] + (PELVIS[-1][0] - PELVIS[0][0]) * k / 39
        w, front, back = monotone(PELVIS, z)
        row = []
        for phi in phis:
            sx, cy = superellipse(phi, 2.25)
            row.append(Vector((w * sx, (back if cy > 0 else front) * cy, z)))
        rows.append(row)
    shell(bm, rows, Vector((0, 0.0, 0.797)), None)
    for side in (1, -1):
        rows = []
        hems = [hem_height(phi) for phi in phis]
        rows.append([leg_point(h + 0.025, phi, 0.006) for h, phi in zip(hems, phis)])
        rows.append([leg_point(h, phi, 0.006) for h, phi in zip(hems, phis)])
        rows.append([leg_point(h, phi, 0.003) - Z * 0.003 for h, phi in zip(hems, phis)])
        for k in range(1, 121):
            t = k / 120
            rows.append([leg_point(h + (0.93 - h) * t, phi) for h, phi in zip(hems, phis)])
        if side < 0:
            rows = [[mirrored(p) for p in row] for row in rows]
        top = HIP + Z * 0.04
        shell(bm, rows, None, mirrored(top) if side < 0 else top)
    return fused("trousers", bm, 0.0022, 2, 18000)


# ---------------------------------------------------------------------------- shoes

SHOE_LENGTH = 0.27
SHOE_HEEL = 0.068  # the heel's back, y
SHOE_X = 0.100
TOE_OUT = 6.0  # degrees
SOLE_HEEL, SOLE_FRONT = 0.024, 0.014
# Along the shoe from the heel (t = 0) to the toe: half-width, the upper's top, the outline's
# centre shifted out (+) or in.
SHOE = [
    (0.00, 0.010, 0.088, 0.0),
    (0.04, 0.025, 0.088, 0.0),
    (0.12, 0.031, 0.086, 0.0),
    (0.25, 0.034, 0.080, 0.001),
    (0.40, 0.037, 0.076, 0.002),
    (0.55, 0.042, 0.069, 0.002),
    (0.70, 0.046, 0.058, 0.0),
    (0.82, 0.044, 0.052, -0.003),
    (0.91, 0.036, 0.046, -0.005),
    (0.97, 0.022, 0.039, -0.006),
    (1.00, 0.008, 0.034, -0.006),
]


def sole_bottom(t):
    return 0.010 * smoothstep(0.78, 1.0, t) ** 1.5


def sole_top(t):
    return sole_bottom(t) + SOLE_FRONT + (SOLE_HEEL - SOLE_FRONT) * smoothstep(0.36, 0.26, t)


def shoe_place(side):
    """Shoe frame (x out, t along, z up) to the figure."""
    rotation = Matrix.Rotation(math.radians(TOE_OUT), 3, "Z")

    def place(x, t, z):
        p = rotation @ Vector((x, -t * SHOE_LENGTH, z)) + Vector((SHOE_X, SHOE_HEEL, 0.0))
        return mirrored(p) if side < 0 else p
    return place


def shoe_local(p):
    """Figure (either shoe) to the shoe frame: x out, t along, z up."""
    q = Vector((abs(p.x), p.y, p.z)) - Vector((SHOE_X, SHOE_HEEL, 0.0))
    q = Matrix.Rotation(-math.radians(TOE_OUT), 3, "Z") @ q
    return q.x, -q.y / SHOE_LENGTH, q.z


def shoes():
    """Derby shoes: an upper on a last, wider at the ball, the toe box rounded down, the heel
    upright; a sole slab a little wider than the upper with a heel block and toe spring."""
    parts = []
    stations = [0.5 - 0.5 * math.cos(math.pi * (0.006 + 0.988 * k / 48)) for k in range(49)]
    for side in (1, -1):
        place = shoe_place(side)
        bm = bmesh.new()
        rows = []
        for t in stations:
            w, top, xc = monotone(SHOE, t)
            bottom = sole_top(t) - 0.004
            mid, half = (top + bottom) / 2, (top - bottom) / 2
            row = []
            for i in range(40):
                phi = 2 * math.pi * i / 40  # 0 at the top
                s, c = math.sin(phi), math.cos(phi)
                n = 2.6 if c > 0 else 5.0
                sx, cz = superellipse(phi, n)
                row.append(place(xc + w * sx, t, mid + half * cz))
            rows.append(row)
        shell(bm, rows)
        upper = bmesh_object(f"upper{side}", bm)
        upper["chart"] = "upper"
        bm = bmesh.new()
        rows = []
        for t in stations:
            w, _, xc = monotone(SHOE, t)
            w += 0.0028
            t2 = -0.012 + 1.024 * t
            lo, hi = sole_bottom(t), sole_top(t)
            mid, half = (lo + hi) / 2, (hi - lo) / 2
            row = []
            for i in range(28):
                sx, cz = superellipse(2 * math.pi * i / 28, 7.0)
                row.append(place(xc + w * sx, t2, mid + half * cz))
            rows.append(row)
        shell(bm, rows)
        sole = bmesh_object(f"sole{side}", bm)
        sole["chart"] = "sole"
        for obj in (upper, sole):
            mesh = obj.data
            bm = bmesh.new()
            bm.from_mesh(mesh)
            bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
            bm.to_mesh(mesh)
            bm.free()
        parts += [upper, sole]
    return parts


# ---------------------------------------------------------------------------- shading

AO = {}


def ambient_occlusion(targets, everything, rays=32, reach=0.2):
    """How open each vertex of the targets is (1 open, 0 enclosed): rays over the hemisphere of
    its normal, cosine weighted, against every part and the ground, a hit nearer counting more."""
    from mathutils.bvhtree import BVHTree

    verts, polys = [], []
    for obj in everything:
        base = len(verts)
        verts += [obj.matrix_world @ v.co for v in obj.data.vertices]
        polys += [[base + i for i in p.vertices] for p in obj.data.polygons]
    base = len(verts)
    verts += [Vector((-3, -3, 0)), Vector((3, -3, 0)), Vector((3, 3, 0)), Vector((-3, 3, 0))]
    polys.append([base, base + 1, base + 2, base + 3])
    tree = BVHTree.FromPolygons(verts, polys)
    golden = math.pi * (3 - math.sqrt(5))
    directions = []
    for k in range(rays):
        r = math.sqrt((k + 0.5) / rays)
        a = golden * k
        directions.append((r * math.cos(a), r * math.sin(a), math.sqrt(1 - r * r)))
    for obj in targets:
        values = []
        rotation = obj.matrix_world.to_3x3()
        for v in obj.data.vertices:
            n = (rotation @ v.normal).normalized()
            t1 = n.orthogonal().normalized()
            t2 = n.cross(t1)
            p = obj.matrix_world @ v.co + n * 0.001
            blocked = 0.0
            for dx, dy, dz in directions:
                hit = tree.ray_cast(p, t1 * dx + t2 * dy + n * dz, reach)
                if hit[0] is not None:
                    blocked += 1 - hit[3] / reach
            values.append(1 - blocked / rays)
        AO[obj.name] = values


# ---------------------------------------------------------------------------- export


def camera_point():
    return Vector((0.0, NOSE_TIP.y - CAMERA_MARGIN, EYE_HEIGHT))


def to_renderer(p):
    """Blender (Z up, facing -Y) to the renderer's frame around the camera point."""
    c = camera_point()
    return (-(p.x - c.x), -(p.z - c.z), -(p.y - c.y))


class Chart:
    """A projection of part of a material's surface into its texture: uv(p) for a point p in
    Blender's frame gives (u, v, key), key larger the further out (so that where surfaces share
    texels the outer one is baked); `wraps` if u is periodic."""

    def __init__(self, uv, wraps=True):
        self.uv = uv
        self.wraps = wraps


def around(q, lat, fwd):
    """u from behind (0), by `lat` (0.25), the front (0.5)."""
    return (math.atan2(q.dot(lat), -q.dot(fwd)) / (2 * math.pi)) % 1.0


# Skin: the head and neck in v < SKIN_HEAD_V, cylindrical about the head's vertical axis, v
# the height from SKIN_TOP to SKIN_TOP + SKIN_HEAD_SPAN below the camera point; the arms (both
# on the same texels, mirrored) below, u around each arm's axis, v along it over SKIN_ARM_SPAN
# from SKIN_ARM_START before the shoulder joint.
SKIN_TOP, SKIN_HEAD_SPAN, SKIN_HEAD_V = -0.12, 0.37, 0.5
SKIN_ARM_START, SKIN_ARM_SPAN = 0.05, 0.80


def head_chart():
    centre = to_renderer(HEAD_CENTRE)

    def uv(p):
        r = to_renderer(p)
        u = (math.atan2(r[0] - centre[0], -(r[2] - centre[2])) / (2 * math.pi)) % 1.0
        v = SKIN_HEAD_V * min(max((r[1] - SKIN_TOP) / SKIN_HEAD_SPAN, 0.0), 0.999)
        return u, v, math.hypot(r[0], r[2] - centre[2])
    return Chart(uv)


def arm_chart():
    origin, along, _, _ = hand_frame()
    path = arm_path()
    points = [q for q in path.points if (q - origin).dot(along) < 0] + [origin + along * 0.21]
    axis = Path(points)
    start, _, _ = axis.nearest(SHOULDER)

    def uv(p):
        q = Vector((abs(p.x), p.y, p.z))
        s, point, tangent = axis.nearest(q)
        lat, fwd = frame(tangent, X, FORWARD)
        v = (s - start + SKIN_ARM_START) / SKIN_ARM_SPAN
        return (around(q - point, lat, fwd), SKIN_HEAD_V + (1 - SKIN_HEAD_V) * min(max(v, 0.0), 0.999),
                (q - point).length)
    return Chart(uv)


# Shirt: the torso in v < SHIRT_TORSO_V (u around the body from behind by the figure's left,
# v the height down from SHIRT_TOP over SHIRT_SPAN), the sleeves (mirrored) from SHIRT_SLEEVE_V
# to SHIRT_LINING_V (u around the sleeve, v along it from SLEEVE_CAP above the shoulder joint
# over SHIRT_SLEEVE_SPAN), and the insides of the hem, collar and sleeves in a band below.
SHIRT_TOP, SHIRT_SPAN = 1.49, 0.62
SHIRT_TORSO_V, SHIRT_SLEEVE_V, SHIRT_LINING_V = 0.66, 0.68, 0.95
SHIRT_SLEEVE_SPAN = 0.27


def shirt_charts():
    origin, d = sleeve_axis()
    lat, fwd = frame(d, X, FORWARD)

    def torso(p):
        q = Vector((p.x, p.y - 0.006, 0.0))
        v = (SHIRT_TOP - p.z) / SHIRT_SPAN
        return around(q, X, FORWARD), SHIRT_TORSO_V * min(max(v, 0.0), 0.999), q.length

    def sleeve(p):
        q = Vector((abs(p.x), p.y, p.z)) - origin
        s = q.dot(d)
        r = q - d * s
        v = (s + SLEEVE_CAP) / SHIRT_SLEEVE_SPAN
        return (around(r, lat, fwd),
                SHIRT_SLEEVE_V + (SHIRT_LINING_V - 0.01 - SHIRT_SLEEVE_V) * min(max(v, 0.0), 1.0),
                r.length)

    def lining(p):
        u, _, key = torso(p)
        return u, (SHIRT_LINING_V + 1) / 2, key

    charts = Chart(torso), Chart(sleeve), Chart(lining)
    point, normal = ARMHOLE

    def chart_of(obj, centroid, n):
        q = Vector((abs(centroid.x), centroid.y, centroid.z))
        r = q - origin
        along = r.dot(d)
        r -= d * along
        in_sleeve = ((q - point).dot(normal) > 0 and -SLEEVE_CAP - 0.01 < along < SLEEVE_LENGTH + SLEEVE_TILT + 0.01
                     and r.length < 0.075)
        if in_sleeve:
            nq = Vector((n.x if centroid.x >= 0 else -n.x, n.y, n.z))
            if r.length > 0 and nq.normalized().dot(r.normalized()) < -0.6:
                return charts[2]
            return charts[1]
        radial = Vector((centroid.x, centroid.y - 0.006, 0.0))
        if radial.length > 0 and n.normalized().dot(radial.normalized()) < -0.6:
            return charts[2]
        return charts[0]
    return chart_of


# Trousers: each leg (mirrored) u around a vertical axis through it from behind by the outside,
# v the height down from TROUSERS_TOP over TROUSERS_SPAN to TROUSERS_LINING_V; the insides of the
# hems in a band below.
TROUSERS_TOP, TROUSERS_SPAN, TROUSERS_LINING_V = 1.03, 1.0, 0.95
TROUSERS_AXIS = (0.095, 0.010)


def trouser_charts():
    def leg(p):
        q = Vector((abs(p.x) - TROUSERS_AXIS[0], p.y - TROUSERS_AXIS[1], 0.0))
        v = (TROUSERS_TOP - p.z) / TROUSERS_SPAN
        return around(q, X, FORWARD), (TROUSERS_LINING_V - 0.01) * min(max(v, 0.0), 1.0), q.length

    def lining(p):
        u, _, key = leg(p)
        return u, (TROUSERS_LINING_V + 1) / 2, key

    charts = Chart(leg), Chart(lining)

    def chart_of(obj, centroid, n):
        q = Vector((abs(centroid.x) - TROUSERS_AXIS[0], centroid.y - TROUSERS_AXIS[1], 0.0))
        nq = Vector((n.x if centroid.x >= 0 else -n.x, n.y, 0.0))
        if centroid.z < 0.2 and q.length > 0 and nq.length > 0 and nq.normalized().dot(q.normalized()) < -0.6:
            return charts[1]
        return charts[0]
    return chart_of


# Shoes: the upper in v > SHOE_UPPER_V, u along the shoe from the heel, v round from the welt to
# the top's midline (both sides on the same texels); the sole below, v its height over SOLE_HEEL.
SHOE_UPPER_V = 0.14


def shoe_charts():
    def upper(p):
        x, t, z = shoe_local(p)
        w, top, xc = monotone(SHOE, min(max(t, 0.0), 1.0))
        bottom = sole_top(min(max(t, 0.0), 1.0)) - 0.004
        mid, half = (top + bottom) / 2, (top - bottom) / 2
        angle = math.atan2(abs(x - xc) / max(w, 1e-4), (z - mid) / half)
        return (min(max(t, 0.0), 1.0), SHOE_UPPER_V + (1 - SHOE_UPPER_V) * (1 - angle / math.pi) * 0.999,
                math.hypot(x - xc, z - mid))

    def sole(p):
        x, t, z = shoe_local(p)
        return (min(max(t, 0.0), 1.0), (SHOE_UPPER_V - 0.02) * min(max(z / SOLE_HEEL, 0.0), 1.0),
                abs(x))

    charts = {"upper": Chart(upper, False), "sole": Chart(sole, False)}
    return lambda obj, centroid, n: charts[obj["chart"]]


def write_obj(path, objects, chart_of, comment, marks=()):
    """One OBJ of the objects' triangles in the renderer's frame. Each triangle takes the chart
    chart_of(object, centroid, normal) gives; a vertex gets a copy per chart it is used in, and
    where u wraps from 1 to 0 a copy at u + 1 (the texture is clamped there, so it reads the
    last column). Texture coordinates carry two more numbers the renderer ignores: the bake key
    and the ambient occlusion (1 open)."""
    vertices, uvs, faces = [], [], []
    for obj in objects:
        bm = bmesh.new()
        bm.from_mesh(obj.data)
        bmesh.ops.triangulate(bm, faces=bm.faces)
        world = [obj.matrix_world @ v.co for v in bm.verts]
        ao = AO.get(obj.name)
        cache, uv_cache = {}, {}
        for f in bm.faces:
            ids = [v.index for v in f.verts]
            pts = [world[i] for i in ids]
            centroid = (pts[0] + pts[1] + pts[2]) / 3
            normal = (pts[1] - pts[0]).cross(pts[2] - pts[0])
            chart = chart_of(obj, centroid, normal)
            coords = []
            for i in ids:
                key = (i, id(chart))
                if key not in uv_cache:
                    uv_cache[key] = chart.uv(world[i])
                coords.append(uv_cache[key])
            us = [c[0] for c in coords]
            wrap = chart.wraps and max(us) - min(us) > 0.5
            out = []
            for i, c in zip(ids, coords):
                high = wrap and c[0] < 0.5
                key = (i, id(chart), high)
                if key not in cache:
                    cache[key] = len(vertices)
                    vertices.append(to_renderer(world[i]))
                    uvs.append((c[0] + (1.0 if high else 0.0), c[1], c[2], ao[i] if ao else 1.0))
                out.append(cache[key])
            faces.append(tuple(out))
        bm.free()
    with open(path, "w") as out:
        out.write(f"# {comment}, by scripts/meshes/blender/character.py.\n")
        out.write("# Renderer frame: the camera point at the origin, forward +z, up -y, metres.\n")
        out.write("# vt u v key ao: key orders surfaces sharing texels (outer larger), ao is the\n"
                  "# ambient occlusion (1 open); the renderer reads u and v only.\n")
        for mark in marks:
            name, centre, axis, normal, length, width = mark
            values = [*to_renderer(centre), *(-axis.x, -axis.z, -axis.y),
                      *(-normal.x, -normal.z, -normal.y), length, width]
            out.write(f"# mark {name} " + " ".join(f"{x:.6g}" for x in values) + "\n")
        out.writelines(f"v {x:.7g} {y:.7g} {z:.7g}\n" for x, y, z in vertices)
        out.writelines(f"vt {min(u, 1.0):.6g} {v:.6g} {k:.5g} {a:.3g}\n" for u, v, k, a in uvs)
        out.writelines(f"f {a + 1}/{a + 1} {b + 1}/{b + 1} {c + 1}/{c + 1}\n" for a, b, c in faces)
    return len(faces), os.path.getsize(path)


def hair_uv(p):
    """The azimuthal map of hair_texture: the angle beta from the back of the head (-z), radius
    0.5 at HAIR_REACH; gamma from up (-y) towards +x."""
    p = to_renderer(p)
    c = to_renderer(HEAD_CENTRE)
    d = Vector((p[0] - c[0], p[1] - c[1], p[2] - c[2]))
    key = d.length
    d.normalize()
    beta = math.acos(max(-1.0, min(1.0, -d.z)))
    gamma = math.atan2(d.x, -d.y)
    r = 0.5 * min(beta / HAIR_REACH, 1.0)
    return 0.5 - r * math.sin(gamma), 0.5 - r * math.cos(gamma), key


def eye_chart(centres):
    def uv(p):
        r = to_renderer(p)
        c = min(centres, key=lambda c: abs(c[0] - r[0]))
        d = Vector((r[0] - c[0], r[1] - c[1], r[2] - c[2])).normalized()
        return ((math.atan2(d.y, d.x) / (2 * math.pi)) % 1.0,
                math.acos(max(-1.0, min(1.0, d.z))) / math.pi, 1.0)
    return Chart(uv)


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
    camera = bpy.data.objects.new("camera", bpy.data.cameras.new("camera"))
    scene.collection.objects.link(camera)
    scene.camera = camera
    camera.data.type = "ORTHO"
    os.makedirs(directory, exist_ok=True)
    for name, (angle, height, scale) in {
        "front": (0, 0.9, 2.0), "side": (90, 0.9, 2.0), "back": (180, 0.9, 2.0),
        "three-quarter": (35, 0.9, 2.0), "face": (20, 1.62, 0.36), "head-back": (200, 1.64, 0.36),
        "head-front": (0, 1.62, 0.32), "head-side": (90, 1.62, 0.32),
        "hand": (60, 0.80, 0.32), "hand-front": (0, 0.80, 0.32), "torso": (25, 1.25, 0.7),
        "feet": (40, 0.08, 0.5),
    }.items():
        a = math.radians(angle)
        camera.location = (5 * math.sin(a), -5 * math.cos(a), height)
        camera.rotation_euler = (math.pi / 2, 0, a)
        if name.startswith("hand"):
            camera.location = (WRIST.x + 5 * math.sin(a), -5 * math.cos(a), height)
        camera.data.ortho_scale = scale
        scene.render.resolution_x, scene.render.resolution_y = (600, 900) if scale > 1 else (600, 600)
        scene.render.filepath = os.path.join(directory, f"{name}.png")
        bpy.ops.render.render(write_still=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    out = "resources/character"
    shots = None
    no_ao = "--no-ao" in argv
    for flag, value in zip(argv, argv[1:]):
        if flag == "--out":
            out = value
        if flag == "--snapshot":
            shots = value
    clear_scene()
    CENTRES[:] = seat_eyes()
    head_object = head()
    head_parts = [head_object, *lids(CENTRES), *ears()]
    arms = [arm(1), arm(-1)]
    parts = {
        "skin": [*head_parts, neck(), *arms],
        "hair": [hair()],
        "eyes": eyes(head_object, CENTRES),
        "shirt": [shirt()],
        "trousers": [trousers()],
        "shoes": shoes(),
    }
    if not no_ao:
        everything = [o for objects in parts.values() for o in objects]
        body = [o for name in ("skin", "shirt", "trousers", "shoes") for o in parts[name]
                if o not in head_parts]
        ambient_occlusion(body, everything)
    os.makedirs(out, exist_ok=True)
    head_chart_, arm_chart_ = head_chart(), arm_chart()
    hair_chart = Chart(hair_uv, False)
    eye_centres = [to_renderer(Vector(o["centre"])) for o in parts["eyes"]]
    eyes_chart = eye_chart(eye_centres)
    charts = {
        "skin": lambda obj, c, n: arm_chart_ if obj in arms else head_chart_,
        "hair": lambda obj, c, n: hair_chart,
        "eyes": lambda obj, c, n: eyes_chart,
        "shirt": shirt_charts(),
        "trousers": trouser_charts(),
        "shoes": shoe_charts(),
    }
    total = 0
    for material, objects in parts.items():
        count, size = write_obj(os.path.join(out, f"{material}.obj"), objects, charts[material],
                                f"The character's {material}",
                                MARKS if material == "skin" else ())
        total += count
        print(f"{material}: {count} triangles, {size / 1e6:.2f} MB")
    print(f"total {total} triangles; camera point {tuple(camera_point())} (Blender frame)")
    if shots:
        snapshot(shots, parts)


main()
