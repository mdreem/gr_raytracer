"""Model the self-portrait character in Blender and export one OBJ per material.

Run headless:
  /Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup \\
      -P scripts/meshes/blender/character.py -- [--out resources/character] [--snapshot DIR]

A stylised human, 1.75 m and 7.3 heads tall, arms hanging relaxed, in short sleeves:
  - body parts and clothes are skin-modifier skeletons (a vertex per joint with a radius),
    smoothed by subdivision: neck, forearms and hands (skin), shirt (torso and sleeves),
    trousers, shoes; only what is visible is modelled, the clothes are the surface;
  - the head is a subdivided ellipsoid shaped in place: skull, narrower jaw and chin, brow
    ridge, eye sockets, nose, cheeks; ears are flattened ellipsoids, the eyes spheres in the
    sockets;
  - the hair is a closed cap over the scalp, fuller on the crown and the back.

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
HEAD_AXES = Vector((0.076, 0.098, 0.118))
EYE_HEIGHT = 1.633
EYE_SPACING = 0.032  # from the midline
EYE_RADIUS = 0.0155
NOSE_TIP = Vector((0.0, -0.118, 1.600))
CAMERA_MARGIN = 0.01  # in front of the nose tip
HAIR_REACH = math.radians(140)  # from the back of the head to the forehead hairline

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


def head_surface(direction):
    """The point of the head's surface in the unit direction `direction` from the head's centre
    (figure facing -Y): an ellipsoidal skull with a narrower jaw, then the face."""
    d = Vector(direction).normalized()
    p = Vector((d.x * HEAD_AXES.x, d.y * HEAD_AXES.y, d.z * HEAD_AXES.z))
    # Jaw and chin: narrower and pulled forward below the cheekbones.
    below = max(0.0, -d.z - 0.15)
    p.x *= 1.0 - 0.45 * below ** 1.3
    p.y *= 1.0 - 0.18 * below * (1.0 if d.y > 0 else 0.4)
    # Flatter face, fuller back of the skull.
    if d.y < 0:
        p.y *= 0.93
    else:
        p.y *= 1.0 + 0.06 * max(0.0, d.z + 0.2)
    world = HEAD_CENTRE + p
    front = max(0.0, -d.y)
    out = Vector((0.0, -1.0, 0.0))
    offset = 0.0
    # Brow ridge above the eyes.
    offset += front * bump(world, (0.0, 0.0, EYE_HEIGHT + 0.022), (0.05, 1.0, 0.012), 0.007)
    # Eye sockets.
    for side in (-1, 1):
        offset -= front * bump(
            world, (side * EYE_SPACING, 0.0, EYE_HEIGHT), (0.025, 1.0, 0.014), 0.018
        )
    # Nose: a ridge from the brow down to the tip.
    nose = bump(world, (0.0, 0.0, HEAD_CENTRE.z - 0.014), (0.014, 1.0, 0.03), 0.018)
    nose += bump(world, (0.0, 0.0, NOSE_TIP.z), (0.014, 1.0, 0.012), 0.012)
    offset += front ** 4 * nose
    # Cheekbones and chin.
    for side in (-1, 1):
        offset += front * bump(world, (side * 0.048, 0.0, HEAD_CENTRE.z - 0.034), (0.02, 1.0, 0.018), 0.004)
    offset += front * bump(world, (0.0, 0.0, HEAD_CENTRE.z - 0.104), (0.022, 1.0, 0.014), 0.008)
    # Lips, a slight swelling above the chin.
    offset += front ** 2 * bump(world, (0.0, 0.0, HEAD_CENTRE.z - 0.067), (0.022, 1.0, 0.006), 0.004)
    return world + offset * out


def head():
    bm = bmesh.new()
    bmesh.ops.create_uvsphere(bm, u_segments=48, v_segments=32, radius=1.0)
    for v in bm.verts:
        v.co = head_surface(v.co)
    return bmesh_object("head", bm, levels=1)


def ears():
    parts = []
    for side in (-1, 1):
        rotation = Matrix.Rotation(side * math.radians(18), 4, "Z")
        parts.append(
            ellipsoid(
                f"ear{side}",
                Vector((side * (HEAD_AXES.x - 0.004), 0.012, HEAD_CENTRE.z - 0.010)),
                (0.011, 0.024, 0.032),
                rotation=rotation,
                levels=1,
            )
        )
    return parts


def eyes(head_object):
    """The fronts of the eyeballs, set deep in their sockets: spherical caps around the eye's
    axis, closed behind by a flat disk inside the skull. A ray that comes back to the camera
    point from behind, as on the 3-sphere, must not meet an eye before the head: so each cap is
    as wide as it can be (up to 50 degrees from the axis) while every point of it is hidden from
    behind by the head, as seen from the camera point."""
    from mathutils.bvhtree import BVHTree

    depsgraph = bpy.context.evaluated_depsgraph_get()
    tree = BVHTree.FromObject(head_object, depsgraph)
    camera = camera_point()

    def hidden_from_behind(point):
        d = (point - camera).normalized()
        start = point + 0.5 * d
        hit = tree.ray_cast(start, -d, 0.5)
        return hit[0] is not None and (hit[0] - start).length < 0.5 - 1e-5

    def cap(centre, degrees):
        bm = bmesh.new()
        bmesh.ops.create_uvsphere(bm, u_segments=32, v_segments=24, radius=EYE_RADIUS)
        cut = math.cos(math.radians(degrees)) * EYE_RADIUS
        bmesh.ops.delete(bm, geom=[v for v in bm.verts if -v.co.y < cut - 1e-9], context="VERTS")
        bmesh.ops.holes_fill(bm, edges=bm.edges, sides=0)
        bmesh.ops.translate(bm, vec=centre, verts=bm.verts)
        return bm

    parts = []
    for side in (-1, 1):
        # The shallowest seat at which a cap of at least 30 degrees is hidden from behind, and
        # the widest such cap there.
        found = None
        for depth in (1.4, 1.6, 1.8, 2.0, 2.2, 2.4):
            centre = Vector((side * EYE_SPACING, 0.0, EYE_HEIGHT))
            surface = head_surface(centre - HEAD_CENTRE + Vector((0.0, -1.0, 0.0)) * 0.5)
            centre.y = surface.y + EYE_RADIUS * depth
            for degrees in range(50, 29, -2):
                bm = cap(centre, degrees)
                if all(hidden_from_behind(v.co) for v in bm.verts):
                    found = (bm, centre, depth, degrees)
                    break
                bm.free()
            if found:
                break
        bm, centre, depth, degrees = found
        eye = bmesh_object(f"eye{side}", bm)
        eye["centre"] = tuple(centre)
        print(f"eye {side}: centre {depth} radii behind the socket, cap of {degrees} degrees")
        parts.append(eye)
    return parts


# How far from the back of the head the hair reaches (degrees) against gamma (degrees from up,
# either side): to the forehead on top, behind and above the ears at the sides, to the nape.
HAIRLINE = [(0, 138), (40, 128), (70, 108), (88, 84), (105, 72), (135, 64), (180, 61)]


def hairline(gamma):
    """How far from the back of the head the hair reaches in the direction gamma (from up
    towards the figure's right), interpolating HAIRLINE."""
    g = math.degrees(abs(math.atan2(math.sin(gamma), math.cos(gamma))))
    for (g0, b0), (g1, b1) in zip(HAIRLINE, HAIRLINE[1:]):
        if g <= g1:
            t = (g - g0) / (g1 - g0)
            t = t * t * (3 - 2 * t)
            # A slightly irregular line, not a drawn curve.
            wobble = 1.2 * math.sin(7 * gamma) + 0.8 * math.sin(11 * gamma + 1.0)
            return math.radians(b0 + t * (b1 - b0) + wobble)
    return math.radians(HAIRLINE[-1][1])


def hair_direction(beta, gamma):
    """The unit direction at the angle beta from the back of the head (+Y in Blender, the
    figure facing -Y) and gamma from up (+Z) towards the figure's right (-X)."""
    return Vector((-math.sin(beta) * math.sin(gamma), math.cos(beta),
                   math.sin(beta) * math.cos(gamma)))


def hair(rings=32, segments=96):
    """A closed cap over the scalp on a grid of rings around the back of the head out to the
    hairline: an outer surface lifted off the skull, fuller on the crown and the back, an inner
    one just under it, and a band joining them along the hairline."""
    def surface(beta, gamma, lift):
        d = hair_direction(beta, gamma)
        skull = HEAD_CENTRE + Vector((d.x * HEAD_AXES.x, d.y * HEAD_AXES.y * 1.04,
                                      d.z * HEAD_AXES.z))
        # Thinner towards the hairline.
        edge = beta / hairline(gamma)
        fullness = 0.004 + 0.012 * max(0.0, d.z) + 0.006 * max(0.0, d.y)
        return skull + d * lift * (fullness * (1 - 0.7 * edge ** 4) + 0.001)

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
    joints = [(0.0, 0.012, 1.42), (0.0, 0.012, 1.50), (0.0, 0.008, 1.56)]
    return skin_object("neck", joints, [(0, 1), (1, 2)], [0.062, 0.057, 0.052])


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
    }.items():
        a = math.radians(angle)
        camera.location = (5 * math.sin(a), -5 * math.cos(a), height)
        camera.rotation_euler = (math.pi / 2, 0, a)
        camera.data.ortho_scale = scale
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
    parts = {
        "skin": [head_object := head(), *ears(), neck(), arms()],
        "hair": [hair()],
        "eyes": eyes(head_object),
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
