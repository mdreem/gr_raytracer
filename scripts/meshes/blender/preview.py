"""Textured workbench previews of the exported character, for checking model and textures by eye.

  /Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup \
      -P scripts/meshes/blender/preview.py -- resources OUT_DIR

Imports resources/character/*.obj and *.png (whose v runs down the image, as the renderer reads
it), turns the renderer's frame (up -y, forward +z) back into Blender's and renders front and
back, the head from the front, back and side, and the feet, to OUT_DIR. docs/character-model.png
is a sheet of these.
"""
import bpy, math, os, sys
from mathutils import Vector
argv = sys.argv[sys.argv.index("--") + 1:]
root, out = argv[0], argv[1]
for o in list(bpy.data.objects):
    bpy.data.objects.remove(o, do_unlink=True)
parts = ["hair", "skin", "eyes", "shirt", "trousers", "shoes"]
for name in parts:
    bpy.ops.wm.obj_import(filepath=os.path.join(root, "character", f"{name}.obj"), forward_axis="Y", up_axis="Z")
    obj = bpy.context.selected_objects[0]
    me = obj.data
    for loop in me.uv_layers.active.data:
        loop.uv[1] = 1.0 - loop.uv[1]
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    tex = mat.node_tree.nodes.new("ShaderNodeTexImage")
    tex.image = bpy.data.images.load(os.path.abspath(os.path.join(root, "character", f"{name}.png")))
    tex.interpolation = "Linear"
    bsdf = mat.node_tree.nodes["Principled BSDF"]
    mat.node_tree.links.new(tex.outputs["Color"], bsdf.inputs["Base Color"])
    me.materials.clear(); me.materials.append(mat)
    # Renderer frame (x right, y down, z forward) to Blender (Z up, facing -Y): X=-x, Y=-z, Z=-y.
    obj.rotation_euler = (0, 0, 0)
    for v in me.vertices:
        x, y, z = v.co
        v.co = Vector((-x, -z, -y))
scene = bpy.context.scene
scene.render.engine = "BLENDER_WORKBENCH"
scene.display.shading.color_type = "TEXTURE"
scene.display.shading.light = "STUDIO"
cam = bpy.data.objects.new("cam", bpy.data.cameras.new("cam"))
scene.collection.objects.link(cam); scene.camera = cam
cam.data.type = "ORTHO"
os.makedirs(out, exist_ok=True)
# Head centre in Blender coordinates of the imported frame (camera point at the origin).
head = Vector((0, 0.128, -0.002))
for name, (angle, centre, scale, res) in {
    "front": (0, Vector((0, 0.128, -0.88)), 2.0, (500, 900)),
    "back": (180, Vector((0, 0.128, -0.88)), 2.0, (500, 900)),
    "face": (0, head, 0.3, (700, 700)), "head-back": (180, head, 0.3, (700, 700)),
    "head-side": (90, head, 0.3, (700, 700)), "feet": (60, Vector((0, 0.1, -1.55)), 0.5, (700, 500)),
}.items():
    a = math.radians(angle)
    cam.location = centre + Vector((5 * math.sin(a), -5 * math.cos(a), 0))
    cam.rotation_euler = (math.pi / 2, 0, a)
    cam.data.ortho_scale = scale
    scene.render.resolution_x, scene.render.resolution_y = res
    scene.render.filepath = os.path.join(out, f"{name}.png")
    bpy.ops.render.render(write_still=True)
