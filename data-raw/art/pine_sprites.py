# Cut-outs of "Pine Tree" by evolveduk (CC BY 4.0, sketchfab.com/3d-models/pine-tree-d45218a3fab349e5b1de040f29e7b6f9).
# Changes: rendered as images from several angles.
# blender -b --factory-startup -P pine_sprites.py -- <pine_tree.glb> <outdir> <angle index> <samples>
import bpy, sys, math, json, os
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view
glb, out, k, spp = sys.argv[sys.argv.index("--") + 1:]; k = int(k)
for o in list(bpy.data.objects): bpy.data.objects.remove(o)
bpy.ops.import_scene.gltf(filepath=glb); bpy.context.view_layer.update()
sc = bpy.context.scene; me = [o for o in sc.objects if o.type == "MESH"]
P = [o.matrix_world @ v.co for o in me for v in o.data.vertices]
lo = Vector([min(p[i] for p in P) for i in range(3)]); hi = Vector([max(p[i] for p in P) for i in range(3)])
low = [p for p in P if p.z < lo.z + .03 * (hi.z - lo.z)]; base = Vector((sum(p.x for p in low) / len(low), sum(p.y for p in low) / len(low), lo.z)); H = hi.z - lo.z
print("SIZE", [round(v, 2) for v in hi - lo], "verts", len(P)); [print("MAT", m.name, [n.type for n in m.node_tree.nodes]) for m in bpy.data.materials if m.use_nodes]
root = bpy.data.objects.new("root", None); sc.collection.objects.link(root); root.rotation_euler = (0, 0, math.radians(90 * k + 20))
for o in [o for o in sc.objects if o.parent is None and o != root]:
    w = o.matrix_world.copy(); o.parent = root; w.translation = w.translation - base; o.matrix_world = root.matrix_world.inverted() @ w if False else w
bpy.context.view_layer.update()
s = bpy.data.lights.new("sun", "SUN"); s.energy = 4.2; s.angle = .03; q = bpy.data.objects.new("sun", s); q.rotation_euler = (math.radians(45), 0, math.radians(-40)); sc.collection.objects.link(q)
w = bpy.data.worlds.new("w"); sc.world = w; w.use_nodes = True; w.node_tree.nodes["Background"].inputs[0].default_value = (.75, .85, 1, 1); w.node_tree.nodes["Background"].inputs[1].default_value = .9
r = sc.render; r.engine = "CYCLES"; sc.cycles.samples = int(spp); sc.cycles.use_denoising = True; sc.cycles.transparent_max_bounces = 48; r.film_transparent = True; r.resolution_x, r.resolution_y = 900, 1400; sc.view_settings.view_transform = "Standard"
c = bpy.data.cameras.new("c"); c.type = "ORTHO"; c.ortho_scale = H * 1.1; c.clip_end = 100 * H; o = bpy.data.objects.new("c", c); e = math.radians(12); t = Vector((0, 0, H * .48)); o.location = t + 10 * H * Vector((0, -math.cos(e), math.sin(e))); o.rotation_euler = (t - o.location).to_track_quat("-Z", "Y").to_euler(); sc.collection.objects.link(o); sc.camera = o; bpy.context.view_layer.update()
a, b = (world_to_camera_view(sc, o, Vector((0, 0, z))) for z in (0, H))
json.dump([900, 1400, a.x * 900, (1 - a.y) * 1400, (b.y - a.y) * 1400, H], open(os.path.join(out, f"EVO_{k}.json"), "w"))
r.filepath = os.path.join(out, f"EVO_{k}.png"); bpy.ops.render.render(write_still=True)
