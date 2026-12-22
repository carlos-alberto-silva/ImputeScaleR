# Cut-out images of realistic trees (own procedural models) for the cover and hexagon options.
# blender -b --factory-startup -P sprites.py -- species <outdir>/x.png 800 1500 48
import sys, os, json
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "render_forest.py"), encoding="utf-8").read()
src = src.replace('"9c3a24", "b34d2c", "7f3020", "7b6a30"', '"7d2f2a", "93403a", "5f2a24", "5b6a34"').replace('"8a8a2e", "b3932e", "6f8332", "c4a23a"', '"6f7f33", "8f8f3a", "5f7a34", "a39a48"')
head, tail = src.split("info = {}")[0], src[src.index("r = sc.render; r.engine"):]
exec(head); tail = tail.replace("bpy.ops.render.render(write_still=True)", "None")
D = os.path.dirname(out); L = library(1.15); obj = []
def item(n, me, h, rot=None): obj.append((n, put(me, 0, 0, 0, 1, rz=.4, rot=rot), h))
for k, v in L.items():
    for i, m in enumerate(v[:3]): item(f"{k}_{i}", m.build(k, MATS), max(float(q[:, 2].max()) for q in m.v))
item("SNAG_0", snag(13).build("snag", MATS), 13.2)
for i in range(3): item(f"PALM_{i}", palmetto().build("palm", MATS), 1.5)
for i, c in enumerate((G("4b6b34", "5c7e3e"), G("6b7f3a", "7d9145"), G("3c5c36", "4a6d40"))): item(f"SHRUB_{i}", shrub(c).build("shrub", MATS), 1.4)
for i, c in enumerate((G("a4935a", "8f9150", "b8a567"), G("7f9148", "93a355"))): item(f"GRASS_{i}", grass(c).build("grass", MATS), .8)
light(-125, 48); exec(tail); sc.render.film_transparent = True; meta = {}
from bpy_extras.object_utils import world_to_camera_view
for o in (q for _, q, _ in obj): o.hide_render = True
part, parts = int(os.environ.get('PART', 0)), int(os.environ.get('PARTS', 1)); have = os.environ.get('SKIP', '').split(',')
for j, (n, o, h) in enumerate(obj):
    o.hide_render = False; small = h < 2; span = h * (1.10 if not small else 1.5); c = bpy.data.cameras.new(n); c.type = "ORTHO"; c.clip_end = 900; r.resolution_x, r.resolution_y = (700, 460) if small else (760, 1400); c.ortho_scale = max(span, span * r.resolution_x / r.resolution_y); k = bpy.data.objects.new(n, c); e = math.radians(12)
    t = Vector((0, 0, h * (.5 if not small else .42))); k.location = t + 200 * Vector((0, -math.cos(e), math.sin(e))); k.rotation_euler = (t - k.location).to_track_quat("-Z", "Y").to_euler(); sc.collection.objects.link(k); sc.camera = k; bpy.context.view_layer.update()
    a, b = (world_to_camera_view(sc, k, Vector((0, 0, z))) for z in (0, h)); meta[n] = [r.resolution_x, r.resolution_y, a.x * r.resolution_x, (1 - a.y) * r.resolution_y, (b.y - a.y) * r.resolution_y, h]
    if j % parts != part or n in have: o.hide_render = True; continue
    r.filepath = os.path.join(D, n + ".png"); bpy.ops.render.render(write_still=True); o.hide_render = True
json.dump(meta, open(os.path.join(D, "meta.json"), "w")); print("sprites", len(meta))
