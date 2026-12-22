# Procedural Florida forest, rendered with Blender Cycles at landscape and plot scale.
# blender -b --factory-startup -P render_forest.py -- <plot|landscape|species> <out.png> <width> <height> <samples>
import bpy, sys, json, math, numpy as np
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view
what, out, W, H, SPP = sys.argv[sys.argv.index("--") + 1:][:5]; W, H, SPP = int(W), int(H), int(SPP)
rng = np.random.default_rng(12)
bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene
unit = lambda v: v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-9)

class Mesh:
    def __init__(s): s.v, s.f, s.c, s.m, s.n = [], [], [], [], 0
    def add(s, v, f, c, m):
        v = np.asarray(v, float).reshape(-1, 3); f = np.asarray(f, int).reshape(-1, 3); c = np.broadcast_to(np.asarray(c, float), (len(v), 3))
        s.v.append(v); s.f.append(f + s.n); s.c.append(c); s.m.append(np.full(len(f), m)); s.n += len(v)
    def tube(s, p, r, col, k=6):
        p = np.asarray(p, float); r = np.asarray(r, float); d = unit(np.gradient(p, axis=0)); a = unit(np.cross(d, [0.31, 0.2, 0.93] if abs(d[0][2]) < .9 else [1, 0.1, 0])); b = np.cross(d, a)
        t = np.arange(k) / k * 2 * np.pi; ring = p[:, None] + r[:, None, None] * (np.cos(t)[None, :, None] * a[:, None] + np.sin(t)[None, :, None] * b[:, None]); n = len(p)
        i = np.arange(n - 1)[:, None] * k; j = np.arange(k)[None]; q = (j + 1) % k; f = np.concatenate([np.stack([i + j, i + q, i + k + q], -1).reshape(-1, 3), np.stack([i + j, i + k + q, i + k + j], -1).reshape(-1, 3)])
        s.add(ring, f, np.asarray(col) * np.repeat(rng.uniform(.75, 1.2, n * k)[:, None], 3, 1), 0)
    def needles(s, c, d, n, L, w, cols, spread=.9):
        c = np.repeat(np.asarray(c, float), n, 0); d = np.repeat(np.asarray(d, float), n, 0); N = len(c); u = unit(unit(d) * (1 - spread * .55) + unit(rng.normal(size=(N, 3))) * spread); L = L * rng.uniform(.7, 1.15, (N, 1)); e = unit(np.cross(u, rng.normal(size=(N, 3)))) * w
        tip = c + u * L; tip[:, 2] -= (L[:, 0] * .16); v = np.stack([c - e, c + e, tip], 1).reshape(-1, 3); k = np.asarray(cols)[rng.integers(len(cols), size=N)] * rng.uniform(.7, 1.3, (N, 1)); s.add(v, np.arange(3 * N), np.repeat(k, 3, 0), 1)
    def leaves(s, c, n, rad, size, cols, flat=.6):
        c = np.repeat(np.asarray(c, float), n, 0); N = len(c); p = c + rng.normal(size=(N, 3)) * rad * [1, 1, .7]; nrm = unit(rng.normal(size=(N, 3)) + [0, 0, flat]); a = unit(np.cross(nrm, rng.normal(size=(N, 3)))); b = np.cross(nrm, a); z = size * rng.uniform(.6, 1.2, (N, 1))
        v = np.stack([p - a * z, p + b * z * .55, p + a * z, p - b * z * .55], 1).reshape(-1, 3); i = np.arange(N)[:, None] * 4; f = np.concatenate([i + [0, 1, 2], i + [0, 2, 3]]); k = np.asarray(cols)[rng.integers(len(cols), size=N)] * rng.uniform(.65, 1.3, (N, 1)); s.add(v, f, np.repeat(k, 4, 0), 1)
    def build(s, name, mats):
        v, f, c, m = map(np.concatenate, (s.v, s.f, s.c, s.m)); me = bpy.data.meshes.new(name); me.vertices.add(len(v)); me.vertices.foreach_set("co", v.astype(np.float32).ravel()); me.loops.add(3 * len(f)); me.loops.foreach_set("vertex_index", f.astype(np.int32).ravel())
        me.polygons.add(len(f)); me.polygons.foreach_set("loop_start", np.arange(0, 3 * len(f), 3, dtype=np.int32)); a = me.color_attributes.new("Col", "FLOAT_COLOR", "POINT"); a.data.foreach_set("color", np.c_[np.clip(c, 0, 1), np.ones(len(c))].astype(np.float32).ravel())
        for q in mats: me.materials.append(q)
        me.polygons.foreach_set("material_index", m.astype(np.int32)); me.polygons.foreach_set("use_smooth", m == 0); me.update(calc_edges=True); return me

def material(name, leaf=False, noise=0, scale=8):
    m = bpy.data.materials.new(name); m.use_nodes = True; t = m.node_tree; t.nodes.clear(); o = t.nodes.new("ShaderNodeOutputMaterial"); a = t.nodes.new("ShaderNodeAttribute"); a.attribute_name = "Col"; hs = t.nodes.new("ShaderNodeHueSaturation"); t.links.new(a.outputs["Color"], hs.inputs["Color"])
    oi = t.nodes.new("ShaderNodeObjectInfo"); mr = t.nodes.new("ShaderNodeMapRange"); mr.inputs["To Min"].default_value = .72; mr.inputs["To Max"].default_value = 1.25; t.links.new(oi.outputs["Random"], mr.inputs["Value"])
    if noise:
        nz = t.nodes.new("ShaderNodeTexNoise"); nz.inputs["Scale"].default_value = scale; nz.inputs["Detail"].default_value = 8; tc = t.nodes.new("ShaderNodeTexCoord"); t.links.new(tc.outputs["Object"], nz.inputs["Vector"]); mr.inputs["To Min"].default_value = 1 - noise; mr.inputs["To Max"].default_value = 1 + noise; mr.inputs["From Min"].default_value = .3; mr.inputs["From Max"].default_value = .7; t.links.new(nz.outputs[0], mr.inputs["Value"])
    t.links.new(mr.outputs["Result"], hs.inputs["Value"]); d = t.nodes.new("ShaderNodeBsdfPrincipled"); d.inputs["Roughness"].default_value = .55 if leaf else .9; t.links.new(hs.outputs["Color"], d.inputs["Base Color"])
    if leaf:
        tr = t.nodes.new("ShaderNodeBsdfTranslucent"); t.links.new(hs.outputs["Color"], tr.inputs["Color"]); mx = t.nodes.new("ShaderNodeMixShader"); mx.inputs[0].default_value = .38; t.links.new(d.outputs[0], mx.inputs[1]); t.links.new(tr.outputs[0], mx.inputs[2]); t.links.new(mx.outputs[0], o.inputs["Surface"])
    else: t.links.new(d.outputs[0], o.inputs["Surface"])
    return m
BARK, LEAF = material("bark"), material("leaf", True); MATS = [BARK, LEAF]
G = lambda *h: [np.array([int(x[i:i + 2], 16) / 255 for i in (0, 2, 4)]) ** 2.2 for x in h]

def trunk(m, h, r, col, sway=.012, butt=1.25, top=.06, k=10):
    t = np.linspace(0, 1, 16); a, b = rng.uniform(0, 6.3, 2); p = np.c_[h * sway * np.sin(t * 3 + a) - h * sway * np.sin(a), h * sway * np.cos(t * 2.4 + b) - h * sway * np.cos(b), t * h]; rad = r * ((1 - t) ** .75 * (1 - top) + top) * (1 + (butt - 1) * np.exp(-t * h / 1.1)); m.tube(p, rad, col, k); return lambda q: np.array([np.interp(q, t, p[:, i]) for i in range(3)])
def pine(h, base, R, nL=.3, cols=None, nb=60, tw=8, tuft=44, up=(0, 50), nw=.013, bark="65503f", shape=.65, dead=6, r=None):
    m = Mesh(); col = G(bark)[0]; r = r or h * .0105; ax = trunk(m, h, r, col); C, D = [], []; phi = rng.uniform(0, 6)
    for i in range(nb):
        u = (i + rng.uniform(0, .9)) / nb; z = base + (1 - base) * u; phi += 2.4 + rng.normal(0, .35); L = R * ((1 - u) ** shape * min(1, .5 + u * 2.6) + .1) * rng.uniform(.65, 1.15); el = math.radians(up[0] + (up[1] - up[0]) * u + rng.normal(0, 9)); o = ax(z); s = np.linspace(0, 1, 6)
        d = np.array([math.cos(phi) * math.cos(el), math.sin(phi) * math.cos(el), math.sin(el)]); side = np.cross(d, [0, 0, 1]); side /= np.linalg.norm(side); p = o + s[:, None] * L * d; p[:, 2] += L * (-.10 * np.sin(s * 3.1) + .16 * s ** 2.5); m.tube(p, r * .27 * (1 - u * .55) * (1 - s * .8) + .006, col * .9, 5)
        for j in range(tw):
            f = .3 + .7 * (j + .5) / tw; q = np.array([np.interp(f, s, p[:, k]) for k in range(3)]); w = L * .36 * (1.15 - f) * rng.uniform(.6, 1.3) + .12; e = unit(d * .65 + side * (1 if j % 2 else -1) * rng.uniform(.5, 1) + [0, 0, rng.uniform(0, .45)]); tip = q + e * w; m.tube(np.array([q, tip]), [.012, .006], col * .8, 3); C += [tip, q + e * w * .55]; D += [e + [0, 0, .25], e]
        C.append(p[-1]); D.append(d + [0, 0, .3])
    C.append(ax(1)); D.append([0, 0, 1.])
    for _ in range(dead): z = rng.uniform(base * .5, base); a = rng.uniform(0, 6.3); o = ax(z); m.tube(np.array([o, o + [math.cos(a) * R * .3, math.sin(a) * R * .3, .1]]), [.02, .008], G("7d746b")[0], 3)
    m.needles(C, D, tuft, nL, nw, cols); return m
def hardwood(h, base, R, cols, bark, nc=46, nl=62, size=.13, form=1., lean=.0):
    m = Mesh(); col = G(bark)[0]; r = h * .0125; ax = trunk(m, h * .86, r, col, .02, 1.5, .12); C = []; ry = h * (1 - base) / 2; cz = h * base + ry
    for i in range(nc):
        th = i * 2.4 + rng.normal(0, .3); v = 1 - 2 * (i + .5) / nc; k = rng.uniform(.62, 1.) ; w = math.sqrt(max(0, 1 - v * v)) * (1 - .35 * max(v, 0) * form); c = np.array([math.cos(th) * w * R * k, math.sin(th) * w * R * k, cz + v * ry * k * .96]); zo = min(.97, max(base * .75, (c[2] - .55 * math.hypot(c[0], c[1])) / (h * .86))); o = ax(zo); mid = (o + c) / 2 + [0, 0, .12 * np.linalg.norm(c - o)] + rng.normal(0, .12, 3); t = np.linspace(0, 1, 6)[:, None]; p = (1 - t) ** 2 * o + 2 * t * (1 - t) * mid + t * t * c; m.tube(p, r * .36 * (1 - t[:, 0] * .85), col, 5)
        for _ in range(6): e = c + rng.normal(size=3) * [R * .19, R * .19, ry * .13]; m.tube(np.array([p[4], e]), [r * .1, .008], col, 3); C.append(e)
    m.leaves(C, nl, R * .085, size, cols); return m
def snag(h): m = Mesh(); c = G("8d8377")[0]; ax = trunk(m, h, h * .012, c, .01, 1.3, .3); [m.tube(np.array([ax(z), ax(z) + [math.cos(a) * l, math.sin(a) * l, l * .25]]), [.045, .012], c, 4) for z, a, l in zip(rng.uniform(.4, .95, 16), rng.uniform(0, 6.3, 16), rng.uniform(.4, 1.7, 16))]; return m
def palmetto():
    m = Mesh()
    for i in range(11):
        a = i * 2.4 + rng.normal(0, .2); el = rng.uniform(.35, 1.25); d = np.array([math.cos(a) * math.cos(el), math.sin(a) * math.cos(el), math.sin(el)]); L = rng.uniform(.5, .95); c = d * L; m.tube(np.array([[0, 0, 0], c]), [.012, .008], G("5d7034")[0], 3); s = unit(np.cross(d, [0, 0, 1.])); u = np.cross(s, d)
        for t in np.linspace(-1.25, 1.25, 17): b = d * math.cos(t) + s * math.sin(t); e = np.cross(b, u) * .02; q = c + b * rng.uniform(.42, .55) - [0, 0, .06 * abs(t)]; m.add([c - e * .3, c + b * .25 + e, q, c + b * .25 - e], [[0, 1, 2], [0, 2, 3]], G("5f7f3c", "708f48", "4e6e33")[rng.integers(3)] * rng.uniform(.75, 1.25), 1)
    return m
def shrub(cols, h=.9): m = Mesh(); C = rng.normal(size=(34, 3)) * [h * .42, h * .42, h * .25] + [0, 0, h * .55]; [m.tube(np.array([[0, 0, 0], c]), [.012, .004], G("5a4636")[0], 3) for c in C]; m.leaves(C, 34, h * .12, .045, cols); return m
def grass(cols, h=.6): m = Mesh(); m.needles(np.c_[rng.normal(size=(70, 2)) * .13, np.zeros(70)], np.tile([0, 0, 1.], (70, 1)), 3, h, .007, cols, .42); return m
P1, P2, P3 = G("3f5f2c", "4c6f33", "35522a", "5b7d3b"), G("33553a", "3f6645", "2b4932", "4a7350"), G("55762f", "668a3a", "476628", "7a9b48")
def library(q=1., fat=1.):  # q lowers foliage counts for distant trees
    n = lambda x: max(3, int(x * q)); w = fat / math.sqrt(max(q, .05)); L = {}
    L["PITA"] = [pine(h, b, R, .24, P1, n(62), 8, n(46), (-6, 48), .012 * w) for h, b, R in ((23, .5, 3.5), (20, .44, 3.2), (25, .56, 3.8))]
    L["PIEL"] = [pine(h, b, R, .29, P2, n(50), 7, n(48), (8, 58), .013 * w, "70543f", .5) for h, b, R in ((24, .62, 3.1), (21, .58, 2.9))]
    L["PIPA2"] = [pine(h, b, R, .42, P3, n(30), 5, n(74), (10, 55), .014 * w, "74604c", .42, 4) for h, b, R in ((22, .58, 3.3), (25, .62, 3.6))]
    L["TAAS"] = [pine(h, b, R, .16, G("6f8f45", "7f9f52", "5f7f3b"), n(80), 8, n(40), (4, 38), .015 * w, "8b8076", .8, 4, h * .012) for h, b, R in ((19, .38, 1.9), (22, .42, 2.1))]
    L["QUNI"] = [hardwood(h, b, R, G("49692c", "577a35", "3d5a26"), "5e5349", n(48), n(66), .12 * w) for h, b, R in ((17, .34, 4.2), (14, .3, 3.7))]
    L["LIST2"] = [hardwood(18, .32, 3.3, G("8a8a2e", "b3932e", "6f8332", "c4a23a"), "6c6055", n(46), n(60), .12 * w, 1.9)]
    L["ACRU"] = [hardwood(14, .34, 3.0, G("9c3a24", "b34d2c", "7f3020", "7b6a30"), "8b8177", n(42), n(62), .11 * w)]
    L["NYBI"] = [hardwood(17, .42, 2.6, G("3d6236", "4a7340", "335530"), "6d6359", n(40), n(60), .11 * w)]
    return L
def put(me, x, y, z=0., s=1., rz=None, rot=None, col=None):
    o = bpy.data.objects.new(me.name, me); o.location = (x, y, z); o.scale = (s, s, s * rng.uniform(.94, 1.06)); o.rotation_euler = rot or (rng.normal(0, .018), rng.normal(0, .018), rng.uniform(0, 6.3) if rz is None else rz); sc.collection.objects.link(o); return o
def surface(f, col, x0, x1, n, depth, mat, side="4a382b"):  # height field with soil sides
    g = np.linspace(x0, x1, n); X, Y = np.meshgrid(g, g, indexing="ij"); Z = f(X, Y); m = Mesh(); i = (np.arange(n - 1)[:, None] * n + np.arange(n - 1)).ravel(); m.add(np.stack([X, Y, Z], -1), np.concatenate([np.c_[i, i + n, i + n + 1], np.c_[i, i + n + 1, i + 1]]), col(X, Y).reshape(-1, 3), 0); sd = G(side)[0]
    for a, b, h in ((g, np.full(n, x0), Z[:, 0]), (np.full(n, x1), g, Z[-1]), (g[::-1], np.full(n, x1), Z[::-1, -1]), (np.full(n, x0), g[::-1], Z[0, ::-1])): k = np.arange(n - 1) * 2; v = np.stack([np.c_[a, b, h], np.c_[a, b, np.full(n, -depth)]], 1).reshape(-1, 3); m.add(v, np.concatenate([np.c_[k, k + 1, k + 3], np.c_[k, k + 3, k + 2]]), np.tile(np.stack([sd, sd * .35]), (n, 1)), 0)
    o = bpy.data.objects.new("ground", m.build("ground", [mat])); sc.collection.objects.link(o); [setattr(p, "use_smooth", False) for p in ()]
def emissive(name, rgb, e): m = bpy.data.materials.new(name); m.use_nodes = True; t = m.node_tree; t.nodes.clear(); o = t.nodes.new("ShaderNodeOutputMaterial"); q = t.nodes.new("ShaderNodeEmission"); q.inputs["Color"].default_value = (*rgb, 1); q.inputs["Strength"].default_value = e; t.links.new(q.outputs[0], o.inputs[0]); return m
def ribbon(p, w, mat, lift):  # draped line
    p = np.asarray(p, float); d = unit(np.gradient(p[:, :2], axis=0)); s = np.c_[-d[:, 1], d[:, 0]] * w / 2; v = np.stack([np.c_[p[:, :2] + s, p[:, 2] + lift], np.c_[p[:, :2] - s, p[:, 2] + lift]], 1).reshape(-1, 3); k = np.arange(len(p) - 1) * 2; m = Mesh(); m.add(v, np.concatenate([np.c_[k, k + 1, k + 3], np.c_[k, k + 3, k + 2]]), [1, 1, 1], 0); o = bpy.data.objects.new("line", m.build("line", [mat])); o.visible_shadow = False; sc.collection.objects.link(o)
def camera(target, dist, el, az, size, shift=0):
    c = bpy.data.cameras.new("c"); c.type = "PERSP"; c.lens = 85; c.clip_end = 5000; o = bpy.data.objects.new("c", c); a, e = math.radians(az), math.radians(el); o.location = Vector(target) + dist * Vector((math.cos(a) * math.cos(e), math.sin(a) * math.cos(e), math.sin(e))); o.rotation_euler = (Vector(target) - o.location).to_track_quat("-Z", "Y").to_euler(); c.angle = 2 * math.atan(size / 2 / dist); sc.collection.objects.link(o); sc.camera = o; return o
def light(az, el, strength=4.2):
    l = bpy.data.lights.new("sun", "SUN"); l.energy = strength; l.angle = math.radians(1.2); l.color = (1, .93, .8); o = bpy.data.objects.new("sun", l); a, e = math.radians(az), math.radians(el); o.rotation_euler = Vector((-math.cos(a) * math.cos(e), -math.sin(a) * math.cos(e), -math.sin(e))).to_track_quat("-Z", "Y").to_euler(); sc.collection.objects.link(o); w = bpy.data.worlds.new("w"); sc.world = w; w.use_nodes = True; b = w.node_tree.nodes.get("Background") or w.node_tree.nodes.new("ShaderNodeBackground"); b.inputs[0].default_value = (.62, .76, 1, 1); b.inputs[1].default_value = .75
def smooth(X, Y, s, k=0): return (np.sin(X / s + 1.3 + k) * np.cos(Y / s * .9 + .4 + k) + .5 * np.sin(X / s * 2.1 + Y / s * 1.7 + 2 * k)) / 1.5
info = {}
if what == "species":
    L = library(1); x = 0
    for k, v in L.items(): put(v[0].build(k, MATS), x, 0, s=1); x += 8.5
    surface(lambda X, Y: 0 * X, lambda X, Y: np.stack([0 * X + .1, 0 * X + .1, 0 * X + .06], -1), -8, 72, 4, 1, material("g", noise=.3)); light(-60, 45); camera((30, 0, 11), 160, 8, -90, 76)
if what == "plot":
    L = {k: [m.build(k, MATS) for m in v] for k, v in library(1).items()}; f = lambda X, Y: .22 * smooth(X, Y, 5) + .05 * smooth(X, Y, 1.1, 2)
    def col(X, Y): t = np.clip(.5 + .55 * smooth(X, Y, 3.2, 1) + rng.normal(0, .16, X.shape), 0, 1)[..., None]; a, b = G("8a6f4d", "76804a"); return a * (1 - t) + b * t
    surface(f, col, -15, 15, 160, 1.5, material("floor", noise=.35, scale=3)); acc = emissive("acc", (.98, .72, .06), 1.1)
    for a, b in (((-15, -15), (15, -15)), ((15, -15), (15, 15)), ((15, 15), (-15, 15)), ((-15, 15), (-15, -15))): t = np.linspace(0, 1, 60); x = a[0] + (b[0] - a[0]) * t; y = a[1] + (b[1] - a[1]) * t; ribbon(np.c_[x, y, f(x, y)], .3, acc, .06)
    pts = []; tries = 0; cast = ["PIEL", "PITA", "PIPA2", "PITA", "QUNI", "PIEL", "LIST2", "PIPA2", "NYBI", "PITA", "ACRU", "TAAS", "PIEL", "QUNI", "PIPA2"]
    while len(pts) < 24 and tries < 9000:
        tries += 1; p = rng.uniform(-13, 13, 2)
        if all(np.hypot(*(p - q)) > 4.1 for q in pts): pts.append(p)
    pts = sorted(pts, key=lambda p: -(p[0] - p[1]))  # broadleaves toward the camera side stay visible
    for i, p in enumerate(pts): k = cast[i % len(cast)]; v = L[k]; put(v[rng.integers(len(v))], *p, f(*p) - .05, rng.uniform(.72, 1.0))
    young = L["PITA"][1]
    for p in rng.uniform(-14, 14, (9, 2)): put(young, *p, f(*p) - .02, rng.uniform(.12, .26))
    put(snag(13).build("snag", MATS), 9.5, -4.5, f(9.5, -4.5)); lg = pine(17, .5, 2.2, .24, G("7a5a35", "8a6a3e", "5f5a30"), 26, 6, 26).build("log", MATS); put(lg, 11.5, -12.0, .28, .8, rot=(0, math.radians(-88.5), math.radians(8)))
    U = [palmetto().build("palm", MATS) for _ in range(3)], [shrub(c).build("shrub", MATS) for c in (G("4b6b34", "5c7e3e"), G("6b7f3a", "7d9145"), G("3c5c36", "4a6d40"))], [grass(c).build("grass", MATS) for c in (G("a4935a", "8f9150", "b8a567"), G("7f9148", "93a355"))]
    for g, n, lo, hi in ((0, 95, .7, 1.35), (1, 120, .5, 1.25), (2, 900, .5, 1.2)):
        for p in rng.uniform(-14.7, 14.7, (n, 2)): put(U[g][rng.integers(len(U[g]))], *p, f(*p), rng.uniform(lo, hi))
    light(-100, 42); cam = camera((0, 0, 8.6), 150, 19, -45, 46); C = [(-15, -15, 0), (15, -15, 0), (15, 15, 0), (-15, 15, 0)]
if what == "landscape":
    L = {k: [m.build(k, MATS) for m in v] for k, v in library(.4, 2.6).items()}; A, N = 210, 14; f = lambda X, Y: 9 * smooth(X, Y, 95) + 2.5 * smooth(X, Y, 38, 2); stream = lambda X, Y: np.abs(Y - 40 * np.sin(X / 75) + X * .35 + 20); patch = lambda X, Y: smooth(X, Y, 48, 3) + .25 * smooth(X, Y, 17, 1)
    def kind(X, Y): p = patch(X, Y); return np.where(stream(X, Y) < 5, 0, np.where(stream(X, Y) < 34, 1, np.where(p > .42, 2, np.where(p > -.12, 3, np.where(p > -.52, 4, 5)))))
    pal = np.array(G("3e6470", "3f5230", "6f7040", "4d5a32", "566336", "93935a"))
    def col(X, Y): return pal[kind(X, Y)] * rng.uniform(.85, 1.15, X.shape)[..., None]
    surface(lambda X, Y: f(X, Y) - 2.2 * np.exp(-(stream(X, Y) / 9) ** 2), col, -A, A, 420, 26, material("land", noise=.22, scale=.12)); ln = emissive("grid", (.95, .97, 1), .85); acc = emissive("acc", (.98, .72, .06), 1.6); t = np.linspace(-A, A, 300); ST = 2 * A / N
    for k in range(N + 1): c = -A + k * ST; ribbon(np.c_[t, 0 * t + c, f(t, 0 * t + c)], .75, ln, .7); ribbon(np.c_[0 * t + c, t, f(0 * t + c, t)], .75, ln, .7)
    ci, cj = max(((i, j) for i in range(8, 13) for j in range(2, 8)), key=lambda c: float((kind(*np.meshgrid(-A + (c[0] + np.linspace(.05, .95, 8)) * ST, -A + (c[1] + np.linspace(.05, .95, 8)) * ST)) == 3).mean())); x0, y0 = -A + ci * ST, -A + cj * ST; mix = {1: ["TAAS", "TAAS", "NYBI", "NYBI", "LIST2", "PIEL"], 2: ["PIPA2"], 3: ["PIEL", "PITA", "PITA", "QUNI", "PIEL", "ACRU", "LIST2"], 4: ["PITA"], 5: ["PIPA2"]}; cnt = 0
    for i in np.arange(-A + 3, A - 2, 5.0):
        for j in np.arange(-A + 3, A - 2, 5.0):
            k = int(kind(np.array(i), np.array(j))); 
            if k == 0 or rng.random() > {1: .92, 2: .5, 3: .95, 4: .97, 5: .07}[k]: continue
            jit = .5 if k == 4 else 2.7; x, y = np.clip([i + rng.uniform(-jit, jit), j + rng.uniform(-jit, jit)], -A + 1, A - 1); v = L[mix[k][rng.integers(len(mix[k]))]]; put(v[rng.integers(len(v))], x, y, f(x, y) - .2, rng.uniform(.62, .7) if k == 4 else rng.uniform(.85, 1.3)); cnt += 1
    s = np.linspace(0, ST, 30); o = np.zeros(30); print("trees", cnt)
    for x, y in ((x0 + s, y0 + o), (x0 + o + ST, y0 + s), (x0 + s, y0 + o + ST), (x0 + o, y0 + s)): ribbon(np.c_[x, y, f(x, y)], 2.6, acc, 24.5)
    light(-100, 42); cam = camera((0, 0, 2), 1900, 27, -45, 640); C = [(x, y, float(f(x, y)) + 24.5) for x, y in ((x0, y0), (x0 + ST, y0), (x0 + ST, y0 + ST), (x0, y0 + ST))]
if what != "species":
    sc.render.resolution_x, sc.render.resolution_y = W, H; bpy.context.view_layer.update(); info["corners"] = [[(q := world_to_camera_view(sc, cam, Vector(c))).x * W, (1 - q.y) * H] for c in C]; json.dump(info, open(out.replace(".png", ".json"), "w"))
r = sc.render; r.engine = "CYCLES"; r.resolution_x, r.resolution_y, r.resolution_percentage = W, H, 100; r.film_transparent = True; r.image_settings.file_format = "PNG"; r.image_settings.color_mode = "RGBA"; r.filepath = out; cy = sc.cycles; cy.samples = SPP; cy.use_denoising = True; cy.max_bounces = 6; cy.transparent_max_bounces = 4; dev = "CPU"
try:
    p = bpy.context.preferences.addons["cycles"].preferences
    for t in ("OPTIX", "CUDA", "HIP", "ONEAPI"):
        try: p.compute_device_type = t; p.get_devices()
        except Exception: continue
        g = [d for d in p.devices if d.type == t]
        if g: [setattr(d, "use", d.type == t) for d in p.devices]; cy.device = "GPU"; dev = t + " " + g[0].name; break
except Exception as e: print("gpu check:", e)
try: sc.view_settings.view_transform = "AgX"; sc.view_settings.look = "AgX - Medium High Contrast"
except Exception as e: print("look:", e)
sc.view_settings.exposure = .55; print("device", dev, "objects", len(sc.objects)); bpy.ops.render.render(write_still=True); print("rendered", out)
