# Converts "Pine Tree" by evolveduk (CC BY 4.0) from GLB to the plain OBJ used by the examples.
# The viewer draws flat colors, so the transparent parts of the needle cards are cut away as geometry.
# python -I pine_model.py pine_tree.glb pine_evolveduk.obj.txt [subdivisions]
import sys, io, json, struct, numpy as np
from PIL import Image
b = open(sys.argv[1], "rb").read(); N = int(sys.argv[3]) if len(sys.argv) > 3 else 5
n = struct.unpack("<I", b[12:16])[0]; g = json.loads(b[20:20 + n]); B = b[28 + n:]
def acc(i):
    a = g["accessors"][i]; v = g["bufferViews"][a["bufferView"]]; k = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4}[a["type"]]; t = {5123: "<u2", 5125: "<u4", 5126: "<f4", 5121: "u1"}[a["componentType"]]; s = np.dtype(t).itemsize * k; o = v.get("byteOffset", 0) + a.get("byteOffset", 0); st = v.get("byteStride", s)
    return np.stack([np.frombuffer(B, t, k, o + j * st) for j in range(a["count"])])
def world(i, M=np.eye(4)):  # node transforms, column-major in glTF
    d = g["nodes"][i]; L = np.array(d["matrix"], float).reshape(4, 4).T if "matrix" in d else np.eye(4)
    if "matrix" not in d:
        x, y, z, w = d.get("rotation", [0, 0, 0, 1]); R = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]); L[:3, :3] = R * d.get("scale", [1, 1, 1]); L[:3, 3] = d.get("translation", [0, 0, 0])
    M = M @ L
    if "mesh" in d: yield d["mesh"], M
    for c in d.get("children", []): yield from world(c, M)
out = []
for r in g["scenes"][g.get("scene", 0)]["nodes"]:
    for m, M in world(r):
        for p in g["meshes"][m]["primitives"]:
            mat = g["materials"][p["material"]]; v = acc(p["attributes"]["POSITION"]) @ M[:3, :3].T + M[:3, 3]; f = acc(p["indices"]).reshape(-1, 3).astype(int); T = v[f]
            if mat.get("alphaMode") == "MASK":
                tex = g["images"][g["textures"][mat["pbrMetallicRoughness"]["baseColorTexture"]["index"]]["source"]]; bv = g["bufferViews"][tex["bufferView"]]; A = np.asarray(Image.open(io.BytesIO(B[bv.get("byteOffset", 0):][:bv["byteLength"]])).convert("RGBA"))[..., 3] / 255.; U = acc(p["attributes"]["TEXCOORD_0"])[f]; w = []
                for i in range(N):
                    for j in range(N - i):
                        w.append([(i, j), (i + 1, j), (i, j + 1)]); 
                        if i + j < N - 1: w.append([(i + 1, j), (i + 1, j + 1), (i, j + 1)])
                w = np.array(w) / N; w = np.concatenate([w, 1 - w.sum(-1, keepdims=True)], -1); T = np.einsum("scv,tvx->tscx", w, T).reshape(-1, 3, 3); q = np.einsum("scv,tvx->tscx", w, U).reshape(-1, 3, 2).mean(1) % 1; h, l = A.shape
                T = T[A[np.minimum((q[:, 1] * h).astype(int), h - 1), np.minimum((q[:, 0] * l).astype(int), l - 1)] > mat.get("alphaCutoff", .5)]; k = "needles"
            else: k = "bark"
            out.append((k, T))
V = np.concatenate([t.reshape(-1, 3) for _, t in out]); lo, hi = V.min(0), V.max(0); s = 1 / (hi[1] - lo[1])
low = V[V[:, 1] < lo[1] + .04 / s]; c = (low.min(0) + low.max(0)) / 2; c[1] = lo[1]
with open(sys.argv[2], "w", newline="\n") as o:
    o.write('# "Pine Tree" by evolveduk, https://sketchfab.com/3d-models/pine-tree-d45218a3fab349e5b1de040f29e7b6f9\n# License: CC BY 4.0, https://creativecommons.org/licenses/by/4.0/\n# Changes: converted to OBJ, scaled to height 1, textures replaced by cut-out geometry. y is up.\n'); z = 0
    for k, t in out:
        u, ix = np.unique(np.round((t.reshape(-1, 3) - c) * s, 4), axis=0, return_inverse=True); ix = ix.reshape(-1, 3); ix = ix[(ix[:, 0] != ix[:, 1]) & (ix[:, 1] != ix[:, 2]) & (ix[:, 0] != ix[:, 2])]
        o.write("g %s\nusemtl %s\n" % (k, k)); o.writelines("v %g %g %g\n" % tuple(x) for x in u); o.writelines("f %d %d %d\n" % tuple(x + 1 + z) for x in ix); z += len(u); print(k, len(ix), "triangles", len(u), "vertices")
print("size", (hi - lo) * s)
