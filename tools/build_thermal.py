"""Build the thermal half of the companion page's simulation-data.js.

Geometry: Fusion STL export of the current R30 design (CAD frame, mm), decimated by vertex clustering.
Section caps at the page's two cut planes (y = 18 and y = -8 mm).
Flow: Fluent .cas.h5/.dat.h5 of the symmetric R30 case. Path lines are integrated through the cell
velocity field (inverse-distance interpolation of cell centres, RK2); temperatures come from the cells.
"""
import base64, json, sys
from pathlib import Path
import numpy as np
import h5py
import trimesh
import shapely
from shapely.ops import polygonize, unary_union
from shapely.geometry import LineString, Point
from scipy.spatial import cKDTree
from scipy.cluster.hierarchy import fcluster, linkage

CODE = Path("G:/Additive_20261206/Coursework/04_Code")
sys.path.insert(0, str(CODE))
CUTS = (18.0, -8.0)
RNG = np.random.default_rng(7)


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def load(path):
    m = trimesh.load(str(path), process=False, force="mesh")
    m.merge_vertices()
    return m


def cluster(m, cell):
    """Vertex-clustering decimation: snap to a grid, average each cell, drop collapsed triangles."""
    key = np.floor(m.vertices / cell).astype(np.int64)
    _, inv, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    v = np.zeros((len(counts), 3))
    np.add.at(v, inv, m.vertices)
    v /= counts[:, None]
    f = inv[m.faces]
    ok = (f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 0] != f[:, 2])
    f = f[ok]
    _, first = np.unique(np.sort(f, axis=1), axis=0, return_index=True)
    f = f[np.sort(first)]
    used, finv = np.unique(f.ravel(), return_inverse=True)
    return v[used], finv.reshape(-1, 3)


def decimate(m, limit=60000, cell=0.6):
    while True:
        v, f = cluster(m, cell)
        if len(v) <= limit:
            return v, f
        cell *= 1.25


def section_cap(m, y):
    """Triangulated cross-section of a closed mesh at the plane y=const, drawn at y."""
    lines = trimesh.intersections.mesh_plane(m, [0, 1, 0], [0, y, 0])
    if not len(lines):
        return None
    segs = [LineString([(a[0], a[2]), (b[0], b[2])]) for a, b in np.round(lines, 4)]
    faces = list(polygonize(unary_union(segs)))
    if not faces:
        return None
    reps = np.array([[p.representative_point().x, y, p.representative_point().y] for p in faces])
    inside = m.contains(reps)
    tris = []
    for poly, ok in zip(faces, inside):
        if not ok:
            continue
        for t in shapely.constrained_delaunay_triangles(poly).geoms:
            tris.append(np.array(t.exterior.coords)[:3])
    if not tris:
        return None
    tri = np.array(tris)                                   # (T,3,2) in x,z
    pts = np.stack([tri[..., 0], np.full(tri.shape[:2], y), tri[..., 1]], -1).reshape(-1, 3)
    v, inv = np.unique(np.round(pts, 3), axis=0, return_inverse=True)
    return v, inv.reshape(-1, 3)


def pack(v, f):
    if len(v) > 65535:
        raise ValueError(f"{len(v)} vertices")
    return {"p": b64(np.round(v * 10).astype(np.int16)), "i": b64(f.astype(np.uint16).ravel())}


def model(m, limit, cell, caps=True):
    v, f = decimate(m, limit, cell)
    out = pack(v, f)
    if caps:
        out["cuts"] = [(lambda c: pack(*c) if c else None)(section_cap(m, y)) for y in CUTS]
    print(f"   {len(f)} triangles, {len(v)} vertices", "caps" if caps else "")
    return out


# ---------------- Fluent ----------------
def read_case(cas, dat):
    with h5py.File(cas) as h:
        x = h["meshes/1/nodes/coords/1"][:] * 1000.0
        nodes = h["meshes/1/faces/nodes/1/nodes"][:].astype(np.int64) - 1
        nn = h["meshes/1/faces/nodes/1/nnodes"][:]
        c0 = h["meshes/1/faces/c0/1"][:].astype(np.int64) - 1
        c1 = np.zeros(len(c0), np.int64) - 1
        c1[: len(h["meshes/1/faces/c1/1"])] = h["meshes/1/faces/c1/1"][:].astype(np.int64) - 1
        z = h["meshes/1/faces/zoneTopology"]
        names = z["name"][0].decode().split(";")
        zones = {names[k]: (int(z["minId"][k]) - 1, int(z["maxId"][k])) for k in range(len(names))}
    if not np.all(nn == 4):
        raise ValueError("expected quad faces")
    quad = nodes.reshape(-1, 4)
    fc = x[quad].mean(1)
    ncell = int(max(c0.max(), c1.max())) + 1
    cc = np.zeros((ncell, 3)); cnt = np.zeros(ncell)
    np.add.at(cc, c0, fc); np.add.at(cnt, c0, 1)
    m1 = c1 >= 0
    np.add.at(cc, c1[m1], fc[m1]); np.add.at(cnt, c1[m1], 1)
    cc /= cnt[:, None]
    area_vec = 0.5 * np.cross(x[quad[:, 2]] - x[quad[:, 0]], x[quad[:, 3]] - x[quad[:, 1]])
    with h5py.File(dat) as h:
        cells = h["results/1/phase-1/cells"]
        U = np.stack([cells[k + "/1"][:] for k in ("SV_U", "SV_V", "SV_W")], 1) * 1000.0   # mm/s
        T = cells["SV_T/1"][:] - 273.15
        faces = h["results/1/phase-1/faces"]
        flux = faces["SV_FLUX/1"][:]                                   # kg/s, full face range
        bmin = int(faces["SV_HEAT_FLUX/1"].attrs["minId"][0]) - 1
        qf = faces["SV_HEAT_FLUX/1"][:]
        tf = faces["SV_T/1"][:] - 273.15
    def bnd(arr, zone):
        a, b = zones[zone]
        return arr[a - bmin:b - bmin]
    return dict(x=x, quad=quad, fc=fc, c0=c0, cc=cc, U=U, T=T, flux=flux, zones=zones,
                area=np.linalg.norm(area_vec, axis=1), qf=qf, tf=tf, bnd=bnd)


def zone_faces(cfd, name):
    a, b = cfd["zones"][name]
    return np.arange(a, b)


def ports(cfd, names, gap=6.0, n=None):
    """Split boundary zones into physically separate openings."""
    out = []
    for name in names:
        ids = zone_faces(cfd, name)
        pts = cfd["fc"][ids]
        if len(ids) < 2:
            lab = np.ones(1, int)
        elif n:
            lab = fcluster(linkage(pts, "single"), n, "maxclust")
        else:
            lab = fcluster(linkage(pts, "single"), gap, "distance")
        for k in np.unique(lab):
            sel = ids[lab == k]
            mf = abs(cfd["flux"][sel].sum()) * 1000.0
            w = np.abs(cfd["flux"][sel])
            out.append({"zone": name, "faces": sel, "center": (cfd["fc"][sel] * w[:, None]).sum(0) / w.sum(),
                        "massFlow": mf})
    return out


class Field:
    def __init__(self, cfd):
        self.tree = cKDTree(cfd["cc"])
        self.U, self.T = cfd["U"], cfd["T"]
        self.h = np.median(cfd["area"]) ** 0.5

    def at(self, p):
        d, i = self.tree.query(p, k=6)
        w = 1.0 / np.maximum(d, 1e-3) ** 2
        w /= w.sum()
        return (self.U[i] * w[:, None]).sum(0), float((self.T[i] * w).sum()), float(d[0])


def trace(field, seed, out_tree, out_label, scalp_tree, ds=0.45, max_len=900.0):
    p = np.array(seed, float)
    t, length, rows = 0.0, 0.0, []
    for _ in range(int(max_len / ds) + 1):
        u, T, near = field.at(p)
        sp = np.linalg.norm(u)
        if near > 2.0 * field.h or sp < 1e-3:
            return None
        contact = scalp_tree.query(p)[0] < 1.6
        rows.append([*p, T, 1 if contact else 0, t])
        d_out, j = out_tree.query(p)
        if d_out < 0.9 and length > 20:
            rows[0][4], rows[-1][4] = 5, 6
            return out_label[j], rows
        dt = ds / sp
        u2, _, _ = field.at(p + 0.5 * dt * u)
        p = p + dt * u2
        t += dt; length += ds
    return None


def main(stl_dir, gyroid_dir, cas, dat, result_json, out):
    stl_dir, gyroid_dir = Path(stl_dir), Path(gyroid_dir)
    print("geometry")
    import r30_wear_geometry as wear
    head = next(r for label, r, _ in wear.heads() if label == "Medium").m
    shell, visor = load(stl_dir / "R30_Shell.stl"), load(stl_dir / "R30_Visor.stl")
    eps = trimesh.util.concatenate([load(stl_dir / n) for n in ("R30_EPS_64_outer_layer.stl", "R30_EPS_50_inner_layer.stl")])
    seal = trimesh.util.concatenate([load(stl_dir / "R30_TPU_three_route_seal.stl")] + [load(p) for p in sorted(stl_dir.glob("R30_Pad_*.stl"))])
    models = {}
    for name, m, limit, cell in (("shell", shell, 30000, 1.0), ("visor", visor, 12000, 1.0), ("liner", eps, 60000, 1.4),
                                 ("seal", seal, 30000, 0.9), ("head", head, 12000, 3.0)):
        print(" ", name)
        models[name] = model(m, limit, cell, caps=name != "head")
    gy = []
    for n in ("R30_Centre_Gyroid_PA12.stl", "R30_L_Side_Gyroid_PA12.stl", "R30_R_Side_Gyroid_PA12.stl"):
        print(" ", n)
        gy.append(load(gyroid_dir / n))
    models["gyroid"] = model(trimesh.util.concatenate(gy), 60000, 0.8, caps=False)

    print("cfd")
    cfd = read_case(cas, dat)
    res = json.load(open(result_json))
    inlets = ports(cfd, ["inlet"], n=3)
    outlets = ports(cfd, ["outlet", "outlet_pos", "outlet_neg"])
    inlets.sort(key=lambda p: p["center"][1])
    outlets.sort(key=lambda p: (p["center"][1] < 0, p["center"][0]))     # left side first, front to back
    print("  inlets", [(round(p["massFlow"], 3), p["center"].round(1).tolist()) for p in inlets])
    print("  outlets", [(p["zone"], round(p["massFlow"], 3), p["center"].round(1).tolist()) for p in outlets])
    field = Field(cfd)
    out_ids = np.concatenate([p["faces"] for p in outlets])
    out_label = np.concatenate([[k] * len(p["faces"]) for k, p in enumerate(outlets)])
    out_tree = cKDTree(cfd["fc"][out_ids])
    scalp_ids = np.concatenate([zone_faces(cfd, z) for z in ("scalp_01", "scalp_02", "scalp_03")])
    scalp_tree = cKDTree(cfd["fc"][scalp_ids])
    # seeds: inlet face centres moved half a cell into their fluid cell
    seeds = []
    for p in inlets:
        f = p["faces"]
        pick = f[RNG.choice(len(f), min(len(f), 110), replace=False)]
        seeds += list(cfd["fc"][pick] + 0.6 * (cfd["cc"][cfd["c0"][pick]] - cfd["fc"][pick]))
    found = {}
    for k, s in enumerate(seeds):
        r = trace(field, s, out_tree, out_label, scalp_tree)
        if r:
            found.setdefault(int(r[0]), []).append(r[1])
    print("  traced", {k: len(v) for k, v in found.items()}, "of", len(seeds))
    routes = []
    for k, lines in sorted(found.items()):
        def score(rows, front):
            c = [r for r in rows if r[4] == 1]
            return (min(r[0] for r in c) * -1 if not front else max(r[0] for r in c)) if c else -1e9
        front = max(lines, key=lambda r: score(r, True))
        rear = max(lines, key=lambda r: score(r, False))
        for rows in ([front, rear] if rear is not front else [front]):
            keep = rows[::2] + ([rows[-1]] if len(rows) % 2 == 0 else [])
            routes.append({"outlet": k, "samples": [[round(v, 4) for v in r] for r in keep]})
    # scalp heat flux points
    q = np.concatenate([cfd["bnd"](cfd["qf"], z) for z in ("scalp_01", "scalp_02", "scalp_03")])
    sp = cfd["fc"][scalp_ids]
    a = cfd["area"][scalp_ids] * 1e-6
    print("  scalp heat check", round(float(q.sum()), 3), "W vs result", res["final"]["scalp_heat_W"])
    q = q / a                                  # W per face -> W/m2
    sel = RNG.choice(len(sp), min(len(sp), 6000), replace=False)
    scalp = [[*np.round(sp[i], 2).tolist(), round(float(abs(q[i])), 2)] for i in np.sort(sel)]
    fin = res["final"]
    data = {
        "models": models, "routes": routes,
        "inlets": [{"center": p["center"].round(3).tolist(), "massFlow": round(p["massFlow"], 4)} for p in inlets],
        "outlets": [{"center": p["center"].round(3).tolist(), "massFlow": round(p["massFlow"], 4)} for p in outlets],
        "scalp": scalp,
        "case": {"case": res["case"], "tin": 298.15, "tscalp": 308.15, "pressure_Pa": res["pressure_Pa"],
                 "final": {"T_out": fin["inlet_outlet_temperature_C"][1] + 273.15, "q_scalp": fin["scalp_heat_W"],
                           "flow_L_per_s": fin["volume_flow_L_s_at_1_225"], "mdot_in": fin["inlet_mass_flow_kg_s"],
                           "zones_W": fin["forehead_crown_rear_heat_W"]}}}
    json.dump(data, open(out, "w"), separators=(",", ":"))
    print("wrote", out, Path(out).stat().st_size // 1024, "KiB")


if __name__ == "__main__":
    main(*sys.argv[1:7])
