"""Build the impact half of the companion page's simulation-data.js from two LS-DYNA runs.

Same record layout as the original page: per case, surface meshes (int16 mm*10 positions, uint16 indices,
int16 displacement*25 per d3plot frame), frame times relative to first contact, liner thickness along the
impact column, headform deceleration (0.35 ms running mean, as in the project results) and its peak.
"""
import base64, json, sys
from pathlib import Path
import numpy as np
from lasso.dyna import D3plot, ArrayType as A

CODE = Path("G:/Additive_20261206/Coursework/04_Code")
sys.path.insert(0, str(CODE))
import fea_drop as fd                      # noqa: E402

G = 9.80665e-3          # mm/ms^2
FRAMES = 12
PLANE = 0.05            # nodes with |y| below this lie on the section plane


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def pack(tris, x0, xs, cap=False):
    """tris: (T,3) global node indexes. x0 (N,3) initial, xs (F,N,3) per frame."""
    used, inv = np.unique(tris.ravel(), return_inverse=True)
    if len(used) > 65535:
        raise ValueError(f"{len(used)} vertices exceed uint16")
    p0 = x0[used].copy()
    frames = xs[:, used].copy()
    if cap:                                 # draw the section face just in front of the clip plane
        p0[:, 1] = 0.1
        frames[:, :, 1] = 0.1
    q = np.round(p0 * 10).astype(np.int16)
    base = q.astype(np.float64) / 10        # displacement is applied to the quantised rest position
    delta = np.round((frames - base[None]) * 25).astype(np.int16)
    return {"p": b64(q), "i": b64(inv.astype(np.uint16)), "delta": b64(delta)}


def quads_to_tris(q):
    q = np.asarray(q)
    tri = np.concatenate([q[:, [0, 1, 2]], q[:, [0, 2, 3]]])
    keep = (tri[:, 0] != tri[:, 1]) & (tri[:, 1] != tri[:, 2]) & (tri[:, 0] != tri[:, 2])
    return tri[keep]


HEX_FACES = np.array([[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])


def solid_surfaces(hexes, parts, x0):
    """Boundary faces per part, and section-plane faces (owned by the element on the y<0 side)."""
    faces = hexes[:, HEX_FACES].reshape(-1, 4)                  # (E*6,4)
    owner = np.repeat(np.arange(len(hexes)), 6)
    key = np.sort(faces, axis=1)
    _, first, counts = np.unique(key, axis=0, return_index=True, return_counts=True)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    boundary = counts[inv] == 1
    on_plane = np.all(np.abs(x0[faces][:, :, 1]) < PLANE, axis=1)
    centroid_y = x0[hexes].mean(axis=1)[:, 1]
    below = centroid_y[owner] < 0
    out = {}
    for pid in np.unique(parts):
        mine = parts[owner] == pid
        out[pid] = (faces[boundary & mine], faces[on_plane & below & mine])
    return out


HEX_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]


def section_cap(hexes, x0, xs):
    """Cut every element at y=0 in the rest state; points ride on element edges in every frame."""
    y = x0[:, 1]
    edge_ids, polys = {}, []
    for h in hexes:
        pts = []
        for a, b in HEX_EDGES:
            na, nb = h[a], h[b]
            if na == nb or (y[na] > 0) == (y[nb] > 0):
                continue
            key = (min(na, nb), max(na, nb))
            if key not in edge_ids:
                edge_ids[key] = len(edge_ids)
            pts.append(edge_ids[key])
        pts = list(dict.fromkeys(pts))
        if len(pts) >= 3:
            polys.append(pts)
    if not polys:
        return None
    keys = np.array(list(edge_ids.keys()))
    ya, yb = y[keys[:, 0]], y[keys[:, 1]]
    f = (ya / (ya - yb))[:, None]
    rest = (1 - f) * x0[keys[:, 0]] + f * x0[keys[:, 1]]
    frames = (1 - f)[None] * xs[:, keys[:, 0]] + f[None] * xs[:, keys[:, 1]]
    tris = []
    for poly in polys:                      # order the cut polygon by angle in the xz plane, then fan it
        c = rest[poly].mean(0)
        ang = np.arctan2(rest[poly, 2] - c[2], rest[poly, 0] - c[0])
        ring = [poly[i] for i in np.argsort(ang)]
        tris += [[ring[0], ring[i], ring[i + 1]] for i in range(1, len(ring) - 1)]
    tris = np.array(tris)
    used, inv = np.unique(tris.ravel(), return_inverse=True)
    if len(used) > 65535:
        raise ValueError("cap too large")
    p0 = rest[used]; p0[:, 1] = 0.1
    fr = frames[:, used]; fr[:, :, 1] = 0.1
    q = np.round(p0 * 10).astype(np.int16)
    delta = np.round((fr - q[None] / 10) * 25).astype(np.int16)
    return {"p": b64(q), "i": b64(inv.astype(np.uint16)), "delta": b64(delta)}


def contact_ms(folder, t, g):
    for name in ("pulse_and_foam_full_audit.json", "pulse_and_foam_audit.json"):
        f = folder / name
        if f.exists():
            a = json.load(open(f))
            ev = a.get("eps_axis", {}).get("events")
            if ev:
                return float(ev[0]["precontact_ms"])
    return float(t[np.argmax(g > 1.0)])


def case(folder, label):
    folder = Path(folder)
    d = D3plot(str(folder / "d3plot"))
    ts = d.arrays[A.global_timesteps]
    x0 = d.arrays[A.node_coordinates].astype(np.float64)
    xs = d.arrays[A.node_displacement][:FRAMES].astype(np.float64)    # lasso: current coordinates
    pid = d.arrays[A.part_ids]
    sh = d.arrays[A.element_shell_node_indexes]
    shp = pid[d.arrays[A.element_shell_part_indexes]]
    so = d.arrays[A.element_solid_node_indexes]
    sop = pid[d.arrays[A.element_solid_part_indexes]]
    meshes = {}
    for name, p in (("shell", 2), ("head", 3), ("bar", 4)):
        meshes[name] = pack(quads_to_tris(sh[shp == p]), x0, xs)
    surf = solid_surfaces(so, sop, x0)
    for name, p in (("liner", 1), ("outer", 6)):
        if p not in surf:
            continue
        outside, _ = surf[p]
        meshes[name] = pack(quads_to_tris(outside), x0, xs)
        cap = section_cap(so[sop == p], x0, xs)
        if cap:
            meshes[name + "Cap"] = cap
    # pulse
    t, dz, vz, az = fd.read_rbdout(str(folder / "rbdout"), body=3)
    tg, ag = t, fd.smooth(t, az)          # same 0.35 ms running mean as the project result.json peak_g
    g = -ag / G
    t0 = contact_ms(folder, tg, g)
    rel = tg - t0
    k = int(np.argmax(g))
    grid = np.round(np.arange(-0.2, min(rel[-1], 11.8), 0.04), 4)
    graph = [[float(a), round(float(b), 4)] for a, b in zip(grid, np.interp(grid, rel, g))]
    # liner thickness along the impact column
    meta = json.load(open(folder / "model.json"))
    tn, ids, xyz = fd.read_nodout(str(folder / "nodout"))
    col = np.array(meta["column"])
    idx = np.array([int(np.nonzero(ids == c)[0][0]) for c in col])
    length = np.linalg.norm(xyz[:, idx[-1]] - xyz[:, idx[0]], axis=1)
    thick = np.interp(ts[:FRAMES], tn, length)
    span_pts = x0[np.unique(np.concatenate([sh[shp == 2].ravel(), sh[shp == 3].ravel()]))]
    lo, hi = span_pts.min(0), span_pts.max(0)
    # helmet directions in the solver frame: the CAD model (x front, y left, z up) was turned so the
    # impact site points to +z (fea_drop.rotation_to_z)
    az, el = np.radians(json.load(open(folder / "result.json"))["site_deg"])
    R = fd.rotation_to_z(np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)]))
    axes = {k: [round(float(v), 4) for v in R @ np.array(e, float)]
            for k, e in (("front", (1, 0, 0)), ("left", (0, 1, 0)), ("up", (0, 0, 1)))}
    rec = {"case": label, "meshes": meshes,
           "time": [round(float(v - t0), 5) for v in ts[:FRAMES]],
           "thickness": [round(float(v), 3) for v in thick],
           "peak": float(g[k]), "peakTime": float(rel[k]), "graph": graph,
           "view": {"center": [round(float(v), 1) for v in (lo + hi) / 2], "size": [round(float(v), 1) for v in hi - lo],
                    "axes": axes}}
    counts = {k2: len(np.frombuffer(base64.b64decode(v["i"]), np.uint16)) // 3 for k2, v in meshes.items()}
    print(label, "contact", round(t0, 4), "peak", round(rec["peak"], 2), "at", round(rec["peakTime"], 2),
          "thick", rec["thickness"][0], "->", min(rec["thickness"]), "tris", counts, "view", rec["view"])
    return rec


if __name__ == "__main__":
    out = Path(sys.argv[1])
    runs = [(sys.argv[2], sys.argv[3]), (sys.argv[4], sys.argv[5])]
    data = [case(f, label) for f, label in runs]
    json.dump(data, open(out, "w"), separators=(",", ":"))
    print("wrote", out, out.stat().st_size // 1024, "KiB")
