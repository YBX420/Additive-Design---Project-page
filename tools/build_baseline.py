"""Add the filled-helmet baseline to thermal.json.

Baseline = our R30 with the air channels, inserts and front inlet filled with EPS: no air flows inside, so the
scalp loses heat only by conduction through the filled liner and the shell to the outside air.
For every scalp sample of the CFD (the same points the page colours) this measures, along the head's surface
normal, the EPS thickness up to the shell and the shell thickness. The page combines them with an outside-air
convection coefficient that depends on driving speed.
It also builds filled section faces at the page's two cut planes for the Baseline render.

    python build_baseline.py <stl_dir> <thermal.json in/out>
"""
import json, sys
from pathlib import Path
import numpy as np
import trimesh
import shapely
from shapely.ops import polygonize, unary_union
from shapely.geometry import LineString
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, "G:/Additive_20261206/Coursework/04_Code")
from build_thermal import load, pack, CUTS

CLOSE_MM = 9.0          # bridges channels and the head-liner gap, not the face opening


def outline(m, y):
    """Polygons enclosed by the section lines of a mesh at plane y (x, z coordinates)."""
    lines = trimesh.intersections.mesh_plane(m, [0, 1, 0], [0, y, 0])
    if not len(lines):
        return shapely.Polygon()
    segs = [LineString([(a[0], a[2]), (b[0], b[2])]) for a, b in np.round(lines, 4)]
    return unary_union(list(polygonize(unary_union(segs))))


def solid_section(m, y):
    """Material region of a closed mesh at plane y."""
    faces = list(polygonize(unary_union([LineString([(a[0], a[2]), (b[0], b[2])])
                                         for a, b in np.round(trimesh.intersections.mesh_plane(m, [0, 1, 0], [0, y, 0]), 4)])))
    if not faces:
        return shapely.Polygon()
    reps = np.array([[p.representative_point().x, y, p.representative_point().y] for p in faces])
    return unary_union([p for p, ok in zip(faces, m.contains(reps)) if ok])


def triangulate(region, y):
    tris = []
    for poly in getattr(region, "geoms", [region]):
        if poly.is_empty or poly.geom_type != "Polygon":
            continue
        for t in shapely.constrained_delaunay_triangles(poly).geoms:
            tris.append(np.array(t.exterior.coords)[:3])
    tri = np.array(tris)
    pts = np.stack([tri[..., 0], np.full(tri.shape[:2], y), tri[..., 1]], -1).reshape(-1, 3)
    v, inv = np.unique(np.round(pts, 3), axis=0, return_inverse=True)
    return v, inv.reshape(-1, 3)


def main(stl_dir, thermal_json):
    stl_dir = Path(stl_dir)
    import r30_wear_geometry as wear
    head = next(r for label, r, _ in wear.heads() if label == "Medium").m
    shell = load(stl_dir / "R30_Shell.stl")
    liner = [load(stl_dir / n) for n in ("R30_EPS_64_outer_layer.stl", "R30_EPS_50_inner_layer.stl",
                                         "R30_TPU_three_route_seal.stl")] + [load(p) for p in sorted(stl_dir.glob("R30_Pad_*.stl"))]
    data = json.load(open(thermal_json))
    pts = np.array([r[:3] for r in data["scalp"]])

    # Outward direction at each scalp point: the head's smooth surface normal at its closest point.
    _, _, tri = trimesh.proximity.closest_point(head, pts)
    normal = head.face_normals[tri]
    centre = head.bounds.mean(0)
    normal *= np.sign(np.einsum("ij,ij->i", normal, pts - centre))[:, None]
    hits, ray, _ = shell.ray.intersects_location(pts, normal, multiple_hits=True)
    eps_t, shell_t = np.full(len(pts), np.nan), np.full(len(pts), np.nan)
    for i in range(len(pts)):
        d = np.sort(np.linalg.norm(hits[ray == i] - pts[i], axis=1))
        if len(d) >= 2 and d[0] < 90:
            eps_t[i], shell_t[i] = d[0], d[1] - d[0]
    # Rays that leave through a vent opening (vents are filled in the baseline): use the nearest shell distance.
    miss = np.isnan(eps_t)
    if miss.any():
        near, dist, _ = trimesh.proximity.closest_point(shell, pts[miss])
        eps_t[miss] = dist
        shell_t[miss] = np.nanmedian(shell_t)
    print(f"  scalp samples {len(pts)}, vent fallback {int(miss.sum())}")
    print(f"  EPS thickness mm: min {eps_t.min():.1f} median {np.median(eps_t):.1f} max {eps_t.max():.1f}")
    print(f"  shell thickness mm: median {np.median(shell_t):.2f}")

    # Filled section faces: everything between the head and the shell, channels closed.
    caps = []
    for y in CUTS:
        S = solid_section(shell, y)
        L = unary_union([solid_section(m, y) for m in liner])
        H = outline(head, y)
        H = max(getattr(H, "geoms", [H]), key=lambda p: p.area) if not H.is_empty else H
        filled = unary_union([L, H]).buffer(CLOSE_MM).buffer(-CLOSE_MM)
        filled = unary_union([filled, L]).difference(H).difference(S)
        filled = unary_union([p for p in getattr(filled, "geoms", [filled]) if p.area > 50])
        print(f"  cut y={y}: liner {L.area:.0f} mm2 -> filled {filled.area:.0f} mm2")
        caps.append(pack(*triangulate(filled, y)) if not filled.is_empty else None)

    data["baseline"] = {"eps_mm": np.round(eps_t, 2).tolist(), "shell_mm": np.round(shell_t, 2).tolist(), "caps": caps}
    json.dump(data, open(thermal_json, "w"), separators=(",", ":"))
    print("wrote", thermal_json)


if __name__ == "__main__":
    main(*sys.argv[1:3])
