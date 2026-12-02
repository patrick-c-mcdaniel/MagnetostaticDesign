"""Winding solids from wire paths, for STL export (plan step S5.4).

Following ``STLgenG*_..._all.m``: every (decimated) wire path is offset on both sides
within the coil surface by half the groove width, which gives a flat ribbon (the
"2D" winding, the wire's footprint on the former), and that ribbon is swept along the
surface normal by a depth, which gives a closed solid (the "3D" winding: a groove to cut
into the former in CAD, or the wire itself). Windings are exported one file each and
combined; separate files avoid boolean unions of windings that cross.

The in-surface offset direction at each point bisects the two neighboring segments'
perpendiculars and is scaled by ``1 / cos(half the turning angle)`` so the ribbon keeps
its width around bends (as in the MATLAB script). Surface normals come from the coil
mesh (the face nearest each point), not from the analytic shape.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import trimesh

from magnetostatic_design.coils.contours import Contour
from magnetostatic_design.coils.mesh import CoilMesh

__all__ = [
    "nearest_faces",
    "surface_normals",
    "winding_ribbon",
    "winding_solid",
    "write_windings",
]


def nearest_faces(mesh: CoilMesh, points: np.ndarray, k: int = 16) -> np.ndarray:
    """Index of the mesh face nearest each point.

    The ``k`` faces with the nearest centroids are the candidates (a scipy KD-tree), and
    the exact point-to-triangle distance picks among them. Exact for points on or near
    the surface, which is how wire paths are used; needs no spatial index package.
    """
    from scipy.spatial import cKDTree

    pts = np.asarray(points, float).reshape(-1, 3)
    k = min(k, mesh.n_faces)
    _, cand = cKDTree(mesh.centroids).query(pts, k=k)
    cand = np.asarray(cand).reshape(len(pts), k)
    tris = mesh.triangles[cand.ravel()]
    closest = trimesh.triangles.closest_point(tris, np.repeat(pts, k, axis=0))
    d2 = np.sum((closest - np.repeat(pts, k, axis=0)) ** 2, axis=1).reshape(len(pts), k)
    return cand[np.arange(len(pts)), np.argmin(d2, axis=1)]


def surface_normals(mesh: CoilMesh, points: np.ndarray) -> np.ndarray:
    """Unit normal (n, 3) of the mesh face nearest each point (the mesh's own orientation)."""
    return mesh.face_normals[nearest_faces(mesh, points)]


def _offsets(c: Contour, normals: np.ndarray) -> np.ndarray:
    p = c.points
    if c.closed:
        t_next = np.roll(p, -1, axis=0) - p
    else:
        t_next = np.vstack([p[1:] - p[:-1], p[-1:] - p[-2:-1]])
    t_next /= np.linalg.norm(t_next, axis=1, keepdims=True)
    t_prev = np.roll(t_next, 1, axis=0)
    if not c.closed:
        t_prev[0] = t_next[0]
    perp_next = np.cross(normals, t_next)
    perp_prev = np.cross(normals, t_prev)
    perp_next /= np.linalg.norm(perp_next, axis=1, keepdims=True)
    perp_prev /= np.linalg.norm(perp_prev, axis=1, keepdims=True)
    bis = perp_next + perp_prev
    bis /= np.linalg.norm(bis, axis=1, keepdims=True)
    cos_half = np.clip(np.einsum("ij,ij->i", bis, perp_next), 0.25, 1.0)
    return bis / cos_half[:, None]


def winding_ribbon(c: Contour, normals: np.ndarray, width: float) -> trimesh.Trimesh:
    """Flat ribbon of ``width`` centered on the path, in the surface (an open surface mesh)."""
    off = _offsets(c, normals)
    n = len(c.points)
    left = c.points + width / 2 * off
    right = c.points - width / 2 * off
    v = np.vstack([right, left])
    i = np.arange(n if c.closed else n - 1)
    j = (i + 1) % n
    faces = np.vstack([np.column_stack([i, j, n + i]), np.column_stack([n + i, j, n + j])])
    return trimesh.Trimesh(v, faces, process=False)


def winding_solid(
    c: Contour, normals: np.ndarray, width: float, depth: float, *, inset: float = 0.0
) -> trimesh.Trimesh:
    """Closed solid: the ribbon swept from ``inset`` to ``inset + depth`` along the normals.

    Positive values go along the given normals (outward for an outward-oriented mesh).
    Open paths get end caps. The result is watertight with outward-facing triangles.
    """
    off = _offsets(c, normals)
    n = len(c.points)
    p = c.points
    nr = normals / np.linalg.norm(normals, axis=1, keepdims=True)
    a = p - width / 2 * off + inset * nr  # bottom right
    b = p + width / 2 * off + inset * nr  # bottom left
    cc = b + depth * nr  # top left
    d = a + depth * nr  # top right
    v = np.vstack([a, b, cc, d])
    m = n if c.closed else n - 1
    i = np.arange(m)
    j = (i + 1) % n
    faces = []
    ring = [0, 1, 2, 3, 0]
    for s in range(4):
        u, w = ring[s] * n, ring[s + 1] * n
        faces.append(np.column_stack([u + i, u + j, w + i]))
        faces.append(np.column_stack([w + i, u + j, w + j]))
    if not c.closed:
        faces.append(np.array([[0, n, 2 * n], [0, 2 * n, 3 * n]]))
        e = n - 1
        faces.append(np.array([[e, 2 * n + e, n + e], [e, 3 * n + e, 2 * n + e]]))
    mesh = trimesh.Trimesh(v, np.vstack(faces), process=False)
    if mesh.volume < 0:
        mesh.invert()
    return mesh


def write_windings(
    mesh: CoilMesh,
    contours: list[Contour],
    out_dir: str | Path,
    name: str,
    *,
    width: float = 1.074e-3,
    depth: float = 20e-3,
    inset: float = 0.0,
    units: str = "mm",
) -> dict:
    """Write the 2D ribbons (one STL), the 3D windings (combined, and one STL each).

    Defaults are the MATLAB groove width (1.074 mm) and etch depth (20 mm). Returns the
    paths and a summary (number of windings, all watertight).
    """
    out_dir = Path(out_dir)
    (out_dir / f"{name}_windings").mkdir(parents=True, exist_ok=True)
    scale = 1e3 if units == "mm" else 1.0
    ribbons, solids = [], []
    for k, c in enumerate(contours):
        nrm = surface_normals(mesh, c.points)
        ribbons.append(winding_ribbon(c, nrm, width))
        s = winding_solid(c, nrm, width, depth, inset=inset)
        solids.append(s)
        s.copy().apply_scale(scale).export(out_dir / f"{name}_windings" / f"{name}_{k:03d}.stl")
    rib = trimesh.util.concatenate(ribbons)
    sol = trimesh.util.concatenate(solids)
    paths = {
        "ribbons": out_dir / f"{name}_2d.stl",
        "solids": out_dir / f"{name}_3d.stl",
        "per_winding": out_dir / f"{name}_windings",
    }
    rib.copy().apply_scale(scale).export(paths["ribbons"])
    sol.copy().apply_scale(scale).export(paths["solids"])
    summary = {
        "windings": len(solids),
        "all_watertight": all(s.is_watertight for s in solids),
        "total_length_m": float(sum(c.length for c in contours)),
    }
    return {"paths": paths, "summary": summary}
