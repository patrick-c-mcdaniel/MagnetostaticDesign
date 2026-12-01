"""From a stream function to wire paths (plan step S5.3).

Wires follow contours of the stream function: between two neighboring contour levels a
current equal to the level step flows, so placing one wire on each level, each carrying
that step, approximates the continuous current sheet.

The MATLAB code (``meshScalarUpsample.m``, ``genisocont_sphcord.m``) upsampled the
mesh, unfolded it onto a 2048 x 2048 grid in spherical coordinates, smoothed it with a
Gaussian filter, and traced contours there. Here the contours are traced directly on the
3D triangle mesh, where ψ is exactly piecewise linear (no unfolding, interpolation or
smoothing), and :func:`decimate` thins the points as ``decimate_cont.m`` does. Contour
levels follow MATLAB's ``contour(Z, n)`` by default (:func:`contour_levels`).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from magnetostatic_design.coils.mesh import CoilMesh

__all__ = [
    "Contour",
    "contour_levels",
    "decimate",
    "isocontours",
    "read_biot",
    "wire_field",
]


@dataclass
class Contour:
    """A wire path: points (n, 3) in m, its ψ level, and whether it closes on itself."""

    points: np.ndarray
    level: float
    closed: bool

    @property
    def length(self) -> float:
        p = np.vstack([self.points, self.points[:1]]) if self.closed else self.points
        return float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum())


def contour_levels(psi: np.ndarray, n: int, mode: str = "matlab") -> np.ndarray:
    """``n`` evenly spaced contour levels of ψ; the step between levels is the wire current.

    ``"matlab"``: strictly inside (min ψ, max ψ), as MATLAB ``contour(Z, n)``, step
    ``range / (n + 1)``. The wires then carry ``n / (n + 1)`` of the sheet's current
    near the extremes of ψ. ``"centered"``: step ``range / n``, levels at the middle of
    each step, so each wire stands for the current of its own band and the total is kept.
    """
    lo, hi = float(np.min(psi)), float(np.max(psi))
    if mode == "matlab":
        return np.linspace(lo, hi, n + 2)[1:-1]
    if mode == "centered":
        step = (hi - lo) / n
        return lo + step * (np.arange(n) + 0.5)
    raise ValueError(f"unknown mode {mode!r}")


def isocontours(mesh: CoilMesh, psi: np.ndarray, levels: np.ndarray) -> list[Contour]:
    """Contours of the piecewise-linear ψ on the mesh, one list entry per connected path.

    Each path is ordered so that the current (for a positive level step) circulates in
    the direction of ``grad(ψ) x n`` with the mesh's face normals (orient the mesh as the
    design did). Paths that end on the mesh boundary are returned open.
    """
    psi = np.asarray(psi, float)
    f = mesh.faces
    v = mesh.vertices
    out = []
    edge_ids: dict[tuple[int, int], int] = {}

    def eid(a, b):
        key = (a, b) if a < b else (b, a)
        return edge_ids.setdefault(key, len(edge_ids))

    for lev in np.atleast_1d(levels):
        vals = psi[f] - lev
        above = vals > 0
        n_above = above.sum(axis=1)
        cross = np.flatnonzero((n_above == 1) | (n_above == 2))
        # segment per face: from the crossing on the edge where ψ rises ... keep orientation
        succ: dict[int, int] = {}
        pos: dict[int, np.ndarray] = {}
        for t in cross:
            ids, pts = [], []
            for i in range(3):
                a, b = f[t, i], f[t, (i + 1) % 3]
                va, vb = vals[t, i], vals[t, (i + 1) % 3]
                if (va > 0) != (vb > 0):
                    w = va / (va - vb)
                    k = eid(a, b)
                    ids.append((k, va > 0))
                    pos[k] = v[a] + w * (v[b] - v[a])
            # J = grad(ψ) x n runs along the contour with higher ψ on its left (looking along
            # n). Going around the face in vertex order (counterclockwise about n), J
            # enters through the edge that leaves the region above the level.
            (k1, a1), (k2, _a2) = ids
            src, dst = (k1, k2) if a1 else (k2, k1)
            succ[src] = dst
        # chain segments
        pred = {d: s for s, d in succ.items()}
        starts = [k for k in succ if k not in pred]  # open paths start on the boundary
        done = set()
        for s0 in starts + list(succ):
            if s0 in done:
                continue
            path = [s0]
            done.add(s0)
            k = s0
            closed = False
            while k in succ:
                k = succ[k]
                if k == s0:
                    closed = True
                    break
                if k in done:
                    break
                path.append(k)
                done.add(k)
            pts = _dedupe(np.array([pos[k] for k in path]), closed)
            if len(pts) > 1:
                out.append(Contour(pts, float(lev), closed))
    return out


def _dedupe(p: np.ndarray, closed: bool, tol: float = 1e-9) -> np.ndarray:
    """Drop points that repeat the previous one (contours through a vertex)."""
    nxt = np.roll(p, -1, axis=0) if closed else np.vstack([p[1:], p[-1:] + 1.0])
    keep = np.linalg.norm(nxt - p, axis=1) > tol
    return p[keep] if keep.any() else p[:1]


def decimate(contour: Contour, dist_tol: float = 7e-3, ang_tol: float = 2 * np.pi) -> Contour:
    """Thin a path (``decimate_cont.m``): keep a point once it is ``dist_tol`` from the last
    kept one, or turns by at least ``ang_tol`` (rad) from the last kept direction.

    Short paths keep at least 4 points (closed) or their two ends (open)."""
    p = contour.points
    keep = [0]
    cur = p[0]
    prev = None
    for i in range(1, len(p)):
        v12 = p[i] - cur
        d12 = np.linalg.norm(v12)
        turn = False
        if prev is not None and d12 > 0:
            v01 = cur - prev
            c = np.dot(v01, v12) / (np.linalg.norm(v01) * d12)
            turn = np.arccos(np.clip(c, -1, 1)) >= ang_tol
        if d12 >= dist_tol or turn:
            keep.append(i)
            prev, cur = cur, p[i]
    min_pts = 4 if contour.closed else 2
    if len(keep) < min_pts:  # short paths: keep a few evenly spaced points
        keep = list(np.unique(np.linspace(0, len(p) - 1, min(min_pts, len(p))).astype(int)))
    pts = p[keep]
    if contour.closed and len(pts) > 1 and np.linalg.norm(pts[0] - pts[-1]) < 1e-9:
        pts = pts[:-1]
    return Contour(pts, contour.level, contour.closed)


def wire_field(contours: list[Contour], current: float, points: np.ndarray) -> np.ndarray:
    """Biot-Savart field (M, 3) of the wire paths, each carrying ``current`` (A).

    Closed paths are closed before the computation. Uses magpylib's ``Polyline``.
    """
    import magpylib as magpy

    wires = []
    for c in contours:
        p = np.vstack([c.points, c.points[:1]]) if c.closed else c.points
        wires.append(magpy.current.Polyline(current=current, vertices=p))
    pts = np.asarray(points, float).reshape(-1, 3)
    return np.asarray(magpy.getB(magpy.Collection(*wires), pts)).reshape(-1, 3)


def read_biot(path, *, tol: float = 1e-6) -> list[Contour]:
    """Wire paths from a BiotSavart ``.biot`` file, as the MATLAB scripts write them.

    Each ``path { start ... goto ... }`` block becomes a :class:`Contour` with level
    0 (levels aren't stored). A path whose last point repeats its first within ``tol``
    (m) is returned closed, without the repeated point. The file's current and wire
    directions are kept as written.
    """
    paths: list[list[list[float]]] = []
    with open(path) as f:
        for line in f:
            words = line.split()
            if not words:
                continue
            if words[0] == "start":
                paths.append([[float(w) for w in words[1:4]]])
            elif words[0] == "goto" and paths:
                paths[-1].append([float(w) for w in words[1:4]])
    out = []
    for p in paths:
        a = np.asarray(p)
        closed = len(a) > 2 and np.linalg.norm(a[0] - a[-1]) <= tol
        out.append(Contour(a[:-1] if closed else a, 0.0, bool(closed)))
    return out
