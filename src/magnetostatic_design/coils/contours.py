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
    "best_level_offset",
    "contour_levels",
    "decimate",
    "isocontours",
    "min_wire_spacing",
    "project_to_mesh",
    "read_biot",
    "smooth",
    "smooth_wires",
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


def contour_levels(
    psi: np.ndarray, n: int, mode: str = "matlab", offset: float = 0.0
) -> np.ndarray:
    """``n`` evenly spaced contour levels of ψ; the step between levels is the wire current.

    ``"matlab"``: strictly inside (min ψ, max ψ), as MATLAB ``contour(Z, n)``, step
    ``range / (n + 1)``. The wires then carry ``n / (n + 1)`` of the sheet's current
    near the extremes of ψ. ``"centered"``: step ``range / n``, levels at the middle of
    each step, so each wire stands for the current of its own band and the total is kept.

    ``offset`` shifts every level by that fraction of the step (``-0.5 < offset <= 0.5``
    keeps them inside the range of ψ). The step, and so the wire current, is unchanged;
    see :func:`best_level_offset`.
    """
    if not -0.5 <= offset <= 0.5:
        raise ValueError("offset must be within [-0.5, 0.5]")
    lo, hi = float(np.min(psi)), float(np.max(psi))
    if mode == "matlab":
        step = (hi - lo) / (n + 1)
        return lo + step * (np.arange(1, n + 1) + offset)
    if mode == "centered":
        step = (hi - lo) / n
        return lo + step * (np.arange(n) + 0.5 + offset)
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


def _resample(p: np.ndarray, closed: bool, step: float) -> np.ndarray:
    """Points evenly spaced by arc length, about ``step`` apart (ends kept if open)."""
    q = np.vstack([p, p[:1]]) if closed else p
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))])
    n = max(4 if closed else 2, round(s[-1] / step) + (0 if closed else 1))
    t = np.linspace(0, s[-1], n, endpoint=not closed)
    return np.column_stack([np.interp(t, s, q[:, c]) for c in range(3)])


def _adaptive_resample(
    q: np.ndarray, closed: bool, step: float, fine: float, tol: float
) -> np.ndarray:
    """Points of a finely sampled curve at most ``step`` apart, closer where it bends
    (chord sagitta ``ds² κ / 8 <= tol``). Open curves keep both ends."""
    from scipy.ndimage import maximum_filter1d

    x = np.vstack([q, q[:1]]) if closed else q
    t = np.diff(x, axis=0)
    seg = np.linalg.norm(t, axis=1)
    t = t / np.maximum(seg, 1e-300)[:, None]
    tn = np.vstack([t[1:], t[:1]]) if closed else np.vstack([t[1:], t[-1:]])
    kappa = np.arccos(np.clip(np.einsum("ij,ij->i", t, tn), -1, 1)) / fine
    w = max(1, int(np.ceil(step / fine)))
    kappa = maximum_filter1d(kappa, 2 * w + 1, mode="wrap" if closed else "nearest")
    ds = np.minimum(step, np.sqrt(8 * tol / np.maximum(kappa, 1e-12)))
    u = np.concatenate([[0.0], np.cumsum(seg / ds)])  # samples needed along the curve
    n = max(4 if closed else 2, int(np.ceil(u[-1])) + (0 if closed else 1))
    targets = np.linspace(0, u[-1], n, endpoint=not closed)
    return np.column_stack([np.interp(targets, u, x[:, c]) for c in range(3)])


def project_to_mesh(mesh: CoilMesh, points: np.ndarray) -> np.ndarray:
    """Closest point on the mesh surface to each point (for points near the surface)."""
    import trimesh

    from magnetostatic_design.coils.windings import nearest_faces

    pts = np.asarray(points, float).reshape(-1, 3)
    return trimesh.triangles.closest_point(mesh.triangles[nearest_faces(mesh, pts)], pts)


def smooth(
    contour: Contour,
    mesh: CoilMesh | None = None,
    *,
    width: float = 5e-3,
    step: float = 2e-3,
    max_shift=None,
    chord_tol: float = 2e-5,
) -> Contour:
    """A smooth version of a wire path, kept on the coil surface.

    Contours of a piecewise-linear ψ bend at every mesh edge they cross, so on a coarse
    mesh the wires look jagged, with kinks about one edge length apart. The path is
    resampled every ``width / 10``, low-pass filtered along its length with a Gaussian of
    standard deviation ``width`` (applied as ``2G - G²``, which removes the kinks but
    not the shrinking of curved paths that a plain Gaussian causes), resampled every
    ``step``, and moved back onto the ``mesh`` surface (closest point). Open paths
    keep their end points (on the mesh boundary). Validate with the field of the
    result: :func:`wire_field`.

    Where the path curves tightly the points are closer than ``step``, so that no chord
    is more than ``chord_tol`` (m) from the smooth curve.

    ``max_shift`` (m) limits how far any point moves: a number, or a function of the
    path's points (``width / 10`` apart) giving one limit per point. Smoothing cuts tight
    hairpin turns (near saddles of ψ) by up to about ``width / 5``, which can bring a
    neighbouring wire closer; :func:`smooth_wires` sets the limit from the room each
    point has.
    """
    from scipy.ndimage import gaussian_filter1d

    fine = width / 10
    p = _resample(contour.points, contour.closed, fine)
    sigma = width / fine
    if contour.closed:

        def g(x):
            return gaussian_filter1d(x, sigma, axis=0, mode="wrap")

        q = 2 * g(p) - g(g(p))
    else:
        pad = min(len(p) - 1, int(4 * sigma) + 1)
        # point reflection through each end keeps straight lines (and the ends) in place
        x = np.vstack([2 * p[0] - p[pad:0:-1], p, 2 * p[-1] - p[-2 : -pad - 2 : -1]])

        def g(x):
            return gaussian_filter1d(x, sigma, axis=0, mode="nearest")

        q = (2 * g(x) - g(g(x)))[pad : pad + len(p)]
        q[0], q[-1] = p[0], p[-1]
    if max_shift is not None:
        limit = max_shift(p) if callable(max_shift) else max_shift
        limit = np.reshape(np.asarray(limit, float), (-1, 1))
        shift = q - p
        size = np.linalg.norm(shift, axis=1, keepdims=True)
        q = p + shift * np.minimum(1.0, limit / np.maximum(size, 1e-300))
    q = _adaptive_resample(q, contour.closed, step, fine, chord_tol)
    if mesh is not None:
        q = project_to_mesh(mesh, q)
    return Contour(q, contour.level, contour.closed)


def smooth_wires(
    contours: list[Contour],
    mesh: CoilMesh | None = None,
    *,
    width: float = 5e-3,
    step: float = 2e-3,
    min_spacing: float | None = None,
    min_length: float = 2e-3,
) -> list[Contour]:
    """:func:`smooth` each path, without bringing wires closer than ``min_spacing``.

    With ``min_spacing``, each point may move at most half of its room: half of
    ``(distance to the nearest other path) - min_spacing``. Two wires then stay
    ``min_spacing`` apart wherever the contours were (up to the resampling and the
    projection onto the surface, a few µm), and smoothing is only held back where the
    contours are within ``min_spacing`` plus the smoothing shift of each other. Paths
    shorter than ``min_length`` (tiny loops around a vertex just past the level) are
    dropped.
    """
    from scipy.spatial import cKDTree

    keep = [c for c in contours if c.length >= min_length]
    if min_spacing is None:
        return [smooth(c, mesh, width=width, step=step) for c in keep]
    pts, ids = _densify(keep, width / 20)
    out = []
    for k, c in enumerate(keep):
        others = cKDTree(pts[ids != k])

        def room(p, others=others):
            dist = others.query(p, distance_upper_bound=min_spacing + width)[0]
            return np.clip((np.minimum(dist, min_spacing + width) - min_spacing) / 2, 0, None)

        out.append(smooth(c, mesh, width=width, step=step, max_shift=room))
    return out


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


def _densify(contours: list[Contour], step: float) -> tuple[np.ndarray, np.ndarray]:
    """Points every ``step`` (at most) along each path, and the path index of each."""
    pts, ids = [], []
    for k, c in enumerate(contours):
        p = np.vstack([c.points, c.points[:1]]) if c.closed else c.points
        seg_len = np.linalg.norm(np.diff(p, axis=0), axis=1)
        n = np.maximum(1, np.ceil(seg_len / step).astype(int))
        t = np.concatenate([np.arange(m) / m for m in n])
        i = np.repeat(np.arange(len(p) - 1), n)
        q = p[i] + t[:, None] * (p[i + 1] - p[i])
        if not c.closed:
            q = np.vstack([q, p[-1:]])
        pts.append(q)
        ids.append(np.full(len(q), k))
    return np.vstack(pts), np.concatenate(ids)


def min_wire_spacing(
    contours: list[Contour], *, search_radius: float = 1e-2, step: float = 5e-4
) -> tuple[float, tuple[int, int]]:
    """Smallest distance (m) between two different wire paths, and which pair.

    The paths are sampled every ``step``, the closest samples on different paths within
    ``search_radius`` are found with a KD-tree, and the closest pair is then refined by
    resampling both paths 25 times finer near that spot (accurate to about
    ``step / 50``). Returns ``(inf, (-1, -1))`` if no two paths come within
    ``search_radius``.
    """
    from scipy.spatial import cKDTree

    pts, ids = _densify(contours, step)
    k = min(len(pts), 2 * int(np.ceil(search_radius / step)) + 4)
    d, j = cKDTree(pts).query(pts, k=k, distance_upper_bound=search_radius)
    valid = np.isfinite(d)
    other = np.zeros_like(valid)
    other[valid] = ids[j[valid]] != np.repeat(ids[:, None], k, axis=1)[valid]
    d = np.where(other, d, np.inf)
    if not np.isfinite(d).any():
        return np.inf, (-1, -1)
    i, col = np.unravel_index(np.argmin(d), d.shape)
    a, b = int(ids[i]), int(ids[j[i, col]])
    near = pts[i]
    fine = []
    for w in (a, b):
        q, _ = _densify([contours[w]], step / 25)
        fine.append(q[np.linalg.norm(q - near, axis=1) < 4 * step + d[i, col]])
    best = float(cKDTree(fine[1]).query(fine[0])[0].min())
    return min(best, float(d[i, col])), (min(a, b), max(a, b))


def best_level_offset(
    mesh: CoilMesh,
    psi: np.ndarray,
    n: int,
    *,
    mode: str = "matlab",
    candidates=None,
    search_radius: float = 1e-2,
    step: float = 5e-4,
) -> tuple[float, float]:
    """The level offset (see :func:`contour_levels`) whose wires are farthest apart.

    A spacing cap on the stream function (``StreamFunctionDesign.solve_min_spacing``)
    bounds the distance between *neighbouring* levels. Near a saddle of ψ, two branches
    of the *same* level come close where the current density vanishes, and no cap on
    the gradient can keep them apart; shifting all levels a little moves them off the
    saddle value. Returns ``(offset, min_wire_spacing)`` for the best candidate.
    """
    if candidates is None:
        candidates = np.linspace(-0.45, 0.45, 19)
    best = (0.0, -np.inf)
    for off in candidates:
        cs = isocontours(mesh, psi, contour_levels(psi, n, mode, float(off)))
        d, _ = min_wire_spacing(cs, search_radius=search_radius, step=step)
        if d > best[1] + 1e-9 or (abs(d - best[1]) <= 1e-9 and abs(off) < abs(best[0])):
            best = (float(off), float(d))
    return best
