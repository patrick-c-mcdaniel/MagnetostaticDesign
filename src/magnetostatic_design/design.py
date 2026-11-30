"""Continuous B0 magnet-array design (plan steps S3.1, S3.2).

The design variables are the blocks' **dipole moment vectors**, as in the MATLAB
optimizer (``optrun_jotunn_190528_v03_solload_run*.m``). A block's y-size follows from
the moment's magnitude (x and z edges are fixed), its orientation (θ, φ) from the
moment's direction, and ψ (the rotation about the magnetization axis) is held fixed.
Mirror symmetry about y = 0 reduces the variables (``MirrorSymmetry``).

Problem (``MagnetArrayProblem``), on target points (normally the ROI surface):

* minimize the range of |B| (max - min), as ``cost_Buniform_nomean.m``;
* subject to mean |B| >= ``mean_field_min`` (``nlcon_Bmin.m``) and
  |m_i| <= ``max_moment[i]`` (``nlcon_Mmax_vec.m``).

``optimize`` solves it with scipy, using a smooth epigraph form of the range
(``lo <= |B_i| <= hi``, minimize ``hi - lo``) and exact Jacobians.
"""

from __future__ import annotations

import time
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, NonlinearConstraint, minimize

from magnetostatic_design.geometry import MU0, BlockArray
from magnetostatic_design.library import BlockLibrary
from magnetostatic_design.multipole import field_matrices, rotation_matrix_zyz

__all__ = [
    "MagnetArrayProblem",
    "MirrorSymmetry",
    "OptimizationLog",
    "blocks_from_moments",
    "moments_to_sizes_angles",
    "optimize",
    "optimize_with_full_solve",
    "refine_rounded",
    "shrink_to_feasible",
]


# ----------------------------------------------------------------------------- symmetry


@dataclass(frozen=True)
class MirrorSymmetry:
    """Mirror symmetry about the y = 0 plane (``Mred2Mxyz.m`` / ``Mxyz2Mred.m``).

    ``mid`` blocks lie on the plane and keep only (m_x, m_z); each ``pos`` block has a
    mirror partner ``neg[i]`` with (m_x, -m_y, m_z). The reduced vector is ordered as in
    MATLAB: ``[mx, mz]`` for each mid block, then ``[mx, my, mz]`` for each pos block.
    """

    n_blocks: int
    mid: np.ndarray
    pos: np.ndarray
    neg: np.ndarray

    @classmethod
    def none(cls, n_blocks: int) -> MirrorSymmetry:
        """No symmetry: every block is independent."""
        empty = np.zeros(0, dtype=int)
        return cls(n_blocks, empty, np.arange(n_blocks), empty)

    @property
    def partner(self) -> np.ndarray:
        """Mirror partner of each block (itself for blocks on the plane or without one)."""
        p = np.arange(self.n_blocks)
        if len(self.neg):
            p[self.pos], p[self.neg] = self.neg, self.pos
        return p

    @property
    def n_reduced(self) -> int:
        return 2 * len(self.mid) + 3 * len(self.pos)

    def matrix(self) -> np.ndarray:
        """E (3N, n_reduced) with ``moments.ravel() = E @ x``."""
        e = np.zeros((3 * self.n_blocks, self.n_reduced))
        nm = len(self.mid)
        for k, i in enumerate(self.mid):
            e[3 * i, 2 * k] = 1.0
            e[3 * i + 2, 2 * k + 1] = 1.0
        for k, i in enumerate(self.pos):
            c = 2 * nm + 3 * k
            for a in range(3):
                e[3 * i + a, c + a] = 1.0
        for k, i in enumerate(self.neg):
            c = 2 * nm + 3 * k
            e[3 * i, c] = 1.0
            e[3 * i + 1, c + 1] = -1.0
            e[3 * i + 2, c + 2] = 1.0
        return e

    def expand(self, x: np.ndarray) -> np.ndarray:
        """Reduced vector -> (N, 3) moments."""
        return (self.matrix() @ np.asarray(x, float)).reshape(-1, 3)

    def reduce(self, moments: np.ndarray) -> np.ndarray:
        """(N, 3) moments -> reduced vector (takes the mid and pos blocks' values)."""
        m = np.asarray(moments, float)
        nm = len(self.mid)
        x = np.empty(self.n_reduced)
        x[0 : 2 * nm : 2] = m[self.mid, 0]
        x[1 : 2 * nm : 2] = m[self.mid, 2]
        x[2 * nm :] = m[self.pos].ravel()
        return x


# ------------------------------------------------------------------- moments <-> blocks


def moments_to_sizes_angles(
    moments: np.ndarray, library: BlockLibrary
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Dipole moments (N, 3) -> y-sizes (N,), theta (N,), phi (N,) in radians.

    y = |m| / (Br/mu0 * x_size * z_size), as ``Mxyz_to_sz3tps.m``; theta is measured
    from +z and phi from +x. Zero moments get theta = 0.
    """
    m = np.asarray(moments, float)
    mag = np.linalg.norm(m, axis=1)
    m_per_y = library.material.remanence / MU0 * library.x_size * library.z_size
    with np.errstate(invalid="ignore", divide="ignore"):
        theta = np.where(mag > 0, np.arccos(np.clip(m[:, 2] / mag, -1, 1)), 0.0)
    phi = np.arctan2(m[:, 1], m[:, 0])
    return mag / m_per_y, theta, phi


def blocks_from_moments(
    moments: np.ndarray, positions: np.ndarray, library: BlockLibrary, psi: np.ndarray
) -> BlockArray:
    """A ``BlockArray`` (block-spec conventions) from optimizer moments and psi (rad).

    Uses ``phi_adj = phi + 90°``, ``tht_adj = theta``, ``psi_adj = psi - 90°``
    (``Mred2BSfile.m``).
    """
    y, th, ph = moments_to_sizes_angles(moments, library)
    n = len(y)
    dims = np.column_stack([np.full(n, library.x_size), y, np.full(n, library.z_size)])
    euler = np.degrees(np.column_stack([ph + np.pi / 2, th, np.asarray(psi) - np.pi / 2]))
    return BlockArray(np.asarray(positions, float), dims, euler, library.material)


# ----------------------------------------------------------------------------- problem


@dataclass
class MagnetArrayProblem:
    """B0 array design problem on fixed block positions and target points.

    Parameters
    ----------
    positions : (N, 3) block centers.
    points : (P, 3) target points (e.g. the ROI surface).
    library : block family; its x/z edges are fixed and y follows from |m|.
    max_moment : (N,) largest allowed |m| per block (A m^2).
    mean_field_min : lower bound on mean |B| over the points (T).
    psi : (N,) fixed psi angles (rad, optimizer convention); default 0.
    symmetry : variable reduction; default none.
    degrees : multipole degrees in the field model.
    field_offset : (P, 3) fixed field added to the model (T), e.g. a correction for
        mutual demagnetization from a full solve (``mutual_demag_offset``), or a
        background field. ``Bcomp135_Mred.m`` has the same hook (``Bxyz_off``).
    """

    positions: np.ndarray
    points: np.ndarray
    library: BlockLibrary
    max_moment: np.ndarray
    mean_field_min: float = 0.07
    psi: np.ndarray | None = None
    symmetry: MirrorSymmetry | None = None
    degrees: tuple[int, ...] = (1, 3, 5)
    field_offset: np.ndarray | None = None
    _g: dict = field(default_factory=dict, repr=False)
    _e: np.ndarray | None = field(default=None, repr=False)

    def __post_init__(self):
        self.positions = np.asarray(self.positions, float)
        self.points = np.asarray(self.points, float)
        n = len(self.positions)
        self.max_moment = np.broadcast_to(np.asarray(self.max_moment, float), (n,)).copy()
        self.psi = np.zeros(n) if self.psi is None else np.asarray(self.psi, float)
        if self.symmetry is None:
            self.symmetry = MirrorSymmetry.none(n)
        g = field_matrices(self.points, self.positions, self.degrees)  # (P, 3, C, 2l+1)
        self._g = {l: m.reshape(len(self.points) * 3, -1) for l, m in g.items()}
        self._e = self.symmetry.matrix()

    @property
    def n_blocks(self) -> int:
        return len(self.positions)

    @property
    def n_vars(self) -> int:
        return self.symmetry.n_reduced

    # -- moments of every block as a function of its dipole vector -----------------

    def _multipoles(self, m: np.ndarray) -> dict[int, np.ndarray]:
        """(N, 3) dipole vectors -> global multipole moments, dict l -> (N, 2l+1)."""
        y, th, ph = moments_to_sizes_angles(m, self.library)
        local = self.library.moments(y)
        out = {}
        for l in self.degrees:
            d = rotation_matrix_zyz(l, ph, th, self.psi)
            out[l] = np.einsum("nij,nj->ni", d, local[l])
        return out

    def _multipole_jacobian(self, m: np.ndarray, rel_step: float = 1e-6):
        """d(moments)/d(dipole vector) per block: dict l -> (N, 2l+1, 3), central FD.

        Each block's moments depend only on its own dipole vector, so this is 6
        vectorized evaluations. The step is relative to the block's max moment.
        """
        h = rel_step * self.max_moment
        jac = {l: np.empty((self.n_blocks, 2 * l + 1, 3)) for l in self.degrees}
        for a in range(3):
            mp_, mm_ = m.copy(), m.copy()
            mp_[:, a] += h
            mm_[:, a] -= h
            qp, qm = self._multipoles(mp_), self._multipoles(mm_)
            for l in self.degrees:
                jac[l][:, :, a] = (qp[l] - qm[l]) / (2 * h[:, None])
        return jac

    # -- field --------------------------------------------------------------------

    def moments(self, x: np.ndarray) -> np.ndarray:
        """Reduced vector -> (N, 3) dipole moments."""
        return (self._e @ np.asarray(x, float)).reshape(-1, 3)

    def field(self, x: np.ndarray) -> np.ndarray:
        """B (P, 3) at the target points."""
        q = self._multipoles(self.moments(x))
        b = sum(self._g[l] @ q[l].ravel() for l in self.degrees).reshape(-1, 3)
        return b if self.field_offset is None else b + self.field_offset

    def field_and_jacobian(self, x: np.ndarray):
        """B (P, 3) and dB/dx (P, 3, n_vars)."""
        m = self.moments(x)
        q = self._multipoles(m)
        jq = self._multipole_jacobian(m)
        b = sum(self._g[l] @ q[l].ravel() for l in self.degrees).reshape(-1, 3)
        if self.field_offset is not None:
            b = b + self.field_offset
        p3 = 3 * len(self.points)
        dbdm = np.zeros((p3, self.n_blocks, 3))
        for l in self.degrees:
            g = self._g[l].reshape(p3, self.n_blocks, 2 * l + 1)
            dbdm += np.einsum("pcm,cma->pca", g, jq[l])
        dbdx = dbdm.reshape(p3, -1) @ self._e
        return b, dbdx.reshape(len(self.points), 3, -1)

    def magnitude_and_jacobian(self, x: np.ndarray):
        """|B| (P,) and d|B|/dx (P, n_vars)."""
        b, j = self.field_and_jacobian(x)
        bm = np.linalg.norm(b, axis=1)
        return bm, np.einsum("pk,pkv->pv", b / bm[:, None], j)

    # -- non-overlap ------------------------------------------------------------------

    def neighbor_pairs(self) -> np.ndarray:
        """(K, 2) block pairs close enough to ever touch (centers < sum of half-diagonals)."""
        from scipy.spatial import cKDTree

        reach = np.linalg.norm([self.library.x_size, 0.0254, self.library.z_size]) / 2
        reach = max(reach, np.linalg.norm([self.library.x_size, self.library.z_size]) / 2)
        pairs = cKDTree(self.positions).query_pairs(2 * reach, output_type="ndarray")
        return np.asarray(pairs, dtype=int).reshape(-1, 2)

    def _geometry(self, m: np.ndarray):
        """Rotation matrices (N, 3, 3) and half sizes (N, 3) for dipole vectors m."""
        y, th, ph = moments_to_sizes_angles(m, self.library)
        return _rz_ry_rz(ph, th, self.psi), np.column_stack(
            [
                np.full(len(y), self.library.x_size / 2),
                y / 2,
                np.full(len(y), self.library.z_size / 2),
            ]
        )

    def overlap_gaps(self, x: np.ndarray, pairs: np.ndarray, softness: float = 2e-4):
        """Smooth lower bound on the separation (m) of each block pair (< 0: overlapping).

        The separating-axis gap (the largest, over the 15 candidate axes, of the distance
        between the two boxes' projections) is replaced by a log-sum-exp with width
        ``softness`` minus ``softness * ln 15``. That is smooth and never larger than the
        true gap (it underestimates by at most ``softness * ln 15``, 0.54 mm by default),
        so a design with every smooth gap >= c has every true gap >= c. A sharp max
        (small softness) makes SLSQP stall at infeasible points; the default works well.
        Pass ``softness=1e-9`` for the exact gap.
        """
        rot, half = self._geometry(self.moments(x))
        return _pair_gaps(self.positions, rot, half, pairs, softness)

    def overlap_jacobian(self, x: np.ndarray, pairs: np.ndarray, softness: float = 2e-4):
        """d(gap)/dx (K, n_vars), by central differences on each pair's two blocks."""
        m = self.moments(x)
        rot, half = self._geometry(m)
        h = 1e-6 * self.max_moment
        k = len(pairs)
        jac_full = np.zeros((k, self.n_blocks, 3))
        rows = np.arange(k)
        for side in (0, 1):
            idx = pairs[:, side]
            for a in range(3):
                g = []
                for sgn in (1.0, -1.0):
                    mm = m.copy()
                    mm[:, a] += sgn * h
                    r2, h2 = self._geometry(mm)
                    # perturb only this side's block of each pair
                    rr = np.stack([rot[pairs[:, 0]], rot[pairs[:, 1]]], axis=1)
                    hh = np.stack([half[pairs[:, 0]], half[pairs[:, 1]]], axis=1)
                    rr[:, side], hh[:, side] = r2[idx], h2[idx]
                    g.append(_pair_gaps_explicit(self.positions, rr, hh, pairs, softness))
                jac_full[rows, idx, a] += (g[0] - g[1]) / (2 * h[idx])
        return jac_full.reshape(k, -1) @ self._e

    # -- cost and constraints (MATLAB definitions) -----------------------------------

    def cost(self, x: np.ndarray) -> float:
        """Range of |B| (T), ``cost_Buniform_nomean.m``."""
        bm = np.linalg.norm(self.field(x), axis=1)
        return float(bm.max() - bm.min())

    def constraint_values(self, x: np.ndarray) -> dict[str, np.ndarray]:
        """MATLAB-style constraint values; feasible where all are <= 0.

        ``mean``: mean_field_min - mean|B| (T); ``moment``: |m_i|^2 - max_i^2 (A^2 m^4).
        """
        bm = np.linalg.norm(self.field(x), axis=1)
        m = self.moments(x)
        return {
            "mean": np.array([self.mean_field_min - bm.mean()]),
            "moment": np.sum(m * m, axis=1) - self.max_moment**2,
        }

    def summary(self, x: np.ndarray) -> dict[str, float]:
        bm = np.linalg.norm(self.field(x), axis=1)
        m = np.linalg.norm(self.moments(x), axis=1)
        return {
            "range (mT)": (bm.max() - bm.min()) * 1e3,
            "mean (mT)": bm.mean() * 1e3,
            "range/mean (ppm)": (bm.max() - bm.min()) / bm.mean() * 1e6,
            "max |m|/limit": float(np.max(m / self.max_moment)),
        }

    def blocks(self, x: np.ndarray) -> BlockArray:
        """The design as a ``BlockArray`` (block-spec angle conventions)."""
        return blocks_from_moments(self.moments(x), self.positions, self.library, self.psi)

    def mutual_demag_offset(self, x: np.ndarray, cells_per_block: int = 1) -> np.ndarray:
        """Full solve minus the multipole model at the target points, for design ``x``.

        The difference is mostly the mutual demagnetization that the multipole model
        leaves out. Setting ``field_offset`` to it and re-optimizing makes the model
        exact at ``x`` (see ``optimize_with_full_solve``).
        """
        from magnetostatic_design.fields import compute_field

        saved, self.field_offset = self.field_offset, None
        try:
            model = self.field(x)
        finally:
            self.field_offset = saved
        full = compute_field(self.blocks(x), self.points, cells_per_block=cells_per_block)
        return full - model


def _rz_ry_rz(phi: np.ndarray, theta: np.ndarray, psi: np.ndarray) -> np.ndarray:
    """Rz(phi) Ry(theta) Rz(psi) as (N, 3, 3) arrays."""

    def rz(a):
        c, s = np.cos(a), np.sin(a)
        o, z = np.ones_like(a), np.zeros_like(a)
        return np.stack(
            [np.stack([c, -s, z], -1), np.stack([s, c, z], -1), np.stack([z, z, o], -1)], -2
        )

    c, s = np.cos(theta), np.sin(theta)
    o, z = np.ones_like(theta), np.zeros_like(theta)
    ry = np.stack([np.stack([c, z, s], -1), np.stack([z, o, z], -1), np.stack([-s, z, c], -1)], -2)
    return rz(phi) @ ry @ rz(psi)


def _pair_gaps_explicit(positions, rr, hh, pairs, softness):
    """Soft separating-axis gap for pairs; rr (K, 2, 3, 3), hh (K, 2, 3)."""
    r1, r2 = rr[:, 0], rr[:, 1]
    h1, h2 = hh[:, 0], hh[:, 1]
    t = positions[pairs[:, 1]] - positions[pairs[:, 0]]
    a1 = np.swapaxes(r1, 1, 2)  # rows = box-1 axes
    a2 = np.swapaxes(r2, 1, 2)
    cross = np.cross(a1[:, :, None, :], a2[:, None, :, :]).reshape(-1, 9, 3)
    norm = np.linalg.norm(cross, axis=2, keepdims=True)
    valid = norm[..., 0] > 1e-6
    cross = np.where(valid[..., None], cross / np.where(norm > 1e-6, norm, 1.0), 0.0)
    axes = np.concatenate([a1, a2, cross], axis=1)  # (K, 15, 3)
    proj1 = np.einsum("kj,kaj->ka", h1, np.abs(np.einsum("kij,kaj->kai", a1, axes)))
    proj2 = np.einsum("kj,kaj->ka", h2, np.abs(np.einsum("kij,kaj->kai", a2, axes)))
    gap = np.abs(np.einsum("kj,kaj->ka", t, axes)) - proj1 - proj2
    gap[:, 6:][~valid] = -np.inf
    gmax = gap.max(axis=1, keepdims=True)
    lse = gmax[:, 0] + softness * np.log(np.sum(np.exp((gap - gmax) / softness), axis=1))
    return lse - softness * np.log(gap.shape[1])


def _pair_gaps(positions, rot, half, pairs, softness):
    rr = np.stack([rot[pairs[:, 0]], rot[pairs[:, 1]]], axis=1)
    hh = np.stack([half[pairs[:, 0]], half[pairs[:, 1]]], axis=1)
    return _pair_gaps_explicit(positions, rr, hh, pairs, softness)


# ---------------------------------------------------------------------------- optimizer


@dataclass
class OptimizationLog:
    """Iteration history kept by ``optimize``."""

    iterations: list[int] = field(default_factory=list)
    range_mT: list[float] = field(default_factory=list)
    mean_mT: list[float] = field(default_factory=list)
    seconds: list[float] = field(default_factory=list)


def optimize(
    problem: MagnetArrayProblem,
    x0: np.ndarray,
    *,
    method: str = "SLSQP",
    maxiter: int = 300,
    tol: float = 1e-9,
    callback: Callable[[int, np.ndarray, dict], None] | None = None,
    checkpoint: str | Path | None = None,
    verbose: bool = False,
    clearance: float | None = None,
    gap_softness: float = 1e-4,
    fixed_moment: np.ndarray | None = None,
    restarts: int = 3,
    restart_shrink: float = 0.9,
):
    """Minimize the |B| range subject to the mean-field and moment constraints.

    Epigraph form, in scaled units (x / max moment, B in mT)::

        minimize   hi - lo
        subject to lo <= |B_i| <= hi            for every target point
                   mean |B| >= mean_field_min
                   |m_j| <= max_moment_j        for every block
                   gap(j, k) >= clearance       for neighboring blocks (if clearance
                                                is given): no overlaps

    The gap is the smooth lower bound ``MagnetArrayProblem.overlap_gaps`` with width
    ``gap_softness``, so the true gaps end up at least ``clearance``, and typically about
    ``gap_softness * ln 15`` (0.27 mm by default) more. The constraint works best started
    from a design without overlaps, but SLSQP usually also clears them from a start that
    has some.

    SLSQP can stall at a point that still has overlaps (exit "Positive directional
    derivative for linesearch"; which starts do so differs between platforms). If the
    exact gaps show overlaps at the end, it restarts, up to ``restarts`` times, from that
    point with the overlapping blocks' moments scaled by ``restart_shrink``. Check the
    result with ``buildable.find_intersections`` all the same.

    With ``fixed_moment`` (one magnitude per block, A m^2), every block's |m| is held at
    that value and only the directions change (blocks with 0 stay empty). Use it after
    rounding sizes (``refine_rounded``).

    ``method`` is ``"SLSQP"`` (default) or ``"trust-constr"``. Returns
    ``(x, result, log)`` where ``x`` is the reduced moment vector, ``result`` the
    scipy ``OptimizeResult``, and ``log`` an ``OptimizationLog``. If ``checkpoint`` is
    given, the latest iterate is saved there (``.npz``) after every iteration.
    """
    sym = problem.symmetry
    # scale: every variable by the max moment of the block it belongs to
    scale_full = np.repeat(problem.max_moment, 3)
    e = problem._e
    s = np.array([scale_full[np.flatnonzero(e[:, k])[0]] for k in range(e.shape[1])])
    nv = sym.n_reduced
    to_x = lambda z: z[:nv] * s  # noqa: E731

    # cache the expensive evaluation per z
    cache: dict = {}

    def evaluate(z):
        key = z.tobytes()
        if cache.get("key") != key:
            bm, jb = problem.magnitude_and_jacobian(to_x(z))
            cache.update(key=key, bm=bm * 1e3, jb=jb * 1e3 * s[None, :])
        return cache["bm"], cache["jb"]

    p = len(problem.points)

    def con_band(z):  # >= 0
        bm, _ = evaluate(z)
        lo, hi = z[nv], z[nv + 1]
        return np.concatenate([bm - lo, hi - bm])

    def con_band_jac(z):
        _, jb = evaluate(z)
        jac = np.zeros((2 * p, nv + 2))
        jac[:p, :nv] = jb
        jac[:p, nv] = -1.0
        jac[p:, :nv] = -jb
        jac[p:, nv + 1] = 1.0
        return jac

    def con_mean(z):
        bm, _ = evaluate(z)
        return np.array([bm.mean() - problem.mean_field_min * 1e3])

    def con_mean_jac(z):
        _, jb = evaluate(z)
        return np.concatenate([jb.mean(axis=0), [0.0, 0.0]])[None, :]

    em = e  # (3N, nv)

    if fixed_moment is None:
        keep = np.arange(problem.n_blocks)
        target = np.ones(problem.n_blocks)
    else:
        fm = np.asarray(fixed_moment, float)
        # one equality per mirror pair: duplicates make SLSQP's constraint matrix singular
        own = np.ones(problem.n_blocks, bool)
        own[np.asarray(sym.neg, int)] = False
        keep = np.flatnonzero((fm > 0) & own)
        target = (fm / problem.max_moment) ** 2

    def con_moment(z):  # 1 - |m|^2 / max^2 >= 0  (or target - |m|^2 / max^2 = 0)
        m = (em @ (z[:nv] * s)).reshape(-1, 3) / problem.max_moment[:, None]
        return (target - np.sum(m * m, axis=1))[keep]

    def con_moment_jac(z):
        m = (em @ (z[:nv] * s)).reshape(-1, 3) / problem.max_moment[:, None]
        d = (-2 * m / problem.max_moment[:, None]).reshape(-1)  # d/d(full moments)
        jac = (d[:, None] * em).reshape(problem.n_blocks, 3, nv).sum(axis=1) * s[None, :]
        jac = jac[keep]
        return np.hstack([jac, np.zeros((len(keep), 2))])

    pairs = problem.neighbor_pairs() if clearance is not None else None

    def con_gap(z):  # mm
        return (problem.overlap_gaps(to_x(z), pairs, gap_softness) - clearance) * 1e3

    def con_gap_jac(z):
        j = problem.overlap_jacobian(to_x(z), pairs, gap_softness) * 1e3 * s[None, :]
        return np.hstack([j, np.zeros((len(pairs), 2))])

    def cost(z):
        return z[nv + 1] - z[nv]

    def cost_grad(z):
        g = np.zeros(nv + 2)
        g[nv], g[nv + 1] = -1.0, 1.0
        return g

    x0 = np.asarray(x0, float)
    bm0 = np.linalg.norm(problem.field(x0), axis=1) * 1e3
    z0 = np.concatenate([x0 / s, [bm0.min(), bm0.max()]])
    lb = np.concatenate([-np.ones(nv), [-np.inf, -np.inf]])
    ub = np.concatenate([np.ones(nv), [np.inf, np.inf]])
    if fixed_moment is not None:  # empty blocks: their variables are fixed at 0
        empty = np.flatnonzero(np.asarray(fixed_moment) <= 0)
        rows = (3 * empty[:, None] + np.arange(3)).ravel()
        zero = np.flatnonzero(np.any(e[rows] != 0, axis=0))
        lb[zero], ub[zero], z0[zero] = 0.0, 0.0, 0.0
    kind = "ineq" if fixed_moment is None else "eq"

    log = OptimizationLog()
    t0 = time.perf_counter()
    it = [0]

    def on_iter(zk, *args):
        it[0] += 1
        xk = to_x(zk)
        bm, _ = evaluate(zk)
        log.iterations.append(it[0])
        log.range_mT.append(float(bm.max() - bm.min()))
        log.mean_mT.append(float(bm.mean()))
        log.seconds.append(time.perf_counter() - t0)
        if verbose:
            print(
                f"iter {it[0]:4d}  range {log.range_mT[-1]:.4f} mT  "
                f"mean {log.mean_mT[-1]:.3f} mT  {log.seconds[-1]:.0f} s",
                flush=True,
            )
        if checkpoint is not None:
            np.savez(checkpoint, x=xk, iteration=it[0])
        if callback is not None:
            callback(it[0], xk, problem.summary(xk))

    if method.upper() == "SLSQP":
        cons = [
            {"type": "ineq", "fun": con_band, "jac": con_band_jac},
            {"type": "ineq", "fun": con_mean, "jac": con_mean_jac},
            {"type": kind, "fun": con_moment, "jac": con_moment_jac},
        ]
        if pairs is not None:
            cons.append({"type": "ineq", "fun": con_gap, "jac": con_gap_jac})
        for attempt in range(restarts + 1):
            res = minimize(
                cost, z0, jac=cost_grad, method="SLSQP", bounds=Bounds(lb, ub),
                constraints=cons, callback=on_iter,
                options={"maxiter": maxiter, "ftol": tol},
            )  # fmt: skip
            if pairs is None or attempt == restarts:
                break
            gaps = problem.overlap_gaps(to_x(res.x), pairs, softness=1e-9)
            if gaps.min() >= clearance:
                break
            # SLSQP stalled with overlaps left: restart from there, with the overlapping
            # blocks shrunk a little (unless their sizes are fixed)
            z0 = res.x.copy()
            if fixed_moment is None:
                bad = np.unique(pairs[gaps < clearance])
                rows = (3 * bad[:, None] + np.arange(3)).ravel()
                z0[np.flatnonzero(np.any(e[rows] != 0, axis=0))] *= restart_shrink
            bm, _ = evaluate(z0)
            z0[nv], z0[nv + 1] = bm.min(), bm.max()
            if verbose:
                print(f"restart {attempt + 1}: {int(np.sum(gaps < clearance))} pairs too close")
    elif method == "trust-constr":
        cons = [
            NonlinearConstraint(con_band, 0, np.inf, jac=con_band_jac),
            NonlinearConstraint(con_mean, 0, np.inf, jac=con_mean_jac),
            NonlinearConstraint(con_moment, 0, np.inf if kind == "ineq" else 0, jac=con_moment_jac),
        ]
        if pairs is not None:
            cons.append(NonlinearConstraint(con_gap, 0, np.inf, jac=con_gap_jac))
        res = minimize(
            cost, z0, jac=cost_grad, hess=lambda z: np.zeros((nv + 2, nv + 2)),
            method="trust-constr", bounds=Bounds(lb, ub), constraints=cons,
            callback=lambda zk, state: on_iter(zk),
            options={"maxiter": maxiter, "gtol": tol, "xtol": tol},
        )  # fmt: skip
    else:
        raise ValueError(f"unknown method {method!r}")
    return to_x(res.x), res, log


def shrink_to_feasible(
    problem: MagnetArrayProblem,
    x: np.ndarray,
    clearance: float = 0.0,
    factor: float = 0.95,
    max_steps: int = 200,
) -> np.ndarray:
    """Shrink overlapping blocks (both of each pair) until no pair is closer than clearance.

    Gives the optimizer a feasible starting point for the no-overlap constraint, which
    SLSQP needs: started from an overlapping design, it tends to stall.
    """
    x = np.asarray(x, float).copy()
    pairs = problem.neighbor_pairs()
    e = problem._e
    for _ in range(max_steps):
        bad = pairs[problem.overlap_gaps(x, pairs, softness=1e-9) < clearance]
        if len(bad) == 0:
            return x
        blocks = np.unique(bad)
        rows = (3 * blocks[:, None] + np.arange(3)).ravel()
        cols = np.flatnonzero(np.any(e[rows] != 0, axis=0))
        x[cols] *= factor
    raise RuntimeError("could not remove all overlaps by shrinking blocks")


def optimize_with_full_solve(
    problem: MagnetArrayProblem,
    x0: np.ndarray,
    *,
    rounds: int = 3,
    verbose: bool = False,
    **kwargs,
):
    """Alternate multipole-model optimization with full solves (material response).

    Round k: optimize with the current ``field_offset``, then set the offset to (full
    solve - model) at the new design. This brings mutual demagnetization into the
    design loop, which the thesis optimizer left out. Returns ``(x, history)`` where
    history lists, per round, the model and full-solve range and mean (mT).
    """
    from magnetostatic_design.fields import compute_field

    x = np.asarray(x0, float)
    history = []
    for k in range(rounds):
        x, res, _ = optimize(problem, x, **kwargs)
        model = problem.summary(x)
        problem.field_offset = problem.mutual_demag_offset(x)
        full = np.linalg.norm(compute_field(problem.blocks(x), problem.points), axis=1) * 1e3
        row = {
            "round": k + 1,
            "model range (mT)": model["range (mT)"],
            "full range (mT)": float(np.ptp(full)),
            "full mean (mT)": float(full.mean()),
            "iterations": int(res.nit),
        }
        history.append(row)
        if verbose:
            print(row, flush=True)
    return x, history


def refine_rounded(
    problem: MagnetArrayProblem,
    x: np.ndarray,
    levels: np.ndarray,
    *,
    clearance: float | None = 0.0,
    full_solve_rounds: int = 1,
    verbose: bool = False,
    **kwargs,
):
    """Round block sizes to ``levels``, then re-optimize the block directions.

    Rounding alone costs a lot of homogeneity (the thesis went from 0.76 to 1.02 mT),
    and rounding up can push blocks into their neighbors. Here every block keeps its
    rounded size (``fixed_moment``) while the optimizer turns the blocks to recover the
    field and, with ``clearance``, to clear the overlaps. Runs ``full_solve_rounds``
    rounds of ``optimize_with_full_solve`` (0: model only).

    Blocks that nearest-rounding pushes into a neighbor are rounded down instead (with
    their mirror partners), which gives the optimizer a start with few overlaps.

    Returns ``(x, info, history)``: the refined variables, the rounding summary (as
    ``buildable.round_sizes``, plus ``n_rounded_down_for_overlaps``), and the per-round
    history.
    """
    from magnetostatic_design.buildable import find_intersections, round_sizes

    blocks = problem.blocks(x)
    rounded, info = round_sizes(blocks, levels)
    # blocks rounded up into a neighbor go to the next size down instead (with their
    # mirror partners), so that the optimizer starts from a design with few overlaps
    lv = np.sort(np.asarray(levels, float))
    sym = problem.symmetry
    partner = sym.partner
    y_cont = blocks.dimensions[:, 1]
    nearest = rounded.dimensions[:, 1].copy()
    for _ in range(len(lv)):
        d = rounded.dimensions.copy()
        clash = {int(b) for pair in find_intersections(rounded) for b in pair}
        up = [b for b in clash if d[b, 1] > y_cont[b] + 1e-12]
        if not up:
            break
        for b in up:
            for k in {b, int(partner[b])}:
                d[k, 1] = lv[max(np.searchsorted(lv, d[k, 1]) - 1, 0)]
        rounded = rounded.with_dimensions(d)
    err = rounded.dimensions[:, 1] - y_cont
    info = {
        **info,
        "rms_error_m": float(np.sqrt(np.mean(err**2))),
        "max_error_m": float(np.abs(err).max()),
        "n_rounded_down_for_overlaps": int(np.sum(rounded.dimensions[:, 1] < nearest)),
    }
    lib = problem.library
    fixed = rounded.dimensions[:, 1] * lib.material.remanence / MU0 * lib.x_size * lib.z_size
    m = problem.moments(x)
    mag = np.linalg.norm(m, axis=1)
    scale = np.where(mag > 0, fixed / np.where(mag > 0, mag, 1.0), 0.0)
    x0 = problem.symmetry.reduce(m * scale[:, None])
    kw = {"clearance": clearance, "fixed_moment": fixed, **kwargs}
    if full_solve_rounds:
        xr, hist = optimize_with_full_solve(
            problem, x0, rounds=full_solve_rounds, verbose=verbose, **kw
        )
    else:
        xr, res, _ = optimize(problem, x0, verbose=verbose, **kw)
        hist = [{"round": 0, "model range (mT)": problem.summary(xr)["range (mT)"],
                 "iterations": int(res.nit)}]  # fmt: skip
    return xr, info, hist
