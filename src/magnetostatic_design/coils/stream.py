"""Stream-function boundary-element coil design (plan step S5.2).

The coil's surface current is described by a stream function ψ, linear on each
triangle of a :class:`~magnetostatic_design.coils.mesh.CoilMesh` with values at the
vertices (A). On a triangle with corners (i, j, k) in vertex order and area A, the
surface current density is ``J = Σ ψ_i (r_k - r_j) / (2A)`` (cyclic), i.e. ``grad(ψ) x n``
with the face normal from the vertex order. J is divergence-free by construction, and
current crosses no internal edge, so a design is a set of closed current loops along the
contours of ψ (that is how wires are laid, see :mod:`.contours`).

This is the method of the CoilDesign toolbox the thesis used (G. Bringout, after
Pissanetzky and Poole): the matrices

* ``C`` (``Cn7_par.m``): field at the target points per unit ψ at each vertex,
  ``B = C ψ``, by Gaussian quadrature of the Biot-Savart integral over each triangle;
* ``R`` (``Rmn9.m``): dissipated power ``P = ψᵀ R ψ`` for a sheet of resistivity rho
  and thickness t;

and a Tikhonov-regularized least-squares fit of ``C ψ`` to a target field. The boundary
of the mesh carries no current across it, so ψ is constant along each boundary loop
(``NodeSorting2.m`` / ``Reduce*Matrix*.m``): the first (longest) loop is held at 0, and
every other loop gets one free value (a hole in the surface can carry net current).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from magnetostatic_design.coils.mesh import CoilMesh
from magnetostatic_design.geometry import MU0

__all__ = [
    "Reduction",
    "StreamFunctionDesign",
    "current_density",
    "field_matrix",
    "field_of_stream_function",
    "resistance_matrix",
    "tikhonov",
    "triangle_quadrature",
]


def triangle_quadrature(order: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Barycentric points (n, 3) and weights (n,) (summing to 1) of a triangle rule.

    ``order`` 1: centroid; 2: 3 points (exact for quadratics; the rule of ``Cn7``);
    5: 7-point Radon rule.
    """
    if order == 1:
        return np.array([[1 / 3, 1 / 3, 1 / 3]]), np.array([1.0])
    if order == 2:
        a, b = 2 / 3, 1 / 6
        return np.array([[a, b, b], [b, a, b], [b, b, a]]), np.full(3, 1 / 3)
    if order == 5:
        s15 = np.sqrt(15)
        a1, b1 = (6 - s15) / 21, (9 + 2 * s15) / 21
        a2, b2 = (6 + s15) / 21, (9 - 2 * s15) / 21
        w1, w2 = (155 - s15) / 1200, (155 + s15) / 1200
        pts = [[1 / 3] * 3, [a1, a1, b1], [a1, b1, a1], [b1, a1, a1],
               [a2, a2, b2], [a2, b2, a2], [b2, a2, a2]]  # fmt: skip
        return np.array(pts), np.array([9 / 40, w1, w1, w1, w2, w2, w2])
    raise ValueError("order must be 1, 2 or 5")


def _edge_vectors(mesh: CoilMesh) -> np.ndarray:
    """(F, 3, 3): for each face and local corner i, ``(r_k - r_j) / (2A)``."""
    t = mesh.triangles
    two_a = 2 * mesh.areas[:, None]
    e = np.stack([t[:, 2] - t[:, 1], t[:, 0] - t[:, 2], t[:, 1] - t[:, 0]], axis=1)
    return e / two_a[:, :, None]


def current_density(mesh: CoilMesh, psi: np.ndarray) -> np.ndarray:
    """Surface current density on each face (F, 3), A/m."""
    e = _edge_vectors(mesh)
    return np.einsum("fi,fic->fc", np.asarray(psi, float)[mesh.faces], e)


def _scatter(mesh: CoilMesh) -> list[sp.csr_matrix]:
    """Per local corner i, the (F, N) matrix mapping face values to that corner's vertex."""
    f = mesh.n_faces
    return [
        sp.csr_matrix((np.ones(f), (np.arange(f), mesh.faces[:, i])), shape=(f, mesh.n_vertices))
        for i in range(3)
    ]


def field_matrix(
    mesh: CoilMesh, points: np.ndarray, *, order: int = 2, chunk: int = 256
) -> np.ndarray:
    """``C``: field (T) at ``points`` per ampere of ψ at each vertex, shape (M, 3, N).

    ``B(r) = mu0/4π ∫ J(r') x (r - r') / |r - r'|³ dA'``, with Gaussian quadrature of
    ``order`` on each triangle (``triangle_quadrature``; the MATLAB code uses order 2).
    Points should be at least a triangle size away from the surface.
    """
    pts = np.asarray(points, float)
    bary, w = triangle_quadrature(order)
    qp = np.einsum("qk,fkc->fqc", bary, mesh.triangles)  # (F, Q, 3)
    wa = w[None, :] * mesh.areas[:, None]  # (F, Q)
    e = _edge_vectors(mesh)
    scat = _scatter(mesh)
    out = np.empty((len(pts), 3, mesh.n_vertices))
    k = MU0 / (4 * np.pi)
    for s in range(0, len(pts), chunk):
        p = pts[s : s + chunk]
        d = p[:, None, None, :] - qp[None]  # (P, F, Q, 3)
        g = np.einsum("pfqc,fq->pfc", d / np.linalg.norm(d, axis=-1, keepdims=True) ** 3, wa)
        blk = np.zeros((len(p), 3, mesh.n_vertices))
        for i in range(3):
            x = np.cross(e[None, :, i, :], g)  # (P, F, 3)
            for c in range(3):
                blk[:, c, :] += (scat[i].T @ x[:, :, c].T).T
        out[s : s + chunk] = k * blk
    return out


def field_of_stream_function(
    mesh: CoilMesh, psi: np.ndarray, points: np.ndarray, *, order: int = 5
) -> np.ndarray:
    """Field (M, 3) of a stream function at ``points``."""
    return np.einsum("mcn,n->mc", field_matrix(mesh, points, order=order), np.asarray(psi, float))


def resistance_matrix(mesh: CoilMesh, resistivity: float, thickness: float) -> sp.csr_matrix:
    """``R`` (Ω) with dissipated power ``P = ψᵀ R ψ`` for a sheet (``Rmn9.m``).

    ``R_mn = rho / t Σ_faces A (J_m · J_n)`` with the per-face basis currents of vertices m, n.
    """
    e = _edge_vectors(mesh)
    a = mesh.areas
    rows, cols, vals = [], [], []
    for i in range(3):
        for j in range(3):
            rows.append(mesh.faces[:, i])
            cols.append(mesh.faces[:, j])
            vals.append(a * np.einsum("fc,fc->f", e[:, i], e[:, j]))
    r = sp.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(mesh.n_vertices, mesh.n_vertices),
    )
    return (resistivity / thickness) * r.tocsr()


@dataclass(frozen=True)
class Reduction:
    """Map between reduced variables and vertex values of ψ (boundary conditions).

    ``psi = T @ x``. Interior vertices are free; the vertices of the first boundary loop
    are fixed at 0; the vertices of each further loop share one free value.
    """

    T: sp.csr_matrix

    @classmethod
    def for_mesh(cls, mesh: CoilMesh, *, free_holes: bool = True) -> Reduction:
        loops = mesh.boundary_loops()
        n = mesh.n_vertices
        on_bnd = np.zeros(n, bool)
        for lp in loops:
            on_bnd[lp] = True
        interior = np.flatnonzero(~on_bnd)
        rows = list(interior)
        cols = list(range(len(interior)))
        k = len(interior)
        if free_holes:
            for lp in loops[1:]:
                rows += list(lp)
                cols += [k] * len(lp)
                k += 1
        t = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, k))
        return cls(t)

    @property
    def n_reduced(self) -> int:
        return self.T.shape[1]

    def expand(self, x: np.ndarray) -> np.ndarray:
        return self.T @ x

    def reduce_columns(self, a: np.ndarray) -> np.ndarray:
        """``A @ T`` for a dense matrix with one column per vertex."""
        return np.asarray((self.T.T @ a.T).T)

    def reduce_square(self, m) -> np.ndarray:
        """``Tᵀ M T``."""
        out = self.T.T @ m @ self.T
        return out.toarray() if sp.issparse(out) else np.asarray(out)


def tikhonov(
    a: np.ndarray,
    b: np.ndarray,
    reg: float,
    *,
    penalty: np.ndarray | None = None,
    svd: tuple | None = None,
) -> np.ndarray:
    """Tikhonov-regularized least squares, ``min |A x - b|² + reg² |L x|²``.

    Without ``penalty`` (standard form, ``L = I``) it uses the SVD of ``A`` and the
    filter factors ``s² / (s² + reg²)``, as ``tikhonov.m`` of Hansen's Regularization
    Tools (pass ``svd=(U, s, Vt)`` to reuse a decomposition). With ``penalty`` (a
    symmetric positive semi-definite matrix ``M = LᵀL``, e.g. the resistance matrix) it
    solves the normal equations ``(AᵀA + reg² M) x = Aᵀ b`` (generalized form).
    """
    if penalty is None:
        u, s, vt = svd if svd is not None else np.linalg.svd(a, full_matrices=False)
        f = s / (s**2 + reg**2)
        return vt.T @ (f * (u.T @ b))
    lhs = a.T @ a + reg**2 * (penalty.toarray() if sp.issparse(penalty) else penalty)
    return np.linalg.solve(lhs, a.T @ b)


@dataclass
class StreamFunctionDesign:
    """A stream-function coil problem: mesh, target points and field, and the matrices.

    ``component`` picks the field component(s) the target constrains: ``"x"``, ``"y"``,
    ``"z"`` or ``"xyz"`` (``targetCoil`` in MATLAB: ``dBzdx`` etc. use z). Faces are
    turned to face away from ``center`` first, as the CoilDesign toolbox does
    (``coil.center``); ``center=None`` keeps the mesh's own winding. The stored ``mesh``
    is the oriented one, so use it with the solution.
    """

    mesh: CoilMesh
    points: np.ndarray
    target: np.ndarray
    component: str = "z"
    resistivity: float = 1.68e-8
    thickness: float = 1e-3
    quadrature: int = 2
    free_holes: bool = True
    center: tuple[float, float, float] | None = (0.0, 0.0, 0.0)

    def __post_init__(self) -> None:
        if self.center is not None:
            self.mesh = self.mesh.facing_away_from(np.asarray(self.center, float))
        self.points = np.asarray(self.points, float)
        self.target = np.asarray(self.target, float).ravel()
        self.reduction = Reduction.for_mesh(self.mesh, free_holes=self.free_holes)
        self._C: np.ndarray | None = None
        self._svd: tuple | None = None

    @property
    def C(self) -> np.ndarray:
        """Full field matrix (M, 3, N)."""
        if self._C is None:
            self._C = field_matrix(self.mesh, self.points, order=self.quadrature)
        return self._C

    @property
    def C_target(self) -> np.ndarray:
        """Rows of C for the target component(s), reduced to the free variables."""
        idx = ["xyz".index(c) for c in self.component]
        a = self.C[:, idx, :].transpose(1, 0, 2).reshape(-1, self.mesh.n_vertices)
        return self.reduction.reduce_columns(a)

    @property
    def R(self) -> sp.csr_matrix:
        return resistance_matrix(self.mesh, self.resistivity, self.thickness)

    def solve(self, reg: float, *, penalty: str | None = None) -> np.ndarray:
        """ψ at every vertex for regularization ``reg``.

        ``penalty=None`` is standard Tikhonov (as the thesis runs); ``"resistance"``
        penalizes dissipated power instead (generalized Tikhonov with ``M = R``).
        """
        a = self.C_target
        if penalty is None:
            if self._svd is None:
                self._svd = np.linalg.svd(a, full_matrices=False)
            x = tikhonov(a, self.target, reg, svd=self._svd)
        elif penalty == "resistance":
            x = tikhonov(a, self.target, reg, penalty=self.reduction.reduce_square(self.R))
        else:
            raise ValueError(f"unknown penalty {penalty!r}")
        return self.reduction.expand(x)

    def field(self, psi: np.ndarray) -> np.ndarray:
        """Field (M, 3) of ``psi`` at the target points."""
        return np.einsum("mcn,n->mc", self.C, psi)

    def power(self, psi: np.ndarray) -> float:
        """Dissipated power ``ψᵀ R ψ`` (W) when the stream function carries its own current."""
        return float(psi @ (self.R @ psi))
