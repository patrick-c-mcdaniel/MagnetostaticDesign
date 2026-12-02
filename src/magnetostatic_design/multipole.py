"""Real spherical harmonics, multipole moments and multipole fields (plan steps S2.1, S2.2).

Conventions (they follow the MATLAB code and thesis §3.4):

* **Real spherical harmonics** ``Y_lm``, orthonormal on the unit sphere, without the
  Condon-Shortley phase: ``m > 0`` uses ``cos(m phi)``, ``m < 0`` uses ``sin(|m| phi)``.
  This is ``harmonicY_real.m``. Coefficient vectors of degree ``l`` are ordered
  ``m = -l, ..., l`` (length ``2l + 1``), as in the MATLAB ``M3``/``M5`` vectors.
* **Multipole moments** of a magnetic charge density ``rho = -div M`` about an origin::

      q_lm = sqrt(4 pi / (2l + 1)) * integral rho(r) r^l Y_lm(r) dV       [A m^(l+1)]

  With this normalization the degree-1 moments are the dipole moment components:
  ``(q_1,-1, q_10, q_11) = (m_y, m_z, m_x)`` (``procComsol_all_190311_Mz.m``).
* **Field** of moments ``q_lm`` at the origin, outside the sources::

      B(r) = mu0 / (4 pi) * sqrt(4 pi / (2l + 1)) * q_lm * (-grad)[Y_lm(r) / r^(l+1)]

  which is what ``proc_Dmatrix_L{1,3,5}.m`` tabulate.
* **Rotations**: ``rotation_matrix(l, R)`` returns ``D`` such that the moments of the
  rotated source ``x -> R x`` are ``D @ q``.
"""

from __future__ import annotations

from math import factorial, pi, sqrt

import numpy as np

from magnetostatic_design.geometry import MU0

__all__ = [
    "dipole_to_sh",
    "field_matrices",
    "field_matrix",
    "irregular_solid_harmonics_grad",
    "multipole_field",
    "n_coefficients",
    "real_sph_harm",
    "rotation_matrix",
    "rotation_matrix_zyz",
    "rotation_z",
    "sh_to_dipole",
    "solid_harmonics",
    "uniform_cuboid_moments",
]


def n_coefficients(l: int) -> int:
    """Number of coefficients of degree ``l`` (``2l + 1``)."""
    return 2 * l + 1


def _norm(l: int, m: int) -> float:
    """Normalization of the real harmonic (orthonormal, no Condon-Shortley phase)."""
    am = abs(m)
    n = sqrt((2 * l + 1) / (4 * pi) * factorial(l - am) / factorial(l + am))
    return n if m == 0 else sqrt(2) * n


def _solid(points: np.ndarray, lmax: int, grad: bool):
    """Regular real solid harmonics ``r^l Y_lm`` for l = 0..lmax, with optional gradients.

    Uses the recurrence for ``u_l^m = r^l P_l^m(cos theta) e^{i m phi}`` (no Condon-Shortley
    phase), a polynomial in (x, y, z). Each quantity is carried as a (4, N) complex array
    holding the value and its x, y, z derivatives (forward-mode differentiation).
    Returns a list over l of arrays (..., 2l+1) and, if ``grad``, (..., 2l+1, 3).
    """
    p = np.asarray(points, dtype=float)
    shape = p.shape[:-1]
    q = p.reshape(-1, 3)
    n = q.shape[0]
    x, y, z = q[:, 0], q[:, 1], q[:, 2]
    r2 = x * x + y * y + z * z
    w = x + 1j * y
    k = 4 if grad else 1

    def mul_w(a):
        out = a * w
        if grad:
            out[1] += a[0]
            out[2] += 1j * a[0]
        return out

    def mul_z(a):
        out = a * z
        if grad:
            out[3] += a[0]
        return out

    def mul_r2(a):
        out = a * r2
        if grad:
            out[1:] += 2 * q.T * a[0]
        return out

    u = [[None] * (lmax + 1) for _ in range(lmax + 1)]
    um = np.zeros((k, n), dtype=complex)
    um[0] = 1.0
    for m in range(lmax + 1):
        if m > 0:
            um = (2 * m - 1) * mul_w(um)  # u_m^m = (2m-1)!! w^m
        u[m][m] = um
        if m + 1 <= lmax:
            u[m + 1][m] = (2 * m + 1) * mul_z(um)
        for l in range(m + 2, lmax + 1):
            u[l][m] = ((2 * l - 1) * mul_z(u[l - 1][m]) - (l + m - 1) * mul_r2(u[l - 2][m])) / (
                l - m
            )

    vals, grads = [], []
    for l in range(lmax + 1):
        v = np.empty((2 * l + 1, k, n))
        for m in range(-l, l + 1):
            c = u[l][abs(m)]
            v[m + l] = _norm(l, m) * (c.imag if m < 0 else c.real)
        vals.append(np.moveaxis(v[:, 0], 0, -1).reshape(*shape, 2 * l + 1))
        if grad:
            g = np.transpose(v[:, 1:], (2, 0, 1))  # (N, 2l+1, 3)
            grads.append(g.reshape(*shape, 2 * l + 1, 3))
        else:
            grads.append(None)
    return vals, grads


def solid_harmonics(points: np.ndarray, lmax: int) -> list[np.ndarray]:
    """Regular real solid harmonics ``r^l Y_lm(r)``: list over l = 0..lmax of (..., 2l+1)."""
    return _solid(points, lmax, grad=False)[0]


def real_sph_harm(l: int, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """Real spherical harmonics of degree ``l`` at polar angle ``theta``, azimuth ``phi``.

    Returns (..., 2l+1), ordered m = -l..l.
    """
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    pts = np.stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], axis=-1
    )
    return solid_harmonics(pts, l)[l]


def _irregular_grads(points: np.ndarray, degrees) -> dict[int, np.ndarray]:
    """Gradients of ``Y_lm(r) / r^(l+1)`` for several degrees from one recurrence pass."""
    p = np.asarray(points, dtype=float)
    vals, grads = _solid(p, max(degrees), grad=True)
    r2 = np.sum(p * p, axis=-1)
    out = {}
    for l in degrees:
        reg, dreg = vals[l], grads[l]
        inv = r2 ** (-(2 * l + 1) / 2)  # 1 / r^(2l+1)
        # I = R / r^(2l+1);  grad I = grad R / r^(2l+1) - (2l+1) R r / r^(2l+3)
        out[l] = (
            dreg * inv[..., None, None]
            - (2 * l + 1) * (reg * (inv / r2)[..., None])[..., None] * p[..., None, :]
        )
    return out


def irregular_solid_harmonics_grad(points: np.ndarray, l: int) -> np.ndarray:
    """Gradient of ``Y_lm(r) / r^(l+1)``: array (..., 2l+1, 3)."""
    return _irregular_grads(points, (l,))[l]


def _field_prefactor(l: int) -> float:
    return MU0 / (4 * pi) * sqrt(4 * pi / (2 * l + 1))


def field_matrix(points: np.ndarray, centers: np.ndarray, l: int) -> np.ndarray:
    """Field per unit moment of degree-``l`` multipoles at ``centers``, seen at ``points``.

    Returns G of shape (P, 3, C, 2l+1) with ``B[p] = sum_c G[p, :, c, :] @ q[c]``.
    Memory is P * C * 3 * (2l+1) floats; chunk the points for large problems.
    """
    return field_matrices(points, centers, (l,))[l]


def field_matrices(points: np.ndarray, centers: np.ndarray, degrees) -> dict[int, np.ndarray]:
    """``field_matrix`` for several degrees at once (shares the recurrence)."""
    pts = np.asarray(points, float)
    ctr = np.asarray(centers, float)
    rel = pts[:, None, :] - ctr[None, :, :]  # (P, C, 3)
    grads = _irregular_grads(rel, degrees)  # (P, C, 2l+1, 3)
    return {l: np.moveaxis(-_field_prefactor(l) * g, 3, 1) for l, g in grads.items()}


def multipole_field(
    points: np.ndarray, centers: np.ndarray, moments: dict[int, np.ndarray], chunk: int = 2048
) -> np.ndarray:
    """B (P, 3) at ``points`` from multipoles ``moments[l]`` (C, 2l+1) located at ``centers``."""
    pts = np.asarray(points, float)
    out = np.zeros((pts.shape[0], 3))
    for s in range(0, pts.shape[0], chunk):
        sl = slice(s, s + chunk)
        mats = field_matrices(pts[sl], centers, tuple(moments))
        for l, q in moments.items():
            out[sl] += np.einsum("pkcm,cm->pk", mats[l], q)
    return out


def dipole_to_sh(m_xyz: np.ndarray) -> np.ndarray:
    """Dipole moment (..., 3) as degree-1 coefficients (m_y, m_z, m_x)."""
    m = np.asarray(m_xyz)
    return m[..., [1, 2, 0]]


def sh_to_dipole(q1: np.ndarray) -> np.ndarray:
    """Degree-1 coefficients (..., 3) to the dipole moment (m_x, m_y, m_z)."""
    q = np.asarray(q1)
    return q[..., [2, 0, 1]]


# ----------------------------------------------------------------------------- moments


def _gauss_legendre(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return x / 2, w / 2  # on [-1/2, 1/2]


def uniform_cuboid_moments(
    dimensions: np.ndarray,
    magnetization: np.ndarray,
    lmax: int,
    *,
    centers: np.ndarray | None = None,
    rotations: np.ndarray | None = None,
    origin: np.ndarray | None = None,
    per_cuboid: bool = False,
) -> list[np.ndarray]:
    """Multipole moments of uniformly magnetized cuboids, summed about ``origin``.

    Parameters
    ----------
    dimensions : (N, 3) edge lengths in the cuboids' local frames (m).
    magnetization : (N, 3) magnetization M = J / mu0 in the **global** frame (A/m).
    lmax : highest degree.
    centers : (N, 3) cuboid centers (default: all at the origin).
    rotations : (N, 3, 3) local-to-global rotation matrices (default: identity).
    origin : expansion point (default: 0).

    Returns
    -------
    list
        Over l = 0..lmax, (2l+1,) arrays, or (N, 2l+1) arrays (one row per cuboid) if
        ``per_cuboid``.

    Notes
    -----
    The moments are exact: they integrate the surface charge ``M . n`` over each face
    with Gauss-Legendre quadrature, which is exact for the degree-l polynomials
    ``r^l Y_lm``.
    """
    dims = np.atleast_2d(np.asarray(dimensions, float))
    mag = np.atleast_2d(np.asarray(magnetization, float))
    n = dims.shape[0]
    ctr = np.zeros((n, 3)) if centers is None else np.atleast_2d(np.asarray(centers, float))
    rot = np.broadcast_to(np.eye(3), (n, 3, 3)) if rotations is None else np.asarray(rotations)
    org = np.zeros(3) if origin is None else np.asarray(origin, float)
    gx, gw = _gauss_legendre(max(1, (lmax + 2) // 2 + 1))
    s, t = np.meshgrid(gx, gx, indexing="ij")
    ww = np.outer(gw, gw).ravel()
    s, t = s.ravel(), t.ravel()
    out = [np.zeros((n, 2 * l + 1)) for l in range(lmax + 1)]
    for axis in range(3):
        a1, a2 = [a for a in range(3) if a != axis]
        for sign in (-1.0, 1.0):
            # local face points (N, K, 3)
            loc = np.zeros((n, s.size, 3))
            loc[:, :, axis] = sign * dims[:, axis, None] / 2
            loc[:, :, a1] = s[None, :] * dims[:, a1, None]
            loc[:, :, a2] = t[None, :] * dims[:, a2, None]
            glob = np.einsum("nij,nkj->nki", rot, loc) + ctr[:, None, :] - org
            normal = sign * rot[:, :, axis]  # (N, 3) global outward normal
            sigma = np.sum(mag * normal, axis=1)  # (N,)
            area = dims[:, a1] * dims[:, a2]
            sh = solid_harmonics(glob, lmax)
            for l in range(lmax + 1):
                out[l] += np.einsum("n,k,nkm->nm", sigma * area, ww, sh[l])
    if not per_cuboid:
        out = [q.sum(axis=0) for q in out]
    return [sqrt(4 * pi / (2 * l + 1)) * q for l, q in enumerate(out)]


# --------------------------------------------------------------------------- rotations


def rotation_matrix(l: int, R: np.ndarray) -> np.ndarray:
    """Real-SH rotation matrix ``D`` (2l+1, 2l+1) for an orthogonal 3x3 matrix ``R``.

    If a source with moments ``q`` is transformed by ``x -> R x``, its moments become
    ``D @ q``. Computed by least squares on sample points (exact to rounding).
    """
    R = np.asarray(R, float)
    rng = np.random.default_rng(12345)
    pts = rng.normal(size=(4 * (2 * l + 1), 3))
    a = solid_harmonics(pts, l)[l]  # Y(x)
    b = solid_harmonics(pts @ R, l)[l]  # Y(R^T x)  (row-vector convention)
    # moments of rotated source: q'_m = integral rho(R^T x) Y_m(x) = integral rho(y) Y_m(R y)
    # f(R^T x) = sum_m q_m Y_m(R^T x); want coefficients c with sum_m c_m Y_m(x) = f(R^T x).
    # Orthonormal basis: Y(R^T x) = Y(x) @ D  =>  c = D @ q.
    d, *_ = np.linalg.lstsq(a, b, rcond=None)
    return d


def rotation_z(l: int, angle: np.ndarray) -> np.ndarray:
    """Rotation by ``angle`` (rad) about +z for degree ``l``: (..., 2l+1, 2l+1).

    Vectorized over ``angle``. Equals MATLAB's ``Xsh3``/``Xsh5`` for l = 3, 5.
    """
    a = np.asarray(angle, float)
    out = np.zeros((*a.shape, 2 * l + 1, 2 * l + 1))
    out[..., l, l] = 1.0
    for m in range(1, l + 1):
        c, s = np.cos(m * a), np.sin(m * a)
        out[..., l + m, l + m] = c
        out[..., l - m, l - m] = c
        out[..., l - m, l + m] = s
        out[..., l + m, l - m] = -s
    return out


_J_CACHE: dict[int, np.ndarray] = {}


def _j_matrix(l: int) -> np.ndarray:
    """MATLAB's ``J3``/``J5``: the reflection (x, y, z) -> (x, -z, -y) in real-SH space.

    It is its own inverse, and ``J X(theta) J`` is a rotation by ``theta`` about +y.
    """
    if l not in _J_CACHE:
        swap = np.array([[1.0, 0, 0], [0, 0, -1], [0, -1, 0]])
        _J_CACHE[l] = rotation_matrix(l, swap)
    return _J_CACHE[l]


def rotation_matrix_zyz(
    l: int,
    phi: np.ndarray,
    theta: np.ndarray,
    psi: np.ndarray,
) -> np.ndarray:
    """``D`` for ``R = Rz(phi) Ry(theta) Rz(psi)``, vectorized over the angles (radians).

    Built as ``X(phi) J X(theta) J X(psi)``, the construction in ``Bcomp135_Mred.m``.
    """
    j = _j_matrix(l)
    xp, xt, xs = (rotation_z(l, a) for a in (phi, theta, psi))
    return xp @ j @ xt @ j @ xs
