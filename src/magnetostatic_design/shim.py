"""Passive shim arrays of small point-dipole magnets (thesis Section 7.4).

A shim array is a set of candidate positions around the ROI. Each position holds one of
a few discrete block options (for the helmet: empty, a 1/4" x 1/4" x 1/8" N45 block, or
a 1/4" cube), magnetized along a fixed direction. The blocks are small, so each is
modeled as a point dipole (``proc_Dmatrix_L1.m``), and the field they add is projected
onto the direction of the field being shimmed (``ShimPerm_genD_200110_v01.m``). The
design itself is a discrete problem (:mod:`magnetostatic_design.discrete`).

This module has the physics and the helmet layout:

* :func:`dipole_field_matrix`: field of unit point dipoles at the target points;
* :func:`helmet_shim_layout`: the 890 shim positions and Halbach directions of the
  thesis helmet (``ShimPerm_ptsROI_200110_v01.m``);
* :func:`shim_blocks`: a chosen design as a :class:`~magnetostatic_design.geometry.BlockArray`
  for field solves and STL export (``proc_results_200110_v05p3.m``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from magnetostatic_design.geometry import MU0, BlockArray, Material

__all__ = [
    "INCH",
    "ShimLayout",
    "dipole_field_matrix",
    "effective_remanence",
    "helmet_shim_layout",
    "shim_blocks",
]

#: One inch, m.
INCH = 0.0254

# cylinder cross-section of the helmet shim array (``yc1d``, ``zc1d``), m
_YC = 1e-3 * np.array([
    -16.99, -52.63, -80.71, -98.05, -98.05, -114.23, -119.62,
    -119.62, -114.23, -98.05, -98.05, -80.71, -52.63, -16.99,
    16.99, 52.63, 80.71, 98.05, 98.05, 114.23, 119.62,
    119.62, 114.23, 98.05, 98.05, 80.71, 52.63, 16.99,
])  # fmt: skip
_ZC = 1e-3 * np.array([
    139.96, 130.79, 115.60, 96.71, 74.71, 48.44, 19.78,
    -19.78, -48.44, -74.71, -96.71, -115.60, -130.79, -139.96,
    -139.96, -130.79, -115.60, -96.71, -74.71, -48.44, -19.78,
    19.78, 48.44, 74.71, 96.71, 115.60, 130.79, 139.96,
])  # fmt: skip


def dipole_field_matrix(
    points: np.ndarray,
    positions: np.ndarray,
    directions: np.ndarray | None = None,
    field_directions: np.ndarray | None = None,
) -> np.ndarray:
    """Field at ``points`` of unit point dipoles (1 A m^2) at ``positions``, in T.

    ``B(r) = mu0/(4 pi) (3 r_hat (r_hat . m) - m) / |r|^3`` with ``r = point - position``
    (``proc_Dmatrix_L1.m``).

    Parameters
    ----------
    points : (M, 3) array, m
    positions : (N, 3) array, m
    directions : (N, 3) array, optional
        Dipole directions (``mx_ba, my_ba, mz_ba``; not normalized here). Without them
        the result has one column per dipole component.
    field_directions : (M, 3) array, optional
        Unit vectors to project the field onto at each point (the ``Rb`` matrix of
        ``ShimPerm_genD``: the direction of the field being shimmed).

    Returns
    -------
    Shape ``(M, [3,] N, [3])``: the point axis, the field component (dropped when
    ``field_directions`` is given), the dipole axis and the dipole component (dropped
    when ``directions`` is given).
    """
    r = np.asarray(points, float)[:, None, :] - np.asarray(positions, float)[None, :, :]
    dist = np.linalg.norm(r, axis=-1)
    k = MU0 / (4 * np.pi)
    # D[m, i, n, j] = k (3 r_i r_j / d^5 - delta_ij / d^3)
    d = 3.0 * r[:, None, :, :] * np.moveaxis(r, -1, 1)[..., None] / dist[:, None, :, None] ** 5
    d[:, [0, 1, 2], :, [0, 1, 2]] -= (1.0 / dist**3)[None]
    d *= k
    if directions is not None:
        d = np.einsum("mink,nk->min", d, np.asarray(directions, float))
    if field_directions is not None:
        d = np.einsum("mi,mi...->m...", np.asarray(field_directions, float), d)
    return d


@dataclass(frozen=True)
class ShimLayout:
    """Candidate shim positions and their fixed magnetization directions.

    Attributes
    ----------
    positions : (N, 3) array, m
    directions : (N, 3) array
        Unit magnetization directions (the Halbach pattern of the main magnet).
    section : (N,) array of str
        ``"cylinder"`` or ``"sphere"``.
    """

    positions: np.ndarray
    directions: np.ndarray
    section: np.ndarray

    def __len__(self) -> int:
        return self.positions.shape[0]


def helmet_shim_layout(
    spacing: float = 0.01, x_max: float = 0.170, radius: float = 0.15
) -> ShimLayout:
    """Shim positions of the thesis helmet (``ShimPerm_ptsROI_200110_v01.m``), N = 890.

    The array has two sections, in this order:

    * **cylinder** (x > 0, the open end of the helmet): 28 angular positions around x
      (the fixed ``yc1d``/``zc1d`` cross-section, radius about 140 mm) at x = 165, 155,
      ..., 5 mm. Points inside the sphere of ``radius`` are pulled in onto it. The
      MATLAB loops are column-major, so x varies fastest.
    * **sphere** (x < 0, the closed end): rings at the first 14 angles of the
      cross-section, each holding as many positions as fit at ``spacing`` along the
      half circle.

    Directions follow a Halbach cylinder ``(0, sin 2t, cos 2t)`` and a Halbach sphere
    ``(sin 2t cos p, sin 2t sin p, cos 2t)``, with t the angle from +z in the yz plane.
    """
    t_c = np.arctan2(_YC, _ZC)
    n_yz = _YC.size
    n_x = int(np.floor(x_max / spacing))
    step = x_max / n_x
    xc = x_max - step / 2 - step * np.arange(n_x)

    # cylinder: (n_x, n_yz) grids flattened in Fortran order (x fastest), as ndgrid(:)
    x2, t2 = np.meshgrid(xc, t_c, indexing="ij")
    y2 = np.broadcast_to(_YC, x2.shape).copy()
    z2 = np.broadcast_to(_ZC, x2.shape).copy()
    inside = x2**2 + y2**2 + z2**2 < radius**2
    r_yz = np.sqrt(radius**2 - x2[inside] ** 2)
    y2[inside] = r_yz * np.sin(t2[inside])
    z2[inside] = r_yz * np.cos(t2[inside])
    cyl = np.column_stack([a.ravel(order="F") for a in (x2, y2, z2)])
    t_flat = t2.ravel(order="F")
    cyl_dir = np.column_stack([np.zeros_like(t_flat), np.sin(2 * t_flat), np.cos(2 * t_flat)])

    # sphere: rings at the first half of the cross-section angles
    ts, ps = [], []
    for t in t_c[: n_yz // 2]:
        n = int(np.floor(np.pi * abs(np.sin(t)) * radius / spacing))
        dp = np.pi / n
        ts.append(np.full(n, t))
        ps.append(-np.pi / 2 + dp / 2 + dp * np.arange(n))
    t_s, p_s = np.concatenate(ts), np.concatenate(ps)
    sph = radius * np.column_stack(
        [np.cos(p_s) * np.sin(t_s), np.sin(p_s) * np.sin(t_s), np.cos(t_s)]
    )
    sph_dir = np.column_stack(
        [np.sin(2 * t_s) * np.cos(p_s), np.sin(2 * t_s) * np.sin(p_s), np.cos(2 * t_s)]
    )
    section = np.array(["cylinder"] * len(cyl) + ["sphere"] * len(sph))
    return ShimLayout(np.vstack([cyl, sph]), np.vstack([cyl_dir, sph_dir]), section)


def effective_remanence(dimensions: np.ndarray, material: Material | None = None) -> np.ndarray:
    """Remanence a block keeps after its own demagnetization, for each block size, T.

    Each (3,) row of ``dimensions`` (local x, y, z; magnetized along z) is solved on its
    own with the material response (one cell, ``fields.solve``). A point-dipole model
    with moment ``effective_remanence / mu0 * volume`` then matches the solved block's
    far field. For the 1/4" x 1/4" x 1/8" N45 shim (mu_r = 1.05) the factor is about
    0.971. Interactions between blocks and with the main magnet's field are left out.
    """
    from magnetostatic_design.fields import solve

    material = material or Material(remanence=1.38, name="NdFeB N45")
    dims = np.atleast_2d(np.asarray(dimensions, float))
    out = np.empty(len(dims))
    for i, d in enumerate(dims):
        block = BlockArray(np.zeros((1, 3)), d[None, :], np.zeros((1, 3)), material)
        (cell,) = solve(block).children
        out[i] = float(np.linalg.norm(cell.polarization))
    return out


def shim_blocks(
    layout: ShimLayout,
    heights: np.ndarray,
    *,
    footprint: tuple[float, float] = (INCH / 4, INCH / 4),
    material: Material | None = None,
    psi_deg: float = 0.0,
) -> BlockArray:
    """Shim design as cuboid blocks: a ``footprint`` square, ``heights[i]`` along the magnetization.

    A height of 0 is an empty position (absent block). The block's local z axis is the
    shim direction; ``psi_deg`` rotates the footprint about it (``proc_results_200110``
    uses ψ = 0 in the optimizer convention).
    """
    d = np.asarray(layout.directions, float)
    d = d / np.linalg.norm(d, axis=1, keepdims=True)
    theta = np.degrees(np.arccos(np.clip(d[:, 2], -1, 1)))
    phi = np.degrees(np.arctan2(d[:, 1], d[:, 0]))
    # R = Rz(phi_adj) Rx(theta) Rz(psi_adj) maps local z to
    # (sin(phi_adj) sin(theta), -cos(phi_adj) sin(theta), cos(theta)): phi_adj = phi + 90
    euler = np.column_stack([phi + 90.0, theta, np.full(len(d), psi_deg - 90.0)])
    heights = np.asarray(heights, float)
    dims = np.column_stack(
        [np.full_like(heights, footprint[0]), np.full_like(heights, footprint[1]), heights]
    )
    dims[heights <= 0] = 0.0
    return BlockArray(
        layout.positions, dims, euler, material or Material(remanence=1.38, name="NdFeB N45")
    )
