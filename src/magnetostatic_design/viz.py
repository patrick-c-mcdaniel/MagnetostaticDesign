"""Plotting helpers: slice mosaics of field maps, Python-vs-reference comparisons, 3D views.

All 2D plots use matplotlib and return the ``Figure`` so callers can save or tweak it.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from magnetostatic_design.geometry import ROI, BlockArray

__all__ = ["plot_blocks_3d", "plot_comparison", "plot_slices"]

_AXES = {"x": 0, "y": 1, "z": 2}


def _slice_indices(roi: ROI, axis: int, n: int) -> np.ndarray:
    occupied = np.flatnonzero(roi.mask.any(axis=tuple(a for a in range(3) if a != axis)))
    if occupied.size == 0:
        raise ValueError("ROI mask is empty")
    return np.unique(np.linspace(occupied[0], occupied[-1], n).round().astype(int))


def _take(vol: np.ndarray, axis: int, k: int) -> np.ndarray:
    sl = np.take(vol, k, axis=axis)
    return sl.T  # rows = second remaining axis, for imshow(origin="lower")


def plot_slices(
    roi: ROI,
    values: np.ndarray,
    *,
    axis: str = "z",
    n_slices: int = 8,
    cmap: str = "viridis",
    vmin: float | None = None,
    vmax: float | None = None,
    label: str = "",
    title: str = "",
    ncols: int = 4,
):
    """Mosaic of 2D slices through per-point ``values`` (shape (M,)) on the ROI grid.

    Voxels outside the ROI are left blank.
    """
    ax_i = _AXES[axis]
    vol = roi.to_volume(values)
    ks = _slice_indices(roi, ax_i, n_slices)
    coords = (roi.grid_x, roi.grid_y, roi.grid_z)
    other = [a for a in range(3) if a != ax_i]
    ext = []
    for a in other:
        c = np.moveaxis(coords[a], a, 0)[:, 0, 0] * 1e3
        ext += [c.min(), c.max()]
    vmin = np.nanmin(vol) if vmin is None else vmin
    vmax = np.nanmax(vol) if vmax is None else vmax
    nrows = int(np.ceil(len(ks) / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(2.6 * ncols, 2.6 * nrows), squeeze=False)
    names = "xyz"
    for ax, k in zip(axs.flat, ks, strict=False):
        im = ax.imshow(
            _take(vol, ax_i, k), origin="lower", extent=ext, cmap=cmap, vmin=vmin, vmax=vmax
        )
        pos = np.take(coords[ax_i], k, axis=ax_i).flat[0] * 1e3
        ax.set_title(f"{axis} = {pos:.0f} mm", fontsize=9)
        ax.set_xlabel(f"{names[other[0]]} (mm)", fontsize=8)
        ax.set_ylabel(f"{names[other[1]]} (mm)", fontsize=8)
        ax.tick_params(labelsize=7)
    for ax in list(axs.flat)[len(ks) :]:
        ax.axis("off")
    fig.colorbar(im, ax=axs, shrink=0.8, label=label)
    if title:
        fig.suptitle(title)
    return fig


def plot_comparison(
    roi: ROI,
    B: np.ndarray,
    B_ref: np.ndarray,
    *,
    axis: str = "z",
    n_slices: int = 4,
    names: tuple[str, str] = ("Python", "COMSOL"),
):
    """Side-by-side |B| maps of ``B`` and ``B_ref``, plus the error ``|B - B_ref| / mean|B_ref|``.

    Rows: |B| (``names[0]``), |B| (``names[1]``), error (%). Columns: slices.
    """
    ax_i = _AXES[axis]
    bm, bm_ref = np.linalg.norm(B, axis=1), np.linalg.norm(B_ref, axis=1)
    err = np.linalg.norm(B - B_ref, axis=1) / bm_ref.mean() * 100
    rows = [
        (roi.to_volume(bm * 1e3), f"|B| {names[0]} (mT)", "viridis"),
        (roi.to_volume(bm_ref * 1e3), f"|B| {names[1]} (mT)", "viridis"),
        (roi.to_volume(err), "vector error (% of mean |B|)", "magma"),
    ]
    ks = _slice_indices(roi, ax_i, n_slices)
    coords = (roi.grid_x, roi.grid_y, roi.grid_z)
    other = [a for a in range(3) if a != ax_i]
    ext = []
    for a in other:
        c = np.moveaxis(coords[a], a, 0)[:, 0, 0] * 1e3
        ext += [c.min(), c.max()]
    vlim = (np.nanmin(rows[1][0]), np.nanmax(rows[1][0]))
    fig, axs = plt.subplots(3, len(ks), figsize=(2.6 * len(ks), 7.8), squeeze=False)
    for r, (vol, lab, cmap) in enumerate(rows):
        lim = vlim if r < 2 else (0, np.nanmax(rows[2][0]))
        for c, k in enumerate(ks):
            ax = axs[r, c]
            im = ax.imshow(
                _take(vol, ax_i, k), origin="lower", extent=ext, cmap=cmap, vmin=lim[0], vmax=lim[1]
            )
            pos = np.take(coords[ax_i], k, axis=ax_i).flat[0] * 1e3
            ax.set_title(f"{axis} = {pos:.0f} mm", fontsize=9)
            ax.tick_params(labelsize=7)
        fig.colorbar(im, ax=axs[r, :], shrink=0.85, label=lab)
    return fig


def plot_blocks_3d(blocks: BlockArray, *, backend: str = "plotly", **kwargs):
    """Interactive 3D view of the blocks, colored by magnetization direction (via magpylib).

    ``backend="plotly"`` gives a rotatable figure in notebooks; ``"matplotlib"`` a static one.
    Extra keyword arguments go to ``magpylib.show``.
    """
    import magpylib as magpy

    from magnetostatic_design.fields import to_magpylib

    col = to_magpylib(blocks)
    return magpy.show(*col.children, backend=backend, return_fig=True, **kwargs)
