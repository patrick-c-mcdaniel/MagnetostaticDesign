"""Smoke tests for plotting helpers (plan step S1.4)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np

from magnetostatic_design import viz
from magnetostatic_design.geometry import ROI


def _toy_roi():
    ax = np.linspace(-0.05, 0.05, 11)
    x, y, z = np.meshgrid(ax, ax, ax, indexing="ij")
    return ROI(x, y, z, x**2 + y**2 + z**2 < 0.05**2)


def test_plot_slices_and_comparison(tmp_path):
    roi = _toy_roi()
    B = np.tile([0, 0, 0.07], (roi.n_points, 1)) + 1e-4 * roi.points
    fig = viz.plot_slices(roi, np.linalg.norm(B, axis=1), axis="y", n_slices=5, label="|B|")
    fig.savefig(tmp_path / "slices.png")
    fig = viz.plot_comparison(roi, B, B * 1.001)
    fig.savefig(tmp_path / "cmp.png")
    assert (tmp_path / "cmp.png").stat().st_size > 0


def test_plot_planes(tmp_path):
    import magpylib as magpy

    roi = _toy_roi()
    src = magpy.magnet.Cuboid(polarization=(0, 0, 1), dimension=(0.02, 0.02, 0.02))
    src.position = (0, 0, 0.1)
    fig = viz.plot_planes(src, roi, half_width=0.12, n=21)
    assert len(fig.axes) == 12  # 6 panels + 6 colorbars
    fig.savefig(tmp_path / "planes.png")
