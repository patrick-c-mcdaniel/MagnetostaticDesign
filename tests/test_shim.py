"""Helmet shim array: layout, dipole model and the saved thesis shim (plan step S4.2)."""

import magpylib as magpy
import numpy as np
import pytest
from scipy.optimize import lsq_linear

from magnetostatic_design.discrete import DiscreteProblem
from magnetostatic_design.fields import compute_field
from magnetostatic_design.geometry import MU0, Material
from magnetostatic_design.io.reference import load_magnet_roi, load_mat
from magnetostatic_design.shim import (
    INCH,
    dipole_field_matrix,
    effective_remanence,
    helmet_shim_layout,
    shim_blocks,
)

SHIM_DIR = "ExampleScripts/HeadOptimizedShimArray"
#: dipole moment step of the MATLAB options (``M_N45_2x``): N45, 1/4" x 1/8" x 1/8"
M_STEP = 1.38 / MU0 * (1 / 4 * 1 / 8 * 1 / 8) * INCH**3


def test_layout():
    lay = helmet_shim_layout()
    assert len(lay) == 890
    cyl = lay.section == "cylinder"
    assert cyl.sum() == 17 * 28
    np.testing.assert_allclose(np.linalg.norm(lay.directions, axis=1), 1.0, atol=1e-12)
    r = np.linalg.norm(lay.positions, axis=1)
    assert r.min() == pytest.approx(0.15, abs=1e-9)  # nothing inside the shim sphere
    np.testing.assert_allclose(r[~cyl], 0.15, atol=1e-12)
    assert np.all(lay.positions[cyl, 0] > 0) and np.all(lay.positions[~cyl, 0] <= 0)
    np.testing.assert_allclose(np.unique(lay.positions[cyl, 0]), 0.005 + 0.01 * np.arange(17))
    # Halbach cylinder: m = (0, sin 2t, cos 2t) with t = atan2(y, z)
    t = np.arctan2(lay.positions[cyl, 1], lay.positions[cyl, 2])
    np.testing.assert_allclose(
        lay.directions[cyl, 1:], np.column_stack([np.sin(2 * t), np.cos(2 * t)]), atol=1e-12
    )


def test_dipole_matrix_matches_magpylib():
    """A: point-dipole matrix vs magpylib's Dipole (which uses the CODATA mu0: 1e-10 apart)."""
    rng = np.random.default_rng(0)
    pts = rng.uniform(-0.05, 0.05, (20, 3))
    pos = rng.uniform(0.1, 0.2, (4, 3))
    m = rng.normal(size=(4, 3))
    d = dipole_field_matrix(pts, pos)  # (M, 3, N, 3)
    want = sum(magpy.getB(magpy.misc.Dipole(moment=m[j], position=pos[j]), pts) for j in range(4))
    np.testing.assert_allclose(np.einsum("minj,nj->mi", d, m), want, rtol=1e-9)
    u = rng.normal(size=(20, 3))
    np.testing.assert_allclose(
        dipole_field_matrix(pts, pos, m, u).sum(axis=1), np.einsum("mi,mi->m", u, want), rtol=1e-9
    )


def test_shim_blocks_orientation_and_moment():
    lay = helmet_shim_layout()
    h = np.where(np.arange(890) % 3 == 0, 0.0, INCH / 8)
    b = shim_blocks(lay, h)
    assert b.present.sum() == np.count_nonzero(h)
    np.testing.assert_allclose(b.magnetization_directions, lay.directions, atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(b.dipole_moments[b.present], axis=1), 2 * M_STEP)


@pytest.mark.reference
def test_point_dipoles_match_rigid_blocks(ref_root):
    """C: 1/4" x 1/4" x 1/8" shims as point dipoles vs magpylib cuboids, 25 mm and more away."""
    lay = helmet_shim_layout()
    b = shim_blocks(lay, np.full(890, INCH / 8), material=Material(remanence=1.38, mu_r=1.0))
    roi = load_magnet_roi(ref_root)
    pts = np.column_stack([g[roi.roi_surface] for g in (roi.grid_x, roi.grid_y, roi.grid_z)])
    exact = compute_field(b, pts, material_response=False)
    dip = np.einsum("minj,nj->mi", dipole_field_matrix(pts, lay.positions), b.dipole_moments)
    assert np.sqrt(((dip - exact) ** 2).sum() / (exact**2).sum()) < 2e-3


def test_effective_remanence_of_thin_shim():
    """A: a flat block magnetized through its thickness loses Br * chi * N_z / (1 + chi N_z)."""
    f = (
        effective_remanence([[INCH / 4, INCH / 4, INCH / 8], [INCH / 4, INCH / 4, INCH / 16]])
        / 1.38
    )
    assert 0.96 < f[1] < f[0] < 0.98  # thinner block: larger demagnetizing factor
    assert effective_remanence([[INCH, INCH, INCH]], Material(1.38, mu_r=1.0))[0] == pytest.approx(
        1.38
    )


@pytest.mark.reference
def test_saved_thesis_shim_is_reproduced(ref_root):
    """R: the saved best shim field is an exact {0, 1, 2} design over this dipole model.

    ``Bxyz_ShimExampleBest_200626.mat`` holds only the shimmed field, not the design.
    A bounded least-squares fit of the shim field (saved - measured) over the 890 dipole
    columns lands on whole numbers, and that design reproduces the saved field to
    rounding error: the layout, directions, dipole matrix and moment step all match
    MATLAB.
    """
    roi = load_magnet_roi(ref_root)
    mask = roi.roi_surface | roi.roi_surface[:, ::-1, :]
    pts = np.column_stack([g[mask] for g in (roi.grid_x, roi.grid_y, roi.grid_z)])
    meas = np.asarray(load_mat("datafiles/Bxyz_ROI_200110_v01.mat", ref_root)["Bm_ROI_ext_mat"])[
        mask
    ]
    saved = load_mat(f"{SHIM_DIR}/optresults/Bxyz_ShimExampleBest_200626.mat", ref_root)
    best = np.asarray(saved["Bm_ROI_ext_mat"])[mask]
    lay = helmet_shim_layout()
    d = dipole_field_matrix(
        pts, lay.positions, lay.directions, np.tile([0.0, 0.0, 1.0], (len(pts), 1))
    )
    scale = 1.0 / np.abs(best - meas).max()
    fit = lsq_linear(
        d * M_STEP * scale, (best - meas) * scale, bounds=(0, 2), method="bvls", tol=1e-15
    )
    x = np.rint(fit.x).astype(int)
    assert np.abs(fit.x - x).max() < 1e-6
    assert np.bincount(x, minlength=3).tolist() == [506, 3, 381]
    p = DiscreteProblem.from_linear(d, [0.0, M_STEP, 2 * M_STEP], meas, 0.07)
    np.testing.assert_allclose(p.field(x), best, atol=1e-12)
    assert p.cost(x) * 1e3 == pytest.approx(0.7998, abs=1e-4)
    assert np.ptp(meas) * 1e3 == pytest.approx(3.030, abs=1e-3)
