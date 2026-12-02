"""Tests for field computation with and without material response (plan steps S1.2, S1.3)."""

import magpylib as magpy
import numpy as np
import pytest

from magnetostatic_design import metrics
from magnetostatic_design.fields import compute_field, solve, to_magpylib
from magnetostatic_design.geometry import ROI, BlockArray, Material
from magnetostatic_design.io import reference as ref

MU0 = 4e-7 * np.pi


def test_rigid_cuboid_far_field_is_dipole():
    b = BlockArray([[0, 0, 0]], [[0.01, 0.01, 0.01]], [[0, 0, 0]], Material(1.4, 1.0))
    p = np.array([[0, 0, 0.5], [0.3, 0.2, 0.1]])
    B = compute_field(b, p, material_response=False)
    m = b.dipole_moments[0]
    r = np.linalg.norm(p, axis=1, keepdims=True)
    rhat = p / r
    Bd = MU0 / (4 * np.pi) * (3 * rhat * (rhat @ m)[:, None] - m) / r**3
    np.testing.assert_allclose(B, Bd, rtol=1e-3)


def test_zero_volume_blocks_skipped():
    b = BlockArray(
        [[0, 0, 0], [1, 0, 0]], [[0.01, 0.01, 0.01], [0.01, 0.0, 0.01]], np.zeros((2, 3))
    )
    assert len(to_magpylib(b).children) == 1


def test_sphere_with_susceptibility_matches_analytic():
    """A linear magnetic sphere: J = Jr / (1 + chi/3), checked through the solver used here."""
    from magpylib_material_response import disable_logging, solve_face_charge

    disable_logging()
    jr, chi, rad = 1.42, 0.05, 0.01
    s = magpy.magnet.Sphere(polarization=(0, 0, jr), diameter=2 * rad)
    s.susceptibility = chi
    solved = solve_face_charge(magpy.Collection(s))
    exact = magpy.magnet.Sphere(polarization=(0, 0, jr / (1 + chi / 3)), diameter=2 * rad)
    p = np.array([[0, 0, 2 * rad], [0.015, 0, 0.01]])
    np.testing.assert_allclose(magpy.getB(solved, p), magpy.getB(exact, p), rtol=1e-3, atol=1e-9)


def test_single_block_demag_reduces_field_and_converges():
    b = BlockArray([[0, 0, 0]], [[0.0254, 0.0127, 0.0254]], [[0, 0, 0]], Material(1.42, 1.05))
    p = np.array([[0, 0, 0.03], [0.03, 0, 0], [0, 0, 0.1]])
    rigid = compute_field(b, p, material_response=False)
    c1 = compute_field(b, p, cells_per_block=1)
    c27 = compute_field(b, p, cells_per_block=27)
    # demagnetization lowers the on-axis field by roughly chi * N (a few percent)
    assert np.linalg.norm(c1[0]) < np.linalg.norm(rigid[0])
    assert 0.005 < 1 - np.linalg.norm(c1[0]) / np.linalg.norm(rigid[0]) < 0.05
    # refining the cells changes the result only slightly
    np.testing.assert_allclose(c27, c1, rtol=5e-3, atol=1e-7)


def test_no_susceptibility_means_rigid():
    b = BlockArray([[0, 0, 0]], [[0.01, 0.01, 0.01]], [[0, 0, 0]], Material(1.2, 1.0))
    assert len(solve(b).children) == 1


@pytest.fixture(scope="module")
def chapter7(ref_root):
    blocks = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    roi = ROI.from_reference(ref.load_magnet_roi(ref_root))
    comsol = ref.load_comsol_field_map(root=ref_root).B[roi.mask]
    return blocks, roi, comsol


@pytest.mark.reference
@pytest.mark.slow
def test_chapter7_design_matches_comsol(chapter7):
    """Acceptance test V3: full design with material response vs the saved COMSOL field map."""
    blocks, roi, comsol = chapter7
    B = compute_field(blocks, roi.points)
    err = metrics.relative_rmse(B, comsol)
    assert err < 0.006  # D9 target (measured: 0.074%)
    assert err < 0.002  # current regression level, so a convention slip is caught
    assert metrics.mean_field(B) == pytest.approx(metrics.mean_field(comsol), rel=2e-3)


@pytest.mark.reference
@pytest.mark.slow
def test_chapter7_rigid_model_is_worse(chapter7):
    """Without material response the error is ~1.7%: the material response matters."""
    blocks, roi, comsol = chapter7
    B = compute_field(blocks, roi.points, material_response=False)
    assert 0.01 < metrics.relative_rmse(B, comsol) < 0.03
