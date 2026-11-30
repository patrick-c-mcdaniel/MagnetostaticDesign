"""Regression tests for the MATLAB reference-data loaders (plan step S0.2).

Expected values were read from the files during Phase 1 (see docs/01_findings.md).
"""

import numpy as np
import pytest

from magnetostatic_design.io import reference as ref

pytestmark = pytest.mark.reference


def test_reference_root_env_override(tmp_path, monkeypatch):
    monkeypatch.setenv(ref.REFERENCE_ENV_VAR, str(tmp_path))
    assert ref.reference_root() == tmp_path


def test_reference_root_env_missing_dir(tmp_path, monkeypatch):
    monkeypatch.setenv(ref.REFERENCE_ENV_VAR, str(tmp_path / "nope"))
    with pytest.raises(ref.ReferenceDataNotFoundError):
        ref.reference_root()


def test_missing_file_raises(ref_root):
    with pytest.raises(ref.ReferenceDataNotFoundError):
        ref.load_mat("does/not/exist.mat", ref_root)


def test_magnet_roi(ref_root):
    roi = ref.load_magnet_roi(ref_root)
    assert roi.n_blocks == 326
    assert roi.block_positions.shape == (326, 3)
    assert roi.grid_x.shape == roi.roi_volume.shape == (43, 43, 43)
    assert roi.roi_volume.dtype == bool
    assert int(roi.roi_volume.sum()) == 11617
    # surface voxels are a subset of the volume
    assert np.all(roi.roi_volume[roi.roi_surface])
    # symmetry index sets: 20 midline + 153 mirrored pairs = 326 blocks, 0-based, disjoint
    assert (roi.idx_mid.size, roi.idx_pos.size, roi.idx_neg.size) == (20, 153, 153)
    allidx = np.concatenate([roi.idx_mid, roi.idx_pos, roi.idx_neg])
    assert allidx.min() == 0
    assert np.array_equal(np.sort(allidx), np.arange(326))
    # mirrored partners: same x, z; opposite y
    p = roi.block_positions
    np.testing.assert_allclose(p[roi.idx_pos][:, [0, 2]], p[roi.idx_neg][:, [0, 2]], atol=1e-12)
    np.testing.assert_allclose(p[roi.idx_pos][:, 1], -p[roi.idx_neg][:, 1], atol=1e-12)
    np.testing.assert_allclose(p[roi.idx_mid][:, 1], 0.0, atol=1e-12)
    # grid: 7 mm spacing, x varies along the first axis
    np.testing.assert_allclose(np.diff(roi.grid_x[:, 0, 0]), 0.007, atol=1e-12)
    np.testing.assert_allclose(np.ptp(roi.grid_x[0, :, :]), 0.0, atol=1e-15)


def test_block_spec(ref_root):
    spec = ref.load_block_spec(root=ref_root)
    assert spec.n_blocks == 326
    np.testing.assert_allclose(spec.positions[0], [0.0, 0.0, 0.176])
    np.testing.assert_allclose(spec.dimensions[:, [0, 2]], 0.0254)
    assert np.all((spec.dimensions[:, 1] >= 0) & (spec.dimensions[:, 1] <= 0.0254 + 1e-12))
    # Mm = Br/mu0 * volume with Br = 1.42 T
    vol = np.prod(spec.dimensions, axis=1)
    np.testing.assert_allclose(spec.moment, 1.42 / (4e-7 * np.pi) * vol, rtol=1e-6)
    # block positions agree with the ROI file
    roi = ref.load_magnet_roi(ref_root)
    np.testing.assert_allclose(spec.positions, roi.block_positions, atol=1e-12)


def test_optimization_result(ref_root):
    res = ref.load_optimization_result(root=ref_root)
    assert res.x.shape == (499,)  # 20 midline blocks x 2 + 153 x 3
    assert res.mean_field_min == pytest.approx(0.07)
    assert res.max_moment > 0


def test_block_correction_coefficients(ref_root):
    c = ref.load_block_correction_coefficients(ref_root)
    assert c.polynomials.shape == (6, 6)
    assert c.terms[0] == (1, 0)
    assert c.evaluate(np.array([0.0, 0.0127])).shape == (6, 2)


@pytest.mark.slow
def test_comsol_field_map(ref_root):
    fm = ref.load_comsol_field_map(root=ref_root)
    assert fm.B.shape == (43, 43, 43, 3)
    np.testing.assert_allclose(fm.x[:, 0, 0], np.linspace(-0.147, 0.147, 43), atol=1e-12)
    np.testing.assert_allclose(np.ptp(fm.x[0]), 0.0, atol=1e-15)
    roi = ref.load_magnet_roi(ref_root)
    np.testing.assert_allclose(fm.x, roi.grid_x, atol=1e-9)
    np.testing.assert_allclose(fm.z, roi.grid_z, atol=1e-9)
    bm = fm.B_magnitude[roi.roi_volume]
    assert bm.mean() == pytest.approx(0.06988, abs=5e-5)  # 69.88 mT, docs/mismatches.md M2
