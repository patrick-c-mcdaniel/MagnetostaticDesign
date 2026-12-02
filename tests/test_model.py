"""In-optimization forward model (plan step S2.4)."""

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from magnetostatic_design import metrics
from magnetostatic_design.fields import compute_field
from magnetostatic_design.geometry import BlockArray, Material
from magnetostatic_design.library import BlockLibrary
from magnetostatic_design.model import MultipoleArrayModel

INCH = 0.0254


def _toy_array(n=12, seed=0):
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(n, 3))
    pos = d / np.linalg.norm(d, axis=1)[:, None] * 0.15
    ys = rng.uniform(0.003, INCH, n)
    ys[0] = 0.0  # an empty slot
    dims = np.column_stack([np.full(n, INCH), ys, np.full(n, INCH)])
    euler = rng.uniform(-180, 180, (n, 3))
    euler[:, 1] = rng.uniform(0, 180, n)
    return BlockArray(pos, dims, euler, Material())


def test_model_matches_rigid_magpylib_inside_shell():
    blocks = _toy_array()
    pts = np.random.default_rng(1).uniform(-0.05, 0.05, (300, 3))
    model = MultipoleArrayModel.from_blocks(blocks, pts, BlockLibrary.analytic())
    b = model.field_of(blocks)
    ref = compute_field(blocks, pts, material_response=False)
    assert metrics.relative_rmse(b, ref) < 5e-5  # truncation at L = 5 (points up to 87 mm out)


def test_precomputed_and_chunked_paths_agree():
    blocks = _toy_array()
    pts = np.random.default_rng(2).uniform(-0.05, 0.05, (50, 3))
    lib = BlockLibrary.analytic()
    a = MultipoleArrayModel.from_blocks(blocks, pts, lib).field_of(blocks)
    b = MultipoleArrayModel.from_blocks(blocks, pts, lib, max_matrix_bytes=0, chunk=7)
    np.testing.assert_allclose(b.field_of(blocks), a, rtol=1e-12, atol=1e-18)


def test_rotation_inputs_and_guards():
    blocks = _toy_array()
    pts = np.zeros((1, 3))
    model = MultipoleArrayModel.from_blocks(blocks, pts, BlockLibrary.analytic())
    ys = blocks.dimensions[:, 1]
    mats = blocks.rotations.as_matrix()
    np.testing.assert_allclose(model.field(ys, mats), model.field(ys, blocks.rotations))
    moved = BlockArray(blocks.positions + 1e-3, blocks.dimensions, blocks.euler_deg)
    with pytest.raises(ValueError, match="positions"):
        model.field_of(moved)
    wrong = blocks.with_dimensions(blocks.dimensions * [0.5, 1, 1])
    with pytest.raises(ValueError, match="x/z"):
        model.field_of(wrong)


def test_rotation_about_magnetization_axis_changes_only_higher_orders():
    """psi rotates a block about its own axis: the dipole field is unchanged."""
    blocks = _toy_array()
    pts = np.random.default_rng(4).uniform(-0.05, 0.05, (40, 3))
    model = MultipoleArrayModel.from_blocks(blocks, pts, BlockLibrary.analytic(), degrees=(1,))
    e2 = blocks.euler_deg.copy()
    e2[:, 2] += 37.0
    rot2 = Rotation.from_euler("ZXZ", e2, degrees=True)
    ys = blocks.dimensions[:, 1]
    np.testing.assert_allclose(model.field(ys, rot2), model.field(ys, blocks.rotations))


@pytest.mark.slow
def test_chapter7_forward_model(ref_root):
    """R: thesis design, volume ROI. Numbers are recorded in docs/mismatches.md (M3, M4)."""
    from magnetostatic_design.geometry import ROI
    from magnetostatic_design.io import reference as ref

    blocks = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    roi = ROI.from_reference(ref.load_magnet_roi(root=ref_root))
    pts = roi.points
    b_comsol = ref.load_comsol_field_map(root=ref_root).B[roi.mask]
    model = MultipoleArrayModel.from_blocks(blocks, pts, BlockLibrary.analytic())
    b_ana = model.field_of(blocks)
    model.library = BlockLibrary.build(cells=1000)
    b_py = model.field_of(blocks)
    model.library = BlockLibrary.from_matlab(ref.load_block_correction_coefficients(root=ref_root))
    b_ml = model.field_of(blocks)
    rigid = compute_field(blocks, pts, material_response=False)
    full = compute_field(blocks, pts)
    assert metrics.relative_rmse(b_ana, rigid) < 1e-5  # multipole truncation at L = 5
    assert metrics.relative_rmse(b_py, b_ml) < 5e-4  # library: Python vs COMSOL corrections
    assert metrics.relative_rmse(b_py, full) < 4e-3  # no mutual demag: the thesis' approach
    assert metrics.relative_rmse(b_py, b_comsol) < 6e-3  # V3 threshold
