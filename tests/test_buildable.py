"""Buildable designs: rounding, overlap check, psi assignment, export (plan step S3.3)."""

import numpy as np
import pytest

from magnetostatic_design.buildable import (
    assign_psi,
    find_intersections,
    load_block_spec,
    round_sizes,
    save_block_spec,
    size_levels,
)
from magnetostatic_design.geometry import BlockArray, Material

INCH = 0.0254


def _pair(offset, euler2=(0, 0, 0), dims=(INCH, INCH, INCH)):
    pos = np.array([[0, 0, 0], offset], float)
    d = np.array([dims, dims], float)
    e = np.array([[0, 0, 0], euler2], float)
    return BlockArray(pos, d, e, Material())


def test_overlap_axis_aligned():
    assert find_intersections(_pair([0.9 * INCH, 0, 0])) == [(0, 1)]
    assert find_intersections(_pair([1.01 * INCH, 0, 0])) == []
    assert find_intersections(_pair([1.01 * INCH, 0, 0]), clearance=0.2 * INCH) == [(0, 1)]


def test_overlap_rotated():
    # a cube rotated 45 deg about z reaches out to half its face diagonal (0.707 INCH)
    rot = (45, 0, 0)
    assert find_intersections(_pair([1.15 * INCH, 0, 0], rot)) == [(0, 1)]
    assert find_intersections(_pair([1.25 * INCH, 0, 0], rot)) == []
    # corner-to-corner separation along the diagonal is not an overlap
    assert find_intersections(_pair([1.05 * INCH, 1.05 * INCH, 0])) == []


def test_empty_blocks_never_overlap():
    b = _pair([0, 0, 0])
    b = b.with_dimensions(b.dimensions * [[1, 1, 1], [1, 0, 1]])
    assert find_intersections(b) == []


def test_assign_psi_clears_a_fixable_overlap():
    # two flat blocks (1" x 1/4" x 1") side by side along y, the second spun 90 deg about
    # its magnetization axis so its long edge pokes into the first; psi = 0 fixes it
    dims = (INCH, INCH / 4, INCH)
    b = _pair([0, 0.4 * INCH, 0], euler2=(0, 0, 90), dims=dims)
    assert find_intersections(b) == [(0, 1)]
    fixed, remaining = assign_psi(b, candidates_deg=np.arange(-90, 91, 15))
    assert remaining == []
    np.testing.assert_array_equal(fixed.euler_deg[:, :2], b.euler_deg[:, :2])


def test_assign_psi_keeps_mirror_symmetry():
    # two mirror pairs (y -> -y), each pair's +y block overlapping a fixed neighbor
    dims = np.full((4, 3), [INCH, INCH / 4, INCH])
    pos = np.array([[0, 0.02, 0], [0, -0.02, 0], [0, 0.02 + 0.4 * INCH, 0],
                    [0, -0.02 - 0.4 * INCH, 0]])  # fmt: skip
    # block 2 and its mirror 3 are spun by +-90 deg about z (psi), so they overlap 0 / 1
    euler = np.array([[0, 0, 0], [0, 0, 0], [0, 0, 90], [0, 0, -90]], float)
    b = BlockArray(pos, dims, euler, Material())
    assert find_intersections(b) == [(0, 2), (1, 3)]
    fixed, remaining = assign_psi(b, partners=np.array([1, 0, 3, 2]))
    assert remaining == []
    psi = fixed.euler_deg[:, 2]
    assert psi[0] == -psi[1] and psi[2] == -psi[3]


def test_round_sizes():
    b = _pair([0.05, 0, 0], dims=(INCH, 0.0123, INCH))
    r, info = round_sizes(b, size_levels(26))
    np.testing.assert_allclose(r.dimensions[:, 1], 0.0254 * 12 / 25)
    assert info["n_sizes_used"] == 1
    assert info["rms_error_m"] == pytest.approx(abs(0.0254 * 12 / 25 - 0.0123))


def test_round_sizes_reproduces_matlab(ref_root):
    """R: N = 26 levels reproduces Mag_ydims_Rounded_N026_*.mat."""
    from magnetostatic_design.io import reference as ref

    blocks = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    d = ref.load_mat(
        ref.MAGNET_ARRAY_DIR
        / "optresults"
        / "Mag_ydims_Rounded_N026_w0_Br1p42_mur1p05_20200625T142950.mat",
        ref_root,
    )
    r, info = round_sizes(blocks, size_levels(26))
    np.testing.assert_allclose(r.dimensions[:, 1], np.ravel(d["ysz_all_rnd"]), atol=1e-15)
    assert info["rms_error_m"] == pytest.approx(2.93e-4, abs=1e-6)


def test_thesis_design_overlaps_without_its_psi_angles(ref_root):
    """R: the example psi angles make the thesis design buildable; psi = 0 overlaps."""
    from magnetostatic_design.io import reference as ref

    blocks = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    assert find_intersections(blocks) == []
    e = blocks.euler_deg.copy()
    e[:, 2] = -90.0  # optimizer psi = 0
    zero = BlockArray(blocks.positions, blocks.dimensions, e, blocks.material)
    assert len(find_intersections(zero)) == 22


@pytest.mark.parametrize("ext", [".csv", ".json"])
def test_block_spec_roundtrip(tmp_path, ext):
    rng = np.random.default_rng(0)
    b = BlockArray(
        rng.normal(size=(5, 3)), rng.uniform(0, INCH, (5, 3)), rng.uniform(-180, 180, (5, 3)),
        Material(1.3, 1.04, "N42"),
    )  # fmt: skip
    save_block_spec(b, tmp_path / f"spec{ext}")
    back = load_block_spec(tmp_path / f"spec{ext}", material=None if ext == ".json" else b.material)
    np.testing.assert_allclose(back.positions, b.positions, rtol=1e-15)
    np.testing.assert_allclose(back.dimensions, b.dimensions, rtol=1e-15)
    np.testing.assert_allclose(back.euler_deg, b.euler_deg, rtol=1e-15)
    assert back.material == b.material
