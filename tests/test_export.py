"""Tests for STL export (plan step S1.5)."""

import numpy as np
import pytest
import trimesh

from magnetostatic_design import export
from magnetostatic_design.geometry import BlockArray
from magnetostatic_design.io import reference as ref

STL_DIR = ref.MAGNET_ARRAY_DIR / "STLfiles"


def _rand_blocks(n=5, seed=1):
    rng = np.random.default_rng(seed)
    return BlockArray(
        positions=rng.uniform(-0.2, 0.2, (n, 3)),
        dimensions=rng.uniform(0.005, 0.03, (n, 3)),
        euler_deg=rng.uniform(-180, 180, (n, 3)),
    )


def test_blocks_are_closed_boxes_with_right_volume():
    b = _rand_blocks()
    mesh = export.block_mesh(b)
    parts = mesh.split(only_watertight=False)
    assert len(parts) == len(b)
    assert mesh.is_watertight and mesh.is_winding_consistent
    assert mesh.volume == pytest.approx(b.volumes.sum(), rel=1e-9)


def test_plug_and_coffer_volumes():
    b = BlockArray([[0, 0, 0]], [[0.02, 0.01, 0.03]], [[0, 0, 0]])
    tol, h = 0.2e-3, 0.026
    plug = export.block_mesh(b, "plugs", tolerance=tol, plug_height=h, opening_faces=[1])
    # every face grown by tol, and the +z face pushed out a further h
    expected = (0.02 + 2 * tol) * (0.01 + 2 * tol) * (0.03 + 2 * tol + h)
    assert plug.volume == pytest.approx(expected)
    cof = export.block_mesh(b, "coffers", tolerance=tol, wall=3e-3, extension=0.5e-3,
                            opening_faces=[2])  # fmt: skip
    t = tol + 3e-3 + 0.5e-3
    expected = ((0.01 + t) + (0.01 + 0.5e-3)) * (0.01 + 2 * t) * (0.03 + 2 * t)
    assert cof.volume == pytest.approx(expected)


def test_opening_faces_required_for_plugs():
    with pytest.raises(ValueError):
        export.block_mesh(_rand_blocks(), "plugs")


def test_auto_opening_faces_point_outward():
    # a block above the origin, unrotated: +z face (1) faces away from the origin
    b = BlockArray([[0, 0, 0.2], [0.2, 0, 0]], np.full((2, 3), 0.01), np.zeros((2, 3)))
    np.testing.assert_array_equal(export.auto_opening_faces(b), [1, 2])


def test_write_stl_roundtrip(tmp_path):
    mesh = export.block_mesh(_rand_blocks())
    path = export.write_stl(mesh, tmp_path / "out" / "b.stl", units="mm")
    back = trimesh.load(path)
    assert back.volume == pytest.approx(mesh.volume * 1e9, rel=1e-5)


@pytest.mark.reference
@pytest.mark.parametrize(
    ("kind", "filename", "kwargs"),
    [
        ("blocks", "MagSTL_Blocks_200625.stl", {}),
        ("plugs", "MagSTL_BlockPlugs_200625.stl", {"tolerance": 0.2e-3, "plug_height": 0.026}),
        (
            "coffers",
            "MagSTL_Coffers_200625.stl",
            {"tolerance": 0.2e-3, "wall": 3e-3, "extension": 0.5e-3},
        ),
    ],
)
def test_matches_matlab_stl(ref_root, kind, filename, kwargs):
    """Every triangle matches the STL written by gen_STL_Blocks_example_200625.m."""
    blocks = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    mesh = export.block_mesh(
        blocks, kind, opening_faces=ref.chapter7_opening_faces(), include_empty=True, **kwargs
    )
    matlab = trimesh.load(ref_root / STL_DIR / filename, process=False)
    assert matlab.triangles.shape == mesh.triangles.shape
    np.testing.assert_allclose(mesh.triangles, matlab.triangles, atol=1e-7)  # float32 STL
