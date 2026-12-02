"""Magnet former generation (thesis Section 3.6)."""

import numpy as np
import pytest

from magnetostatic_design.former import (
    build_former,
    choose_insertion_faces,
    face_directions,
    insertion_conflicts,
    insertion_order,
    radial_directions,
)
from magnetostatic_design.geometry import BlockArray, Material

INCH = 0.0254


def _blocks(pos, dims, euler):
    return BlockArray(np.asarray(pos, float), np.asarray(dims, float), np.asarray(euler, float),
                      Material())  # fmt: skip


def _material_at(mesh, point, size=1e-4):
    """Volume of the mesh inside a small cube around ``point``."""
    import manifold3d as mf

    from magnetostatic_design.former import _from_trimesh

    cube = mf.Manifold.cube([size] * 3, center=True).translate(list(map(float, point)))
    return (_from_trimesh(mesh) ^ cube).volume()


def test_single_block_coffer_volume():
    """A: one block, inserted along +z: an open box with 3 mm walls."""
    t, w, ell = 0.05e-3, 3e-3, 30e-3
    b = _blocks([[0, 0, 0]], [[INCH, INCH / 2, INCH]], [[0, 0, 0]])
    f = build_former(b, np.array([[0, 0, 1.0]]), tolerance=t, insertion_length=ell, wall=w)
    s = b.dimensions[0] + 2 * t  # slot
    h = s + 2 * w  # holder
    # holder minus the part of the slot's sweep inside it (the slot plus the +z wall above)
    expected = np.prod(h) - s[0] * s[1] * (s[2] + w)
    assert f.former.is_watertight
    assert f.former.volume == pytest.approx(expected, rel=1e-9)
    assert f.summary()["bodies"] == 1
    # the opening is on +z: the top of the former is at the holder's top face, and a
    # point just inside the slot near the top is outside the former (open)
    assert f.former.bounds[1, 2] == pytest.approx(h[2] / 2)
    assert _material_at(f.former, [0, 0, s[2] / 2 - 1e-4]) == 0
    assert _material_at(f.former, [0, 0, -s[2] / 2 - w / 2]) > 0  # the bottom wall


def test_face_directions_follow_block_rotation():
    # block rotated 90 deg about global z: its local +x points along global +y
    b = _blocks([[0, 0, 0]], [[INCH, INCH, INCH]], [[90, 0, 0]])
    np.testing.assert_allclose(face_directions(b, np.array([2])), [[0, 1, 0]], atol=1e-12)
    np.testing.assert_allclose(face_directions(b, np.array([1])), [[0, 0, 1]], atol=1e-12)
    np.testing.assert_allclose(radial_directions(_blocks([[0, 0, 2]], [[INCH] * 3], [[0] * 3])),
                               [[0, 0, 1]])  # fmt: skip


def test_conflicts_and_order_for_a_row():
    """A: three cubes in a row along x. Inserting the middle one along +x runs through
    the right one; along +z conflicts with nothing."""
    pos = [[-30e-3, 0, 0], [0, 0, 0], [30e-3, 0, 0]]
    b = _blocks(pos, [[INCH] * 3] * 3, [[0] * 3] * 3)
    up = np.tile([0, 0, 1.0], (3, 1))
    assert insertion_conflicts(b, up)["blocked"] == []
    sideways = up.copy()
    sideways[1] = [1, 0, 0]
    blocked = insertion_conflicts(b, sideways)["blocked"]
    assert [(i, j) for i, j, _ in blocked] == [(1, 2)]
    order = insertion_order(3, blocked)
    assert order.index(1) < order.index(2)
    # a cycle has no valid order
    assert insertion_order(2, [(0, 1, 1.0), (1, 0, 1.0)]) is None
    # the chooser avoids the conflict
    faces = choose_insertion_faces(b)
    assert insertion_conflicts(b, face_directions(b, faces))["blocked"] == []


def test_bridges_join_separate_coffers():
    pos = [[-35e-3, 0, 0], [35e-3, 0, 0]]
    b = _blocks(pos, [[INCH] * 3] * 2, [[0] * 3] * 2)
    up = np.tile([0, 0, 1.0], (2, 1))
    assert build_former(b, up).summary()["bodies"] == 2
    joined = build_former(b, up, bridges=0.08)
    assert joined.summary()["bodies"] == 1
    assert joined.former.is_watertight


def test_access_holes_remove_bottom_material():
    b = _blocks([[0, 0, 0]], [[INCH] * 3], [[0] * 3])
    up = np.array([[0, 0, 1.0]])
    plain = build_former(b, up).former.volume
    holed = build_former(b, up, access_hole=8e-3).former.volume
    assert plain - holed == pytest.approx(8e-3**2 * 3e-3, rel=1e-6)


def test_thesis_former_is_printable(ref_root):
    """E: the Chapter 7 design: one watertight piece, every slot empty; the automatic
    faces point outward at least as often as the thesis's hand-picked ones, with less
    conflict volume."""
    from magnetostatic_design.former import outward_directions
    from magnetostatic_design.geometry import ROI
    from magnetostatic_design.io import reference as ref

    spec = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    roi = ROI.from_reference(ref.load_magnet_roi(root=ref_root), "volume").points
    out = outward_directions(spec, roi)
    hand_faces = ref.chapter7_opening_faces()
    hand = insertion_conflicts(spec, face_directions(spec, hand_faces))
    faces = choose_insertion_faces(spec, outward=out)
    d = face_directions(spec, faces)
    mine = insertion_conflicts(spec, d)
    assert sum(v for *_, v in mine["blocked"]) <= sum(v for *_, v in hand["blocked"])
    assert insertion_order(len(spec), mine["blocked"]) is not None

    def inward(f):
        return int(np.sum(np.einsum("ij,ij->i", face_directions(spec, f), out) < 0))

    assert inward(faces) <= inward(hand_faces)
    # the inward ones are near the opening (x > 80 mm), as in the thesis
    inw = np.einsum("ij,ij->i", d, out) < 0
    assert np.all(spec.positions[inw, 0] > 0.08)
    f = build_former(spec, d, bridges=0.04)
    s = f.summary()
    assert s["watertight"] and s["bodies"] == 1
    # nothing of the former is left inside any slot
    from magnetostatic_design.former import _from_trimesh

    # (below 1 mm^3: the meshes go through float32 when converted)
    assert (_from_trimesh(f.former) ^ _from_trimesh(f.slots)).volume() < 1e-9


def test_every_insertion_volume_contains_its_slot(ref_root):
    """A: for every block of the thesis design and every face, the swept slot covers
    the slot (this caught a wrong convex hull from manifold3d's hull_points)."""
    from scipy.spatial import ConvexHull

    from magnetostatic_design.export import _FACES
    from magnetostatic_design.former import _box_corners, _hull
    from magnetostatic_design.io import reference as ref

    spec = BlockArray.from_reference(ref.load_block_spec(root=ref_root))
    rot = spec.rotations.as_matrix()
    corners = _box_corners(spec, 0.05e-3)
    for i in np.flatnonzero(spec.present):
        slot = _hull(corners[i])
        for axis, sign in _FACES.values():
            pts = np.vstack([corners[i], corners[i] + 0.03 * sign * rot[i, :, axis]])
            sweep = _hull(pts)
            assert (slot - sweep).volume() < 0.1e-9  # 0.1 mm^3 (float32 meshes)
            assert sweep.volume() == pytest.approx(ConvexHull(pts).volume, rel=1e-5)
