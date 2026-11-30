"""Tests for block-array and ROI geometry (plan step S1.1)."""

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from magnetostatic_design.geometry import ROI, BlockArray, Material
from magnetostatic_design.io import reference as ref


def _single(euler):
    return BlockArray(positions=[[0, 0, 0]], dimensions=[[0.02, 0.01, 0.03]], euler_deg=[euler])


def test_material():
    m = Material(remanence=1.42, mu_r=1.05)
    assert m.susceptibility == pytest.approx(0.05)
    assert m.magnetization == pytest.approx(1.42 / (4e-7 * np.pi))


def test_shape_validation():
    with pytest.raises(ValueError):
        BlockArray(
            positions=np.zeros((2, 3)), dimensions=np.ones((3, 3)), euler_deg=np.zeros((2, 3))
        )
    with pytest.raises(ValueError):
        BlockArray(
            positions=np.zeros((2, 2)), dimensions=np.ones((2, 3)), euler_deg=np.zeros((2, 3))
        )


def test_rotation_is_zxz():
    """R = Rz(phi) Rx(theta) Rz(psi), as in the MATLAB code (gen_facver.m)."""
    phi, tht, psi = 30.0, 50.0, 70.0
    b = _single([phi, tht, psi])
    rz = lambda a: Rotation.from_euler("z", a, degrees=True).as_matrix()  # noqa: E731
    rx = Rotation.from_euler("x", tht, degrees=True).as_matrix()
    np.testing.assert_allclose(b.rotations.as_matrix()[0], rz(phi) @ rx @ rz(psi), atol=1e-12)


def test_rotation_matches_matlab_rot_eul():
    """The explicit Rot_eul matrix written out in gen_facver*.m."""
    phi, tht, psi = np.deg2rad([20.0, 110.0, -35.0])
    cph, sph, cth, sth, cps, sps = (np.cos(phi), np.sin(phi), np.cos(tht), np.sin(tht),
                                    np.cos(psi), np.sin(psi))  # fmt: skip
    rot_eul = np.array(
        [
            [cph * cps - cth * sph * sps, -cph * sps - cth * cps * sph, sph * sth],
            [cps * sph + cph * cth * sps, cph * cth * cps - sph * sps, -cph * sth],
            [sth * sps, cps * sth, cth],
        ]
    )
    b = _single(np.rad2deg([phi, tht, psi]))
    np.testing.assert_allclose(b.rotations.as_matrix()[0], rot_eul, atol=1e-12)


def test_magnetization_direction_matches_comsol_br():
    """COMSOL builder: Br ~ [cos(phi-90) sin(theta), sin(phi-90) sin(theta), cos(theta)]."""
    rng = np.random.default_rng(0)
    ang = rng.uniform(-180, 180, size=(20, 3))
    b = BlockArray(np.zeros((20, 3)), np.full((20, 3), 0.01), ang)
    phi, tht = np.deg2rad(ang[:, 0]), np.deg2rad(ang[:, 1])
    expected = np.column_stack(
        [np.cos(phi - np.pi / 2) * np.sin(tht), np.sin(phi - np.pi / 2) * np.sin(tht), np.cos(tht)]
    )
    np.testing.assert_allclose(b.magnetization_directions, expected, atol=1e-12)


def test_corners_and_volume():
    b = _single([0, 0, 0])
    c = b.corners()[0]
    np.testing.assert_allclose(c.min(axis=0), [-0.01, -0.005, -0.015])
    np.testing.assert_allclose(c.max(axis=0), [0.01, 0.005, 0.015])
    assert b.volumes[0] == pytest.approx(0.02 * 0.01 * 0.03)


@pytest.mark.reference
def test_from_reference(ref_root):
    spec = ref.load_block_spec(root=ref_root)
    b = BlockArray.from_reference(spec)
    assert len(b) == 326 and b.present.all()
    # dipole moment magnitude equals the stored Mm
    np.testing.assert_allclose(np.linalg.norm(b.dipole_moments, axis=1), spec.moment, rtol=1e-6)


@pytest.mark.reference
def test_roi_points_roundtrip(ref_root):
    roi = ROI.from_reference(ref.load_magnet_roi(ref_root))
    assert roi.n_points == 11617
    pts = roi.points
    vol = roi.to_volume(pts[:, 0])
    np.testing.assert_allclose(vol[roi.mask], pts[:, 0])
    assert np.isnan(vol[~roi.mask]).all()
    with pytest.raises(ValueError):
        ROI.from_reference(ref.load_magnet_roi(ref_root), which="nope")
