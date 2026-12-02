"""Real spherical harmonics, multipole moments, fields and rotations (plan steps S2.1, S2.2)."""

import magpylib as magpy
import numpy as np
import pytest
from scipy.spatial.transform import Rotation
from scipy.special import sph_harm_y

from magnetostatic_design import multipole as mp
from magnetostatic_design.geometry import MU0

RNG = np.random.default_rng(7)
BR = 1.42
X, Y, Z = 0.0254, 0.013, 0.0254


def test_real_sph_harm_matches_scipy_without_condon_shortley():
    th, ph = RNG.uniform(0, np.pi, 40), RNG.uniform(-np.pi, np.pi, 40)
    for l in range(7):
        y = mp.real_sph_harm(l, th, ph)
        for m in range(-l, l + 1):
            c = sph_harm_y(l, abs(m), th, ph) * (-1) ** abs(m)
            ref = c.real if m == 0 else np.sqrt(2) * (c.real if m > 0 else c.imag)
            np.testing.assert_allclose(y[:, m + l], ref, atol=1e-12)


def test_real_sph_harm_orthonormal():
    x, w = np.polynomial.legendre.leggauss(20)
    th = np.arccos(x)
    ph = np.linspace(0, 2 * np.pi, 41)[:-1]
    t2, p2 = np.meshgrid(th, ph, indexing="ij")
    wt = np.outer(w, np.full(ph.size, 2 * np.pi / ph.size))
    for l in range(6):
        y = mp.real_sph_harm(l, t2, p2).reshape(-1, 2 * l + 1)
        gram = y.T @ (y * wt.reshape(-1, 1))
        np.testing.assert_allclose(gram, np.eye(2 * l + 1), atol=1e-12)


def test_uniform_block_moments_match_matlab_analytic_terms():
    """The analytic terms of Bcomp135_Mred.m / procAnal_all_190311_Mz.m."""
    m = BR / MU0
    q = mp.uniform_cuboid_moments([[X, Y, Z]], [[0, 0, m]], 5)
    s = np.sqrt
    a30 = (
        s(4 * np.pi / 7)
        * m
        / 4
        * s(7 / np.pi)
        * (X * Y * Z**3 / 2 - X**3 * Y * Z / 4 - X * Y**3 * Z / 4)
    )
    a32 = s(4 * np.pi / 7) * m / 4 * s(105 / np.pi) * (X**3 * Y * Z / 12 - X * Y**3 * Z / 12)
    a50 = s(4 * np.pi / 11) * m / 16 * s(11 / np.pi) * (
        X * Y * Z**5 / 2 - 5 / 6 * X**3 * Y * Z**3 - 5 / 6 * X * Y**3 * Z**3
        + 3 / 16 * X**5 * Y * Z + 5 / 24 * X**3 * Y**3 * Z + 3 / 16 * X * Y**5 * Z
    )  # fmt: skip
    a52 = (
        s(4 * np.pi / 11)
        * m
        / 8
        * s(1155 / np.pi)
        * (X**3 * Y * Z**3 / 24 - X * Y**3 * Z**3 / 24 - X**5 * Y * Z / 80 + X * Y**5 * Z / 80)
    )
    a54 = (
        s(4 * np.pi / 11)
        * m
        * 3
        / 16
        * s(385 / np.pi)
        * (X**5 * Y * Z / 80 + X * Y**5 * Z / 80 - X**3 * Y**3 * Z / 24)
    )
    np.testing.assert_allclose(mp.sh_to_dipole(q[1]), [0, 0, m * X * Y * Z], atol=1e-12)
    expected = {3: {0: a30, 2: a32}, 5: {0: a50, 2: a52, 4: a54}}
    for l, terms in expected.items():
        full = np.zeros(2 * l + 1)
        for mm, v in terms.items():
            full[mm + l] = v
        np.testing.assert_allclose(q[l], full, rtol=1e-12, atol=1e-12 * np.abs(full).max())
    for l in (0, 2, 4):
        np.testing.assert_allclose(q[l], 0, atol=1e-15)


def _matlab_d3(xm, ym, zm):
    """Literal transcription of proc_Dmatrix_L3.m for one target-magnet offset (3, 7)."""
    r = np.sqrt(xm**2 + ym**2 + zm**2)
    t, p = np.arccos(zm / r), np.arctan2(ym, xm)
    rm5, ct, st = r**-5, np.cos(t), np.sin(t)
    sp, cp = np.sin(p), np.cos(p)
    s2p, s3p, c2p, c3p = np.sin(2 * p), np.sin(3 * p), np.cos(2 * p), np.cos(3 * p)
    st2, st3, st4, ct2, ct3, ct4 = st**2, st**3, st**4, ct**2, ct**3, ct**4
    f = MU0 / (4 * np.pi) * np.sqrt(4 * np.pi / 7) / 4
    nrm = f * np.sqrt(
        [
            35 / 2 / np.pi,
            105 / np.pi,
            21 / 2 / np.pi,
            7 / np.pi,
            21 / 2 / np.pi,
            105 / np.pi,
            35 / 2 / np.pi,
        ]
    )
    d = np.zeros((3, 7))
    # fmt: off
    d[0] = [4*st4*s3p*cp - 3*st2*ct2*s3p*cp + 3*st2*c3p*sp,
            4*st3*ct*s2p*cp - 2*st*ct3*s2p*cp + st3*ct*s2p*cp + 2*st*ct*c2p*sp,
            (16*st2*ct2-4*st4)*sp*cp - (4*ct4-11*st2*ct2)*sp*cp + (4*ct2-st2)*cp*sp,
            st*(20*ct3-12*ct)*cp + ct*(15*st*ct2-3*st)*cp,
            (16*st2*ct2-4*st4)*cp*cp - (4*ct4-11*st2*ct2)*cp*cp - (4*ct2-st2)*sp*sp,
            4*st3*ct*c2p*cp - 2*st*ct3*c2p*cp + st3*ct*c2p*cp - 2*st*ct*s2p*sp,
            4*st4*c3p*cp - 3*st2*ct2*c3p*cp - 3*st2*s3p*sp]
    d[1] = [4*st4*s3p*sp - 3*st2*ct2*s3p*sp - 3*st2*c3p*cp,
            4*st3*ct*s2p*sp - 2*st*ct3*s2p*sp + st3*ct*s2p*sp - 2*st*ct*c2p*cp,
            (16*st2*ct2-4*st4)*sp*sp - (4*ct4-11*st2*ct2)*sp*sp - (4*ct2-st2)*cp*cp,
            st*(20*ct3-12*ct)*sp + ct*(15*st*ct2-3*st)*sp,
            (16*st2*ct2-4*st4)*cp*sp - (4*ct4-11*st2*ct2)*cp*sp + (4*ct2-st2)*sp*cp,
            4*st3*ct*c2p*sp - 2*st*ct3*c2p*sp + st3*ct*c2p*sp + 2*st*ct*s2p*cp,
            4*st4*c3p*sp - 3*st2*ct2*c3p*sp + 3*st2*s3p*cp]
    d[2] = [4*st3*ct*s3p + 3*st3*ct*s3p,
            4*st2*ct2*s2p - st4*s2p + 2*st2*ct2*s2p,
            (16*st*ct3-4*st3*ct)*sp + (4*st*ct3-11*st3*ct)*sp,
            ct*(20*ct3-12*ct) - st*(15*st*ct2-3*st),
            (16*st*ct3-4*st3*ct)*cp + (4*st*ct3-11*st3*ct)*cp,
            4*st2*ct2*c2p - st4*c2p + 2*st2*ct2*c2p,
            4*st3*ct*c3p + 3*st3*ct*c3p]
    # fmt: on
    return d * rm5 * nrm


def test_field_matrix_matches_matlab_dmatrix_l1_l3():
    pts = RNG.normal(size=(30, 3)) * 0.1
    ctr = RNG.normal(size=(4, 3)) * 0.1 + [0.3, 0, 0]
    g3 = mp.field_matrix(pts, ctr, 3)
    g1 = mp.field_matrix(pts, ctr, 1)
    for p in range(pts.shape[0]):
        for c in range(ctr.shape[0]):
            rel = pts[p] - ctr[c]
            np.testing.assert_allclose(g3[p, :, c, :], _matlab_d3(*rel), rtol=1e-10, atol=1e-22)
            r = np.linalg.norm(rel)
            d1 = MU0 / (4 * np.pi) * (3 * np.outer(rel, rel) / r**5 - np.eye(3) / r**3)
            # MATLAB D1 columns are (x, y, z) dipole components; ours are (m_y, m_z, m_x)
            np.testing.assert_allclose(mp.sh_to_dipole(g1[p, :, c, :]), d1, rtol=1e-10)


@pytest.mark.parametrize("l", [1, 3, 5])
def test_field_is_minus_mu0_grad_potential(l):
    """Finite-difference check of B = -mu0 grad(phi_H), phi_H from the same moments."""
    q = RNG.normal(size=2 * l + 1)
    pts = RNG.normal(size=(10, 3)) * 0.05 + [0.2, 0.1, -0.1]

    def phi(p):
        r = np.linalg.norm(p, axis=-1)
        reg = mp.solid_harmonics(p, l)[l]
        return np.sqrt(4 * np.pi / (2 * l + 1)) / (4 * np.pi) * (reg @ q) / r ** (2 * l + 1)

    h = 1e-6
    grad = np.stack([(phi(pts + h * e) - phi(pts - h * e)) / (2 * h) for e in np.eye(3)], 1)
    b = np.einsum("pkm,m->pk", mp.field_matrix(pts, np.zeros((1, 3)), l)[:, :, 0, :], q)
    np.testing.assert_allclose(b, -MU0 * grad, rtol=1e-6)


def test_block_multipole_field_matches_magpylib_outside_bounding_sphere():
    m = BR / MU0
    q = mp.uniform_cuboid_moments([[X, Y, Z]], [[0, 0, m]], 5)
    d = RNG.normal(size=(300, 3))
    pts = d / np.linalg.norm(d, axis=1)[:, None] * 0.1  # 100 mm; bounding radius ~ 20 mm
    ref = magpy.magnet.Cuboid(polarization=(0, 0, BR), dimension=(X, Y, Z)).getB(pts)
    b1 = mp.multipole_field(pts, np.zeros((1, 3)), {1: q[1][None]})
    b135 = mp.multipole_field(pts, np.zeros((1, 3)), {l: q[l][None] for l in (1, 3, 5)})
    err = lambda b: np.linalg.norm(b - ref) / np.linalg.norm(ref)  # noqa: E731
    assert err(b1) > 1e-3  # the dipole alone is not enough at this distance
    assert err(b135) < 1e-5


def test_cuboid_moments_sum_and_translation():
    """Moments of a block split into 8 cells equal those of the whole block."""
    m = BR / MU0
    whole = mp.uniform_cuboid_moments([[X, Y, Z]], [[0, 0, m]], 5)
    offs = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) / 4
    cells = mp.uniform_cuboid_moments(
        np.tile([X / 2, Y / 2, Z / 2], (8, 1)),
        np.tile([0, 0, m], (8, 1)),
        5,
        centers=offs * [X, Y, Z],
    )
    for l, (a, b) in enumerate(zip(whole, cells, strict=True)):
        scale = np.abs(whole[1]).max() * 0.02 ** max(l - 1, 0)  # ~ m * size^(l-1)
        np.testing.assert_allclose(a, b, atol=1e-12 * scale)


# ----------------------------------------------------------------------------- rotations


@pytest.mark.parametrize("l", [1, 2, 3, 5])
def test_rotation_z_matches_general_rotation(l):
    a = 0.73
    np.testing.assert_allclose(
        mp.rotation_z(l, a),
        mp.rotation_matrix(l, Rotation.from_euler("z", a).as_matrix()),
        atol=1e-12,
    )


def _xsh(l, a):
    """Literal transcription of Xsh3.m / Xsh5.m."""
    k = np.arange(-l, l + 1)
    return np.diag(np.cos(np.abs(k) * a)) + np.flipud(np.diag(np.sin(k * a)))


J3_MATLAB = np.array([
    [0, 0, 0, np.sqrt(10) / 4, 0, -np.sqrt(6) / 4, 0],
    [0, 1, 0, 0, 0, 0, 0],
    [0, 0, 0, np.sqrt(6) / 4, 0, np.sqrt(10) / 4, 0],
    [np.sqrt(10) / 4, 0, np.sqrt(6) / 4, 0, 0, 0, 0],
    [0, 0, 0, 0, -1 / 4, 0, -np.sqrt(15) / 4],
    [-np.sqrt(6) / 4, 0, np.sqrt(10) / 4, 0, 0, 0, 0],
    [0, 0, 0, 0, -np.sqrt(15) / 4, 0, 1 / 4],
])  # fmt: skip


def _gl_y(L):
    """Literal transcription of genGLy.m (0-based indices)."""
    g = np.zeros((2 * L + 3, 2 * L + 1))
    d = 2 * np.sqrt((2 * L + 1) * (2 * L + 3))
    for k in range(1, L):
        g[2 * L + 1 - k, k - 1] = np.sqrt(k * (k + 1)) / d
        g[k + 1, 2 * L + 1 - k] = -np.sqrt(k * (k + 1)) / d
    for k in range(1, L + 1):
        g[k - 1, 2 * L + 1 - k] = -np.sqrt((2 * L + 2 - k) * (2 * L + 3 - k)) / d
        g[2 * L + 3 - k, k - 1] = np.sqrt((2 * L + 2 - k) * (2 * L + 3 - k)) / d
    g[L, L] = -np.sqrt(2 * (L + 1) * (L + 2)) / d
    g[L + 1, L - 1] = np.sqrt(2 * L * (L + 1)) / d
    return g


def _gl_z(L):
    """Literal transcription of genGLz.m."""
    g = np.zeros((2 * L + 3, 2 * L + 1))
    for k in range(1, 2 * L + 2):
        g[k, k - 1] = np.sqrt(k * (2 * L + 2 - k)) / np.sqrt((2 * L + 1) * (2 * L + 3))
    return g


def _next_j(j, L, corner):
    """One step of the J4/J5 recursion in gen_rotmat35_190214.m."""
    ja = _gl_y(L) @ j @ np.linalg.inv(_gl_z(L)[1:-1, :])
    out = np.zeros((ja.shape[0], ja.shape[0]))
    out[:, 1:-1] = ja
    out[1:-1, :] = ja.T
    out[-1, -1] = corner
    return out


def test_matlab_rotation_building_blocks():
    for l in (3, 5):
        np.testing.assert_allclose(_xsh(l, 0.4), mp.rotation_z(l, 0.4), atol=1e-14)
    np.testing.assert_allclose(mp._j_matrix(3), J3_MATLAB, atol=1e-12)
    j4 = _next_j(J3_MATLAB, 3, 1 / 8)
    j5 = _next_j(j4, 4, 1 / 16)
    np.testing.assert_allclose(mp._j_matrix(4), j4, atol=1e-12)
    np.testing.assert_allclose(mp._j_matrix(5), j5, atol=1e-12)


@pytest.mark.parametrize("l", [1, 3, 5])
def test_zyz_rotation_equals_matlab_construction_and_scipy(l):
    phi, theta, psi = RNG.uniform(-np.pi, np.pi, 3)
    r = Rotation.from_euler("ZYZ", [phi, theta, psi]).as_matrix()
    matlab = _xsh(l, phi) @ mp._j_matrix(l) @ _xsh(l, theta) @ mp._j_matrix(l) @ _xsh(l, psi)
    np.testing.assert_allclose(mp.rotation_matrix_zyz(l, phi, theta, psi), matlab, atol=1e-12)
    np.testing.assert_allclose(mp.rotation_matrix(l, r), matlab, atol=1e-12)
    d = mp.rotation_matrix_zyz(
        l, np.array([phi, 0.1]), np.array([theta, 0.2]), np.array([psi, 0.3])
    )
    assert d.shape == (2, 2 * l + 1, 2 * l + 1)
    np.testing.assert_allclose(d[0] @ d[0].T, np.eye(2 * l + 1), atol=1e-12)


def test_rotated_block_moments_and_field():
    """Moments of a rotated block = D(R) @ moments; field = magpylib's rotated cuboid."""
    m = BR / MU0
    q = mp.uniform_cuboid_moments([[X, Y, Z]], [[0, 0, m]], 5)
    for _ in range(5):
        rot = Rotation.random(random_state=RNG.integers(1e9))
        rm = rot.as_matrix()
        qr = mp.uniform_cuboid_moments([[X, Y, Z]], [rm @ [0, 0, m]], 5, rotations=rm[None])
        for l in range(6):
            scale = np.abs(q[1]).max() * 0.02 ** max(l - 1, 0)
            np.testing.assert_allclose(mp.rotation_matrix(l, rm) @ q[l], qr[l], atol=1e-12 * scale)
        d = RNG.normal(size=(100, 3))
        pts = d / np.linalg.norm(d, axis=1)[:, None] * 0.1
        cub = magpy.magnet.Cuboid(polarization=(0, 0, BR), dimension=(X, Y, Z), orientation=rot)
        b = mp.multipole_field(pts, np.zeros((1, 3)), {l: qr[l][None] for l in (1, 3, 5)})
        ref = cub.getB(pts)
        assert np.linalg.norm(b - ref) / np.linalg.norm(ref) < 1e-5
