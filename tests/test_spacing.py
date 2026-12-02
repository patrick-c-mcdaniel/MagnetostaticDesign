"""Minimum winding spacing, wire smoothing and the flat coil map (plan step S5.7)."""

import numpy as np
import pytest

from magnetostatic_design.coils import (
    CoilMesh,
    Contour,
    StreamFunctionDesign,
    annulus_mesh,
    best_level_offset,
    capped_least_squares,
    contour_levels,
    current_density,
    current_density_operator,
    fold_factors,
    helmet_coil_mesh,
    isocontours,
    min_wire_spacing,
    project_to_mesh,
    smooth,
    smooth_wires,
    winding_spacing,
    wire_field,
)
from magnetostatic_design.viz import flat_coordinates


def _plate(n=12, size=0.1):
    """Flat square plate in the z = 0 plane, faces toward +z."""
    g = np.linspace(0, size, n + 1)
    x, y = np.meshgrid(g, g, indexing="ij")
    v = np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)])
    idx = np.arange(v.shape[0]).reshape(n + 1, n + 1)
    a, b, c, d = idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]
    f = np.vstack([np.column_stack([a.ravel(), b.ravel(), c.ravel()]),
                   np.column_stack([a.ravel(), c.ravel(), d.ravel()])])  # fmt: skip
    return CoilMesh(v, f)


def _folded(n=12, size=0.1):
    """Two plates meeting at a right angle along the y axis (an L in the x-z plane)."""
    p = _plate(n, size)
    v2 = p.vertices.copy()
    v2[:, [0, 2]] = np.column_stack([np.zeros(len(v2)), v2[:, 0]])
    from magnetostatic_design.coils import merge_meshes

    return merge_meshes(p, CoilMesh(v2, p.faces[:, ::-1]))


@pytest.fixture(scope="module")
def small_gx():
    """A coarse Gx-like design (helmet with annulus) with a spherical target."""
    mesh = helmet_coil_mesh(r_cyl=0.177, r_sph=0.192, annulus_width=0.03, n_circ=24)
    rng = np.random.default_rng(0)
    u = rng.normal(size=(300, 3))
    pts = 0.08 * u / np.linalg.norm(u, axis=1, keepdims=True)
    return StreamFunctionDesign(mesh, pts, 0.5e-3 * pts[:, 0], "z")


def test_current_density_operator_matches_current_density(small_gx):
    d = small_gx
    psi = np.random.default_rng(1).normal(size=d.mesh.n_vertices)
    j = (current_density_operator(d.mesh) @ psi).reshape(-1, 3)
    np.testing.assert_allclose(j, current_density(d.mesh, psi), atol=1e-12)


def test_winding_spacing_of_a_uniform_current():
    m = _plate()
    psi = 10.0 * m.vertices[:, 0]  # |J| = 10 A/m everywhere
    s = winding_spacing(m, psi, 9)  # step = 1 A / 10
    np.testing.assert_allclose(s, (1.0 / 10) / 10, rtol=1e-9)


def test_capped_least_squares_respects_the_cap():
    rng = np.random.default_rng(2)
    a = rng.normal(size=(40, 12))
    b = rng.normal(size=40)
    g = rng.normal(size=(3 * 6, 12))
    h = a.T @ a + 1e-3 * np.eye(12)
    free = np.linalg.solve(h, a.T @ b)
    peak = np.linalg.norm((g @ free).reshape(-1, 3), axis=1).max()
    x, info = capped_least_squares(h, a.T @ b, g, 0.5 * peak, tol=1e-6)
    norms = np.linalg.norm((g @ x).reshape(-1, 3), axis=1)
    assert norms.max() <= 0.5 * peak * (1 + 1e-3)
    assert info["peak_ratio"] <= 1 + 1e-3
    # a loose cap changes nothing
    x2, _ = capped_least_squares(h, a.T @ b, g, 2 * peak, tol=1e-8)
    np.testing.assert_allclose(x2, free, rtol=1e-5, atol=1e-8)


def test_fold_factors_near_a_right_angle():
    m = _folded()
    f = fold_factors(m, 0.01)
    c = m.centroids
    dist_to_fold = np.hypot(c[:, 0], c[:, 2])  # the fold is the y axis
    assert np.allclose(f[dist_to_fold < 0.005], np.sin(np.pi / 4))
    assert np.all(f[dist_to_fold > 0.03] == 1.0)


def test_solve_min_spacing_spreads_the_wires(small_gx):
    d = small_gx
    psi0 = d.solve(1e-6)
    s0 = winding_spacing(d.mesh, psi0, 20).min()
    target = 2.5 * s0
    psi, info = d.solve_min_spacing(1e-6, target, 20)
    assert info["min_spacing_unconstrained_m"] == pytest.approx(s0)
    assert info["min_spacing_m"] >= target * 0.99
    assert info["faces_near_folds"] > 0
    fit0 = np.linalg.norm(d.field(psi0)[:, 2] - d.target)
    fit = np.linalg.norm(d.field(psi)[:, 2] - d.target)
    assert fit >= fit0  # the cap can only cost fit
    # with the best level offset, the wires (3D distance) keep the spacing
    off, spacing = best_level_offset(d.mesh, psi, 20)
    cs = isocontours(d.mesh, psi, contour_levels(psi, 20, offset=off))
    assert min_wire_spacing(cs)[0] == pytest.approx(spacing)
    assert spacing >= 0.97 * target


def test_contour_levels_offset():
    psi = np.array([0.0, 11.0])
    np.testing.assert_allclose(contour_levels(psi, 10), np.arange(1, 11))
    np.testing.assert_allclose(contour_levels(psi, 10, offset=0.25), np.arange(1, 11) + 0.25)
    np.testing.assert_allclose(contour_levels(psi, 11, "centered", -0.5), np.arange(11))
    with pytest.raises(ValueError):
        contour_levels(psi, 10, offset=0.7)


def _circle(r, n=40, z=0.0, jitter=0.0, seed=0):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    rr = r + jitter * np.random.default_rng(seed).uniform(-1, 1, n)
    return Contour(np.column_stack([rr * np.cos(t), rr * np.sin(t), np.full(n, z)]), 1.0, True)


def test_min_wire_spacing_of_concentric_circles():
    d, pair = min_wire_spacing([_circle(0.05), _circle(0.053), _circle(0.06)])
    assert pair == (0, 1)
    # chords of the 40-gon: the inner one bulges toward the outer one by at most r(1 - cos)
    assert 0.003 - 0.053 * (1 - np.cos(np.pi / 40)) - 1e-6 <= d <= 0.003 + 1e-6


def test_smooth_removes_kinks_without_shrinking():
    c = _circle(0.05, n=400, jitter=5e-4)
    s = smooth(c, width=5e-3, step=1e-3)
    r = np.linalg.norm(s.points[:, :2], axis=1)
    assert abs(r.mean() - 0.05) < 5e-5  # 2G - G² keeps the radius (a plain Gaussian: ~0.25 mm)
    assert r.std() < 0.3 * np.linalg.norm(c.points[:, :2], axis=1).std()
    assert s.closed and s.level == c.level


def test_smooth_keeps_open_ends_and_projects_onto_the_mesh():
    m = _plate()
    t = np.linspace(0.01, 0.09, 50)
    p = np.column_stack([t, 0.05 + 1e-3 * np.sin(40 * t), np.full_like(t, 2e-3)])
    s = smooth(Contour(p, 0.5, False), m, width=4e-3, step=2e-3)
    np.testing.assert_allclose(s.points[[0, -1], :2], p[[0, -1], :2])
    np.testing.assert_allclose(s.points[:, 2], 0, atol=1e-12)  # moved onto the plate
    q = project_to_mesh(m, np.array([[0.05, 0.05, 0.01], [0.2, 0.05, 0.0]]))
    np.testing.assert_allclose(q, [[0.05, 0.05, 0], [0.1, 0.05, 0]], atol=1e-12)


def test_smooth_wires_keep_the_spacing():
    # jagged neighbours 3 mm apart: smoothing alone would pull a hairpin-free pair closer
    # only through the jitter; with min_spacing no pair gets below it
    cs = [_circle(0.05 + k * 3e-3, n=60, jitter=1.4e-3 * (k % 2), seed=k) for k in range(4)]
    d0 = min_wire_spacing(cs)[0]
    s = smooth_wires(cs, width=5e-3, step=1e-3, min_spacing=d0)
    assert min_wire_spacing(s)[0] >= d0 - 1e-5
    tiny = Contour(np.array([[0, 0, 0], [1e-4, 0, 0], [0, 1e-4, 0]]), 1.0, True)
    assert len(smooth_wires([*cs, tiny], width=5e-3)) == 4


def test_smoothing_keeps_the_field_of_a_loop():
    c = _circle(0.05, n=200, jitter=3e-4)
    s = smooth(c, width=5e-3, step=1e-3)
    pts = np.array([[0, 0, z] for z in (0.0, 0.02, 0.05)])
    b0, b1 = wire_field([c], 1.0, pts), wire_field([s], 1.0, pts)
    np.testing.assert_allclose(b1, b0, atol=2e-3 * np.abs(b0).max())


def test_flat_coordinates():
    pts = np.array([[-1.0, 0, 0], [0, 0, 1.0], [0, 1.0, 0], [1.0, 0, 0.0001]])
    uv = flat_coordinates(pts)
    np.testing.assert_allclose(uv[0], 0, atol=1e-12)  # the crown at the center
    np.testing.assert_allclose(uv[1], [0, 90], atol=1e-9)  # +z up
    np.testing.assert_allclose(uv[2], [90, 0], atol=1e-9)  # +y right
    assert np.linalg.norm(uv[3]) == pytest.approx(180, abs=0.01)
    m = annulus_mesh(0.0, 0.05, 0.1, 4, 32)
    m2 = flat_coordinates(m.vertices, m)
    assert np.all(np.isfinite(m2))
