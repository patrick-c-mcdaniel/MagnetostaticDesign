"""Continuous B0 design: parametrization, symmetry, cost, constraints, optimizer (S3.1, S3.2)."""

import numpy as np
import pytest

from magnetostatic_design.buildable import find_intersections
from magnetostatic_design.design import (
    MagnetArrayProblem,
    MirrorSymmetry,
    moments_to_sizes_angles,
    optimize,
)
from magnetostatic_design.geometry import MU0, BlockArray
from magnetostatic_design.library import BlockLibrary

INCH = 0.0254
MMAX = 1.42 * INCH**3 / MU0


def _matlab_mred2mxyz(mred, imid, ipos, ineg):
    """Literal transcription of Mred2Mxyz.m (0-based index arrays)."""
    nm = len(imid)
    m = np.zeros(3 * (nm + len(ipos) + len(ineg)))
    m[3 * imid] = mred[0 : 2 * nm : 2]
    m[3 * imid + 2] = mred[1 : 2 * nm : 2]
    m[3 * ipos] = mred[2 * nm :: 3]
    m[3 * ineg] = mred[2 * nm :: 3]
    m[3 * ipos + 1] = mred[2 * nm + 1 :: 3]
    m[3 * ineg + 1] = -mred[2 * nm + 1 :: 3]
    m[3 * ipos + 2] = mred[2 * nm + 2 :: 3]
    m[3 * ineg + 2] = mred[2 * nm + 2 :: 3]
    return m


@pytest.fixture(scope="module")
def helmet(ref_root):
    from magnetostatic_design.geometry import ROI
    from magnetostatic_design.io import reference as ref

    r = ref.load_magnet_roi(root=ref_root)
    sym = MirrorSymmetry(326, r.idx_mid, r.idx_pos, r.idx_neg)
    mmax = np.full(326, MMAX)
    mmax[-30:] /= 2  # the 30 end blocks are half-size (Mmax_ID_2)
    lib = BlockLibrary.from_matlab(ref.load_block_correction_coefficients(root=ref_root))
    surf = ROI.from_reference(r, "surface")
    prob = MagnetArrayProblem(r.block_positions, surf.points, lib, mmax, 0.07, symmetry=sym)
    return prob, r, ref.load_optimization_result(root=ref_root), ref.load_block_spec(root=ref_root)


def test_symmetry_matches_matlab(helmet):
    prob, r, opt, _ = helmet
    sym = prob.symmetry
    x = np.random.default_rng(0).normal(size=sym.n_reduced)
    np.testing.assert_array_equal(
        sym.expand(x).ravel(), _matlab_mred2mxyz(x, r.idx_mid, r.idx_pos, r.idx_neg)
    )
    np.testing.assert_array_equal(sym.reduce(sym.expand(x)), x)
    assert sym.n_reduced == opt.x.size == 499


def test_saved_solution_maps_to_saved_block_spec(helmet):
    """R: Mout (MATLAB) -> sizes and angles = MagStruct_OptExample_200625 (with its psi)."""
    prob, _, opt, spec = helmet
    blocks = prob.blocks(opt.x)
    np.testing.assert_allclose(blocks.dimensions, spec.dimensions, atol=1e-15)
    np.testing.assert_allclose(blocks.euler_deg[:, 1], spec.theta_deg, atol=1e-10)
    dphi = (blocks.euler_deg[:, 0] - spec.phi_deg + 180) % 360 - 180
    np.testing.assert_allclose(dphi, 0, atol=1e-10)
    np.testing.assert_allclose(
        np.linalg.norm(prob.moments(opt.x), axis=1) / MMAX * INCH, spec.dimensions[:, 1]
    )


def test_cost_and_constraints_at_saved_solution(helmet):
    """R: the MATLAB cost and constraints at Mout (values recorded in docs/03_plan.md)."""
    prob, _, opt, _ = helmet
    s = prob.summary(opt.x)
    assert s["range (mT)"] == pytest.approx(0.7215, abs=2e-4)
    assert s["mean (mT)"] == pytest.approx(70.124, abs=2e-3)
    c = prob.constraint_values(opt.x)
    assert c["mean"][0] <= 0 and np.all(c["moment"] <= 0)
    assert prob.cost(opt.x) == pytest.approx(s["range (mT)"] * 1e-3)


def test_sizes_angles_from_moments():
    lib = BlockLibrary.analytic()
    m = np.array([[0, 0, MMAX / 2], [MMAX, 0, 0], [0, 0, 0], [0, -MMAX / 4, 0]])
    y, th, ph = moments_to_sizes_angles(m, lib)
    np.testing.assert_allclose(y, [INCH / 2, INCH, 0, INCH / 4])
    np.testing.assert_allclose(th, [0, np.pi / 2, 0, np.pi / 2])
    np.testing.assert_allclose(ph[[1, 3]], [0, -np.pi / 2])


def _toy_problem(n=16, seed=1):
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(n, 3))
    pos = d / np.linalg.norm(d, axis=1)[:, None] * 0.12
    u = rng.normal(size=(60, 3))
    pts = u / np.linalg.norm(u, axis=1)[:, None] * 0.03
    prob = MagnetArrayProblem(pos, pts, BlockLibrary.analytic(), MMAX, 0.02)
    x0 = rng.normal(size=3 * n) * MMAX * 0.3
    return prob, x0


def test_jacobian_matches_finite_differences():
    prob, x = _toy_problem()
    _, jac = prob.magnitude_and_jacobian(x)
    v = np.random.default_rng(2).normal(size=x.size) * MMAX * 1e-5
    fd = (np.linalg.norm(prob.field(x + v), axis=1) - np.linalg.norm(prob.field(x - v), axis=1)) / 2
    np.testing.assert_allclose(jac @ v, fd, rtol=1e-4, atol=1e-6 * np.abs(fd).max())


def test_field_matches_block_model():
    """The problem's field equals MultipoleArrayModel on the equivalent BlockArray."""
    from magnetostatic_design.model import MultipoleArrayModel

    prob, x = _toy_problem()
    blocks = prob.blocks(x)
    assert isinstance(blocks, BlockArray)
    model = MultipoleArrayModel.from_blocks(blocks, prob.points, prob.library)
    np.testing.assert_allclose(prob.field(x), model.field_of(blocks), rtol=1e-9, atol=1e-15)


def test_optimizer_reduces_range_and_respects_constraints():
    prob, x0 = _toy_problem()
    start = prob.summary(x0)
    x, res, log = optimize(prob, x0, maxiter=60)
    end = prob.summary(x)
    assert end["range (mT)"] < 0.5 * start["range (mT)"]
    assert end["mean (mT)"] >= 20 * (1 - 1e-4)
    assert end["max |m|/limit"] <= 1 + 1e-3
    assert len(log.iterations) == res.nit


def test_field_offset_is_added():
    prob, x = _toy_problem()
    b = prob.field(x)
    prob.field_offset = np.tile([0, 0, 1e-3], (len(prob.points), 1))
    np.testing.assert_allclose(prob.field(x), b + prob.field_offset)
    _, j = prob.magnitude_and_jacobian(x)
    assert j.shape == (len(prob.points), x.size)


@pytest.mark.slow
def test_optimizer_improves_saved_matlab_solution(helmet):
    """R: started from the saved MATLAB solution, the optimizer does not degrade it."""
    prob, _, opt, _ = helmet
    x, _, _ = optimize(prob, opt.x, maxiter=15)
    s = prob.summary(x)
    assert s["range (mT)"] < 0.7215
    assert s["mean (mT)"] >= 70 * (1 - 1e-4)
    assert s["max |m|/limit"] <= 1 + 1e-3


def test_overlap_gaps_agree_with_separating_axis_check(helmet):
    """The smooth gap used by the optimizer finds exactly the pairs find_intersections finds."""
    from magnetostatic_design.buildable import find_intersections

    prob, _, opt, spec = helmet
    pairs = prob.neighbor_pairs()
    saved = prob.psi.copy()
    try:
        for psi in (np.zeros(326), np.radians(spec.psi_deg) + np.pi / 2):
            prob.psi = psi
            gaps = prob.overlap_gaps(opt.x, pairs, softness=1e-9)
            found = {tuple(p) for p in pairs[gaps < 0]}
            assert found == set(find_intersections(prob.blocks(opt.x)))
    finally:
        prob.psi = saved


def test_overlap_jacobian_matches_finite_differences(helmet):
    prob, _, opt, _ = helmet
    pairs = prob.neighbor_pairs()
    jac = prob.overlap_jacobian(opt.x, pairs)
    v = np.random.default_rng(3).normal(size=opt.x.size) * MMAX * 1e-6
    fd = (prob.overlap_gaps(opt.x + v, pairs) - prob.overlap_gaps(opt.x - v, pairs)) / 2
    assert np.abs(jac @ v - fd).max() < 1e-2 * np.abs(fd).max()


@pytest.mark.parametrize("seed", [5, 9, 20])  # 9 and 20 stalled with overlaps before restarts
def test_optimizer_with_clearance_leaves_no_overlaps(seed):
    from magnetostatic_design.buildable import find_intersections

    # a tight ring: 1" blocks at 30 mm spacing, which can collide when they rotate
    n = 10
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    pos = np.column_stack([np.cos(ang), np.sin(ang), np.zeros(n)]) * 0.030 * n / (2 * np.pi)
    pts = np.random.default_rng(4).normal(size=(30, 3)) * 0.004
    prob = MagnetArrayProblem(pos, pts, BlockLibrary.analytic(), MMAX, 0.05)
    noise = np.random.default_rng(seed).normal(size=3 * n) * MMAX * 0.3
    x0 = np.tile([0, 0, 0.9 * MMAX], n) + noise
    assert find_intersections(prob.blocks(x0))  # the start overlaps
    x, _, _ = optimize(prob, x0, maxiter=300, clearance=0.0)
    # SLSQP often ends with "positive directional derivative" here; what matters is
    # that the result is feasible and better than the start
    assert not find_intersections(prob.blocks(x))
    assert prob.overlap_gaps(x, prob.neighbor_pairs(), softness=1e-9).min() > 0
    s = prob.summary(x)
    assert s["mean (mT)"] >= 50 * (1 - 1e-3)
    assert s["max |m|/limit"] <= 1 + 2e-3
    assert s["range (mT)"] < 0.5 * prob.summary(x0)["range (mT)"]


def test_refine_rounded_keeps_sizes_on_levels_and_recovers_field():
    from magnetostatic_design.buildable import round_sizes, size_levels
    from magnetostatic_design.design import refine_rounded

    n = 10
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    pos = np.column_stack([np.cos(ang), np.sin(ang), np.zeros(n)]) * 0.040 * n / (2 * np.pi)
    pts = np.random.default_rng(4).normal(size=(30, 3)) * 0.004
    prob = MagnetArrayProblem(pos, pts, BlockLibrary.analytic(), MMAX, 0.03)
    x0 = np.random.default_rng(1).normal(size=3 * n) * MMAX * 0.4
    x, _, _ = optimize(prob, x0, maxiter=200)
    levels = size_levels(5)
    plain, _ = round_sizes(prob.blocks(x), levels)
    plain_x = prob.symmetry.reduce(  # rounded sizes, directions unchanged
        prob.moments(x) * (plain.dimensions[:, 1] / prob.blocks(x).dimensions[:, 1])[:, None]
    )
    xr, info, _ = refine_rounded(prob, x, levels, full_solve_rounds=0, maxiter=200)
    y = prob.blocks(xr).dimensions[:, 1]
    on_level = np.abs(y[:, None] - levels[None, :]).min(axis=1)
    assert on_level.max() < 1e-6 * INCH
    # nearest rounding, except blocks rounded down to stay clear of their neighbors
    lower = np.isclose(y, plain.dimensions[:, 1] - INCH / 4, atol=1e-6 * INCH)
    same = np.isclose(y, plain.dimensions[:, 1], atol=1e-6 * INCH)
    assert np.all(same | lower)
    assert lower.sum() == info["n_rounded_down_for_overlaps"]
    assert prob.summary(xr)["range (mT)"] < 0.5 * prob.summary(plain_x)["range (mT)"]
    assert prob.summary(xr)["mean (mT)"] >= 30 * (1 - 1e-3)
    assert not find_intersections(prob.blocks(xr))
