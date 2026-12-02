"""Discrete-option design and the genetic optimizer (plan step S4.1)."""

import numpy as np
import pytest

from magnetostatic_design.discrete import (
    DiscreteProblem,
    exhaustive_search,
    grid_shift_fields,
    optimize_ga,
    polish,
    tie_variables,
)
from magnetostatic_design.shim import dipole_field_matrix


def _random_problem(n_vars, n_options, n_points=40, seed=0, mean_field_min=None):
    rng = np.random.default_rng(seed)
    fields = rng.normal(size=(n_vars, n_options, n_points))
    fields[:, 0] = 0.0
    base = rng.normal(size=n_points) * 2
    return DiscreteProblem(fields, base, mean_field_min)


def test_field_is_base_plus_selected_options():
    p = _random_problem(5, 3, seed=1)
    x = np.array([0, 2, 1, 1, 0])
    want = p.base + sum(p.fields[i, x[i]] for i in range(5))
    np.testing.assert_allclose(p.field(x), want, atol=1e-12)
    pop = np.array([x, [2, 2, 2, 2, 2]])
    np.testing.assert_allclose(p.field(pop)[0], want, atol=1e-12)
    assert p.cost(x) == pytest.approx(np.ptp(want))


def test_from_linear_scales_one_field_per_variable():
    rng = np.random.default_rng(2)
    unit = rng.normal(size=(30, 4))
    p = DiscreteProblem.from_linear(unit, [0.0, 0.5, 1.0], np.zeros(30))
    x = np.array([2, 0, 1, 2])
    np.testing.assert_allclose(p.field(x), unit @ np.array([1.0, 0, 0.5, 1.0]), atol=1e-12)


def test_toy_problem_known_optimum():
    """A: the base field is made so that one design cancels it exactly (range 0)."""
    p = _random_problem(12, 3, seed=3)
    x_star = np.random.default_rng(4).integers(0, 3, 12)
    p = DiscreteProblem(p.fields, 5.0 - (p.field(x_star) - p.base), None)
    assert p.cost(x_star) == pytest.approx(0.0, abs=1e-12)
    x, _res, log = optimize_ga(
        p, population_size=100, max_generations=400, stall_generations=60, seed=0
    )
    x, _ = polish(p, x)
    np.testing.assert_array_equal(x, x_star)
    assert p.cost(x) < 1e-12
    assert log.best_cost == sorted(log.best_cost, reverse=True)  # elitism: never worse


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_ga_matches_exhaustive_search(seed):
    """C: on a tiny instance (3^7 designs) the GA finds the exhaustive optimum."""
    p = _random_problem(7, 3, seed=10 + seed)
    _x_ex, c_ex = exhaustive_search(p)
    x, res, _ = optimize_ga(
        p, population_size=60, max_generations=300, stall_generations=80, seed=seed
    )
    assert res.fun == pytest.approx(c_ex, rel=1e-12)
    assert p.cost(x) == pytest.approx(c_ex, rel=1e-12)


def test_mean_constraint_is_respected():
    """C: with an active mean constraint the GA returns the constrained optimum."""
    p = _random_problem(7, 3, seed=20)
    free_x, _ = exhaustive_search(p)
    free_mean = float(p.field(free_x).mean())
    max_mean = float(p.base.mean() + p.fields.mean(axis=2).max(axis=1).sum())
    bound = 0.5 * (free_mean + max_mean)  # excludes the unconstrained optimum
    pc = DiscreteProblem(p.fields, p.base, bound)
    _x_ex, c_ex = exhaustive_search(pc)
    assert c_ex > p.cost(free_x)
    x, res, _ = optimize_ga(pc, population_size=60, max_generations=300, seed=1)
    assert res.success and pc.violation(x) == 0.0
    assert pc.field(x).mean() >= bound
    assert res.fun == pytest.approx(c_ex, rel=1e-12)


def test_polish_reaches_a_local_optimum():
    p = _random_problem(20, 3, seed=5)
    x0 = np.zeros(20, int)
    x, moves = polish(p, x0)
    assert moves > 0 and p.cost(x) < p.cost(x0)
    for i in range(20):  # no single change improves it
        for o in range(3):
            y = x.copy()
            y[i] = o
            assert p.cost(y) >= p.cost(x) - 1e-12


def test_tie_variables():
    p = _random_problem(6, 3, seed=6)
    groups = [[0, 3], [1, 4], [2]]  # variable 5 is dropped (fixed at option 0)
    t = tie_variables(p, groups)
    assert t.n_vars == 3
    xt = np.array([2, 1, 0])
    full = np.zeros(6, int)
    for g, o in zip(groups, xt, strict=True):
        full[g] = o
    np.testing.assert_allclose(t.field(xt), p.field(full), atol=1e-12)


def test_grid_shift_fields_equals_moved_dipole():
    """A: the shifted padded field map equals the field of the moved dipole (Ch. 6 trick)."""
    h, pad, n = 5e-3, 2, 9
    ax = (np.arange(-pad, n + pad) - n // 2) * h
    gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
    grid = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    src = np.array([[0.0, 0.0, 0.09]])
    m = np.array([[0.3, -0.2, 1.0]])
    fmap = dipole_field_matrix(grid, src, m)[:, :, 0].reshape((*gx.shape, 3))
    inner = (slice(pad, pad + n),) * 3
    mask = np.zeros((n, n, n), bool)
    mask[1:-1, ::2, 2:] = True
    pts = np.column_stack([gx[inner][mask], gy[inner][mask], gz[inner][mask]])
    shifts = [(0, 0, 0), (1, 0, 0), (-2, 1, 2), (0, -1, -1)]
    got = grid_shift_fields(fmap, shifts, mask, pad)
    for s, g in zip(shifts, got, strict=True):
        want = dipole_field_matrix(pts, src + h * np.array(s), m)[:, :, 0]
        np.testing.assert_allclose(g, want, rtol=1e-12, atol=1e-18)
    with pytest.raises(ValueError):
        grid_shift_fields(fmap, [(3, 0, 0)], mask, pad)


def test_exhaustive_search_rejects_large_problems():
    with pytest.raises(ValueError):
        exhaustive_search(_random_problem(20, 3))
