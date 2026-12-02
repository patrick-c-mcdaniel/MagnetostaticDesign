"""Discrete-option design: every variable picks one of a few precomputed options (plan S4.1).

Thesis Chapter 6 (the MR Cap) and Section 7.4 (the helmet shim array) both pose the
design as a discrete problem: each block position holds one of a small set of block
options (sizes, materials, small position shifts, or "empty"), the field of every
option is precomputed, and the design's field is their sum. MATLAB solved these with
the ``ga`` toolbox; this module has the same pieces in Python:

* :class:`DiscreteProblem`: the precomputed option fields, the base (target) field,
  the cost (range of the total field, ``cost_Buniform_nomean_Btarg.m``) and the
  optional minimum-mean constraint (``nlcon_Bmin_Btarg.m``);
* :func:`grid_shift_fields`: the Chapter 6 trick. A block's field map is computed once
  on a grid padded by the largest shift; the field of the same block moved by a whole
  number of grid steps is a shifted view of that map;
* :func:`tie_variables`: one variable for a group of positions (symmetry);
* :func:`optimize_ga`: a genetic algorithm in the style of MATLAB ``ga`` for integer
  problems (elitism, tournament selection, crossover, mutation, stall limit), with
  constraints handled by feasibility rules;
* :func:`polish`: steepest-descent over single-variable changes, a cheap local search
  that finishes a GA result;
* :func:`exhaustive_search`: the exact optimum of a tiny problem, for testing.

The field is a scalar per target point: the component along the field being designed
(for the shim array, the measured B0 direction).
"""

from __future__ import annotations

import itertools
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import OptimizeResult

__all__ = [
    "DiscreteProblem",
    "GALog",
    "exhaustive_search",
    "grid_shift_fields",
    "optimize_ga",
    "polish",
    "tie_variables",
]


# ----------------------------------------------------------------------------- problem


@dataclass
class DiscreteProblem:
    """Choose ``x[i]`` in ``0..n_options-1`` for every variable to make the field uniform.

    The field at the target points is ``base + sum_i fields[i, x[i]]``. The cost is its
    range (max - min); with ``mean_field_min`` the mean must be at least that value.

    Parameters
    ----------
    fields : (n_vars, n_options, n_points) array
        Field of every option of every variable (T). Option 0 is usually "empty"
        (zeros), but it doesn't have to be.
    base : (n_points,) array
        Field present regardless of the design (the measured field to shim, or the
        field of the fixed part of a magnet).
    mean_field_min : float, optional
        Constraint ``mean(field) >= mean_field_min``.
    """

    fields: np.ndarray
    base: np.ndarray
    mean_field_min: float | None = None

    def __post_init__(self) -> None:
        self.fields = np.asarray(self.fields, dtype=float)
        self.base = np.asarray(self.base, dtype=float)
        if self.fields.ndim != 3 or self.fields.shape[2] != self.base.shape[0]:
            raise ValueError("fields must have shape (n_vars, n_options, n_points) matching base")
        # base with every variable at option 0, and the change of every other option
        self._base0 = self.base + self.fields[:, 0, :].sum(axis=0)
        self._delta = (self.fields[:, 1:, :] - self.fields[:, :1, :]).reshape(-1, self.n_points)

    @classmethod
    def from_linear(
        cls,
        unit_fields: np.ndarray,
        option_values: Sequence[float] | np.ndarray,
        base: np.ndarray,
        mean_field_min: float | None = None,
    ) -> DiscreteProblem:
        """Options that scale one field per variable (e.g. dipole moments 0, m, 2m).

        ``unit_fields`` is (n_points, n_vars) (a dipole matrix), ``option_values`` the
        scale of each option, shape (n_options,) or (n_vars, n_options).
        """
        u = np.asarray(unit_fields, float)
        v = np.broadcast_to(
            np.asarray(option_values, float), (u.shape[1], np.shape(option_values)[-1])
        )
        return cls(v[:, :, None] * u.T[:, None, :], base, mean_field_min)

    @property
    def n_vars(self) -> int:
        return self.fields.shape[0]

    @property
    def n_options(self) -> int:
        return self.fields.shape[1]

    @property
    def n_points(self) -> int:
        return self.base.shape[0]

    def field(self, x: np.ndarray) -> np.ndarray:
        """Total field of a design (n_vars,) or of a population (P, n_vars), in T."""
        x = np.asarray(x, dtype=int)
        single = x.ndim == 1
        xx = np.atleast_2d(x)
        if xx.shape[1] != self.n_vars or xx.min() < 0 or xx.max() >= self.n_options:
            raise ValueError("designs must have n_vars entries in 0..n_options-1")
        k = self.n_options - 1
        onehot = np.zeros((xx.shape[0], self.n_vars * k))
        rows, cols = np.nonzero(xx > 0)
        onehot[rows, cols * k + xx[rows, cols] - 1] = 1.0
        b = self._base0 + onehot @ self._delta
        return b[0] if single else b

    def cost(self, x: np.ndarray) -> np.ndarray | float:
        """Range of the total field (T)."""
        b = self.field(x)
        c = np.ptp(b, axis=-1)
        return float(c) if np.ndim(c) == 0 else c

    def violation(self, x: np.ndarray) -> np.ndarray | float:
        """How far the mean field is below ``mean_field_min`` (0 if satisfied), T."""
        b = self.field(x)
        if self.mean_field_min is None:
            v = np.zeros(b.shape[:-1])
        else:
            v = np.maximum(0.0, self.mean_field_min - b.mean(axis=-1))
        return float(v) if np.ndim(v) == 0 else v

    def evaluate(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """``(cost, violation)`` of a population (P, n_vars), from one field evaluation."""
        b = self.field(np.atleast_2d(x))
        viol = (
            np.zeros(b.shape[0])
            if self.mean_field_min is None
            else np.maximum(0.0, self.mean_field_min - b.mean(axis=1))
        )
        return np.ptp(b, axis=1), viol


def tie_variables(problem: DiscreteProblem, groups: Sequence[Sequence[int]]) -> DiscreteProblem:
    """A problem with one variable per group: every member of a group takes the same option.

    Use it for symmetry (e.g. a block and its mirror image). Variables in no group are
    dropped (fixed at option 0, whose field moves into the base). Expand a solution
    with ``x_full[group] = x_tied[k]``.
    """
    fields = problem.fields
    used = np.zeros(problem.n_vars, bool)
    tied = []
    for g in groups:
        g = np.asarray(g, dtype=int)
        if used[g].any():
            raise ValueError("a variable appears in more than one group")
        used[g] = True
        tied.append(fields[g].sum(axis=0))
    base = problem.base + fields[~used, 0, :].sum(axis=0)
    return DiscreteProblem(np.stack(tied), base, problem.mean_field_min)


def grid_shift_fields(
    field_map: np.ndarray, shifts: Sequence[Sequence[int]], mask: np.ndarray, pad: int
) -> np.ndarray:
    """Fields of one block moved by whole grid steps (thesis Ch. 6), from one field map.

    ``field_map`` is the block's field on the target grid padded by ``pad`` cells on
    every side, shape ``(nx + 2 pad, ny + 2 pad, nz + 2 pad[, ...])``; ``mask`` is the
    (nx, ny, nz) target mask. Moving the block by ``s`` grid steps moves its field map
    by ``s``, so the field at target cell ``c`` is ``field_map[c + pad - s]``.

    Returns an array of shape ``(len(shifts), n_mask_points[, ...])``, in the order of
    NumPy boolean indexing (``geometry.ROI.points``).
    """
    shape = np.shape(mask)
    out = []
    for s in shifts:
        s = np.asarray(s, dtype=int)
        if np.any(np.abs(s) > pad):
            raise ValueError(f"shift {tuple(s)} exceeds the padding {pad}")
        sl = tuple(slice(pad - si, pad - si + n) for si, n in zip(s, shape, strict=True))
        out.append(field_map[sl][mask])
    return np.stack(out)


# ----------------------------------------------------------------------------- search


def exhaustive_search(problem: DiscreteProblem, batch: int = 4096) -> tuple[np.ndarray, float]:
    """Best feasible design by trying all ``n_options ** n_vars`` designs. Tiny problems only."""
    if problem.n_options**problem.n_vars > 5_000_000:
        raise ValueError("too many designs for an exhaustive search")
    best_x, best_c = None, np.inf
    it = itertools.product(range(problem.n_options), repeat=problem.n_vars)
    while chunk := list(itertools.islice(it, batch)):
        xs = np.array(chunk)
        c, v = problem.evaluate(xs)
        c[v > 0] = np.inf
        k = int(np.argmin(c))
        if c[k] < best_c:
            best_x, best_c = xs[k].copy(), float(c[k])
    if best_x is None:
        raise ValueError("no feasible design")
    return best_x, best_c


def polish(
    problem: DiscreteProblem, x: np.ndarray, *, max_moves: int = 100_000
) -> tuple[np.ndarray, int]:
    """Steepest descent over single-variable changes, until none lowers the cost.

    Each move tries every other option of every variable (all at once) and takes the
    one that lowers the range most while keeping the design feasible. Returns the
    improved design and the number of moves made.
    """
    x = np.asarray(x, dtype=int).copy()
    n, k = problem.n_vars, problem.n_options
    b = problem.field(x)
    for moves in range(max_moves):  # noqa: B007
        cur = problem.fields[np.arange(n), x]  # (n, P)
        # candidate fields: b - cur[i] + fields[i, o], for every (i, o)
        cand_max = np.full((n, k), np.inf)
        cand_min = np.full((n, k), -np.inf)
        cand_mean = np.zeros((n, k))
        for o in range(k):
            bb = b[None, :] - cur + problem.fields[:, o, :]
            cand_max[:, o] = bb.max(axis=1)
            cand_min[:, o] = bb.min(axis=1)
            cand_mean[:, o] = bb.mean(axis=1)
        cost = cand_max - cand_min
        cost[np.arange(n), x] = np.inf
        if problem.mean_field_min is not None:
            cost[cand_mean < problem.mean_field_min] = np.inf
        i, o = np.unravel_index(np.argmin(cost), cost.shape)
        if not cost[i, o] < np.ptp(b) * (1 - 1e-12):
            break
        b = b - cur[i] + problem.fields[i, o]
        x[i] = o
    return x, moves


@dataclass
class GALog:
    """Per-generation history kept by :func:`optimize_ga` (best feasible cost, T)."""

    generations: list[int] = field(default_factory=list)
    best_cost: list[float] = field(default_factory=list)
    mean_cost: list[float] = field(default_factory=list)
    seconds: list[float] = field(default_factory=list)


def _better(c1, v1, c2, v2):
    """Feasibility rules: feasible beats infeasible, then lower violation, then lower cost."""
    return np.where((v1 == 0) & (v2 == 0), c1 < c2, np.where(v1 == v2, c1 < c2, v1 < v2))


def _rank(c, v):
    return np.lexsort((c, v))


def optimize_ga(
    problem: DiscreteProblem,
    *,
    population_size: int = 150,
    max_generations: int = 2500,
    stall_generations: int = 100,
    tol: float = 1e-10,
    elite_fraction: float = 0.05,
    crossover_fraction: float = 0.8,
    mutation_rate: float | None = None,
    tournament_size: int = 2,
    initial_population: np.ndarray | None = None,
    seed: int | np.random.Generator | None = None,
    callback: Callable[[int, np.ndarray, float], None] | None = None,
    verbose: bool = False,
):
    """Genetic algorithm for a :class:`DiscreteProblem`, after MATLAB ``ga``.

    Each generation keeps the best ``elite_fraction`` of the population unchanged, fills
    ``crossover_fraction`` of the rest with uniform crossover of two tournament winners,
    and the remainder with mutated copies of tournament winners. Every child also
    mutates each variable with probability ``mutation_rate`` (default ``1 / n_vars``);
    mutated copies change at least one variable. A mutation picks a different option at
    random. Constraints use feasibility rules: a feasible design beats an infeasible
    one, and of two infeasible designs the one closer to feasible wins.

    The run stops after ``max_generations`` or when the best cost has improved by less
    than ``tol`` (relative) over the last ``stall_generations`` generations. The
    defaults are the settings of ``optrun_jotunn_200110_v05_3opts.m`` (population 150,
    2500 generations, stall limit 100, tolerance 1e-10). The initial population is
    uniformly random unless given (rows may be fewer than the population size; the
    rest is random).

    Returns ``(x, result, log)``, as :func:`magnetostatic_design.design.optimize`:
    the best design, a scipy ``OptimizeResult`` (``x``, ``fun``, ``violation``,
    ``nit``, ``nfev``, ``message``, ``success``) and a :class:`GALog`.
    """
    rng = np.random.default_rng(seed)
    n, k, p = problem.n_vars, problem.n_options, population_size
    rate = 1.0 / n if mutation_rate is None else mutation_rate
    n_elite = max(1, int(np.ceil(elite_fraction * p)))
    n_cross = round(crossover_fraction * (p - n_elite))
    n_mut = p - n_elite - n_cross

    pop = rng.integers(0, k, size=(p, n))
    if initial_population is not None:
        init = np.atleast_2d(np.asarray(initial_population, dtype=int))[:p]
        pop[: len(init)] = init
    cost, viol = problem.evaluate(pop)
    nfev = p

    def tournament(m):
        idx = rng.integers(0, p, size=(m, tournament_size))
        win = idx[:, 0]
        for j in range(1, tournament_size):
            ch = idx[:, j]
            take = _better(cost[ch], viol[ch], cost[win], viol[win])
            win = np.where(take, ch, win)
        return win

    log = GALog()
    t0 = time.perf_counter()
    history: list[float] = []
    message = "maximum number of generations reached"
    gen = 0
    for gen in range(1, max_generations + 1):
        order = _rank(cost, viol)
        elite = pop[order[:n_elite]]
        a, b = pop[tournament(n_cross)], pop[tournament(n_cross)]
        children = np.where(rng.random((n_cross, n)) < 0.5, a, b)
        mutants = pop[tournament(n_mut)].copy()
        # every mutant changes at least one variable
        force = np.zeros((n_mut, n), bool)
        force[np.arange(n_mut), rng.integers(0, n, n_mut)] = True
        kids = np.vstack([children, mutants])
        mask = rng.random(kids.shape) < rate
        mask[n_cross:] |= force
        if k > 1:
            kids[mask] = (kids[mask] + rng.integers(1, k, size=int(mask.sum()))) % k
        kc, kv = problem.evaluate(kids)
        nfev += len(kids)
        pop = np.vstack([elite, kids])
        cost = np.concatenate([cost[order[:n_elite]], kc])
        viol = np.concatenate([viol[order[:n_elite]], kv])

        best = _rank(cost, viol)[0]
        bc = float(cost[best]) if viol[best] == 0 else np.inf
        history.append(bc)
        log.generations.append(gen)
        log.best_cost.append(bc)
        feas = viol == 0
        log.mean_cost.append(float(cost[feas].mean()) if feas.any() else np.inf)
        log.seconds.append(time.perf_counter() - t0)
        if callback is not None:
            callback(gen, pop[best], bc)
        if verbose and (gen % 50 == 0 or gen == 1):
            print(f"gen {gen:5d}  best range {bc * 1e3:.4f} mT  ({log.seconds[-1]:.1f} s)")
        if gen > stall_generations:
            old = history[-1 - stall_generations]
            if np.isfinite(old) and (old - bc) <= tol * max(abs(old), 1e-300):
                message = "stall limit reached: best cost changed less than tol"
                break

    best = _rank(cost, viol)[0]
    x = pop[best].copy()
    result = OptimizeResult(
        x=x, fun=float(cost[best]), violation=float(viol[best]), nit=gen, nfev=nfev,
        message=message, success=bool(viol[best] == 0),
    )  # fmt: skip
    return x, result, log
