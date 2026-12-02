"""From an optimized design to a buildable one (plan step S3.3).

* ``round_sizes``: round continuous block sizes to a set of purchasable sizes
  (``RoundToSet`` in ``Comsol_buildmodel_func_example_200625.m``);
* ``find_intersections``: overlapping block pairs (oriented-box separating-axis test);
* ``assign_psi``: choose the third Euler angle per block to remove intersections;
* ``save_block_spec`` / ``load_block_spec``: CSV or JSON export of a block array.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from magnetostatic_design.geometry import BlockArray, Material

__all__ = [
    "assign_psi",
    "find_intersections",
    "load_block_spec",
    "round_sizes",
    "save_block_spec",
    "size_levels",
]


def size_levels(n: int, max_size: float = 0.0254) -> np.ndarray:
    """``n`` evenly spaced sizes from 0 to ``max_size`` (as the MATLAB ``ydisc``)."""
    return np.linspace(0.0, max_size, n)


def round_sizes(
    blocks: BlockArray, levels: np.ndarray, axis: int = 1
) -> tuple[BlockArray, dict[str, float]]:
    """Round each block's edge along ``axis`` to the nearest of ``levels``.

    Returns the rounded blocks and a summary: the RMS and max rounding error (m), and the
    number of distinct sizes used (excluding 0, i.e. empty slots).
    """
    lv = np.sort(np.asarray(levels, float))
    d = blocks.dimensions.copy()
    k = np.abs(d[:, axis, None] - lv[None, :]).argmin(axis=1)
    err = lv[k] - d[:, axis]
    d[:, axis] = lv[k]
    used = np.unique(d[:, axis][d[:, axis] > 0])
    info = {
        "rms_error_m": float(np.sqrt(np.mean(err**2))),
        "max_error_m": float(np.abs(err).max()),
        "n_sizes_used": len(used),
    }
    return blocks.with_dimensions(d), info


# ----------------------------------------------------------------------- intersections


def _boxes_overlap(c1, r1, h1, c2, r2, h2, tol: float) -> bool:
    """Separating-axis test for two oriented boxes (center, rotation, half sizes)."""
    axes = [r1[:, i] for i in range(3)] + [r2[:, i] for i in range(3)]
    for i in range(3):
        for j in range(3):
            a = np.cross(r1[:, i], r2[:, j])
            n = np.linalg.norm(a)
            if n > 1e-12:
                axes.append(a / n)
    t = c2 - c1
    for a in axes:
        p1 = np.sum(h1 * np.abs(r1.T @ a))
        p2 = np.sum(h2 * np.abs(r2.T @ a))
        if abs(t @ a) > p1 + p2 - tol:
            return False
    return True


def find_intersections(
    blocks: BlockArray, clearance: float = 0.0, indices: np.ndarray | None = None
) -> list[tuple[int, int]]:
    """Pairs (i, j), i < j, of present blocks that overlap.

    ``clearance`` (m) grows every block by that much on each face first, so pairs closer
    than ``2 * clearance`` also count (useful with a holder wall or tolerance). With
    ``indices``, only pairs involving those blocks are checked.
    """
    present = np.flatnonzero(blocks.present)
    half = blocks.dimensions / 2 + clearance
    radius = np.linalg.norm(half, axis=1)
    rots = blocks.rotations.as_matrix()
    tree = cKDTree(blocks.positions[present])
    pairs = tree.query_pairs(2 * radius[present].max())
    focus = None if indices is None else set(int(i) for i in indices)
    out = []
    for a, b in pairs:
        i, j = sorted((int(present[a]), int(present[b])))
        if focus is not None and i not in focus and j not in focus:
            continue
        if np.linalg.norm(blocks.positions[i] - blocks.positions[j]) > radius[i] + radius[j]:
            continue
        if _boxes_overlap(
            blocks.positions[i], rots[i], half[i], blocks.positions[j], rots[j], half[j], 0.0
        ):
            out.append((i, j))
    return sorted(out)


def assign_psi(
    blocks: BlockArray,
    candidates_deg: np.ndarray | None = None,
    clearance: float = 0.0,
    max_passes: int = 5,
    partners: np.ndarray | None = None,
) -> tuple[BlockArray, list[tuple[int, int]]]:
    """Change psi (rotation about each block's magnetization axis) to remove overlaps.

    Greedy: for each overlapping pair, try the candidate psi values (offsets from the
    current psi, smallest first) on one block, then the other, and keep the first that
    clears all of that block's overlaps. psi doesn't change a block's dipole, but it does
    change its higher multipoles, so re-check the field afterwards (full solve).

    ``partners`` (optional, one index per block) keeps a mirror symmetry: when block k
    gets psi offset d, block ``partners[k]`` gets offset -d (mirroring y -> -y maps
    Rz(phi) Rx(theta) Rz(psi) to Rz(-phi) Rx(theta) Rz(-psi), up to the box's 180 degree
    symmetry). A trial is kept only if it clears both blocks. Blocks that are their own
    partner (on the mirror plane) only try psi offsets of +-90 degrees.

    Returns the new blocks and the pairs that still overlap.
    """
    cand = np.arange(-90, 91, 5.0) if candidates_deg is None else np.asarray(candidates_deg)
    cand = cand[np.argsort(np.abs(cand), kind="stable")]
    cand = cand[cand != 0]
    euler = blocks.euler_deg.copy()
    n = len(euler)
    partner = np.arange(n) if partners is None else np.asarray(partners, int)
    present = blocks.present
    half = blocks.dimensions / 2 + clearance
    radius = np.linalg.norm(half, axis=1)
    pos = blocks.positions
    tree = cKDTree(pos)
    neigh = [
        [j for j in tree.query_ball_point(pos[i], radius[i] + radius.max()) if j != i]
        for i in range(n)
    ]

    def rot(e):
        return Rotation.from_euler("ZXZ", e, degrees=True).as_matrix()

    rots = rot(euler)

    def clashes(i, rots):
        if not present[i]:
            return []
        return [
            j
            for j in neigh[i]
            if present[j]
            and np.linalg.norm(pos[i] - pos[j]) <= radius[i] + radius[j]
            and _boxes_overlap(pos[i], rots[i], half[i], pos[j], rots[j], half[j], 0.0)
        ]

    for _ in range(max_passes):
        bad = [(i, j) for i in range(n) for j in clashes(i, rots) if i < j]
        if not bad:
            break
        for i, j in bad:
            if j not in clashes(i, rots):
                continue
            for k in (j, i):
                for d in cand:
                    if partners is not None and partner[k] == k and abs(d) != 90:
                        continue  # a block on the mirror plane keeps its symmetry
                    group = sorted({int(k), int(partner[k])})
                    trial = euler.copy()
                    trial[k, 2] += d
                    if partner[k] != k:
                        trial[partner[k], 2] -= d
                    tr = rots.copy()
                    tr[group] = rot(trial[group])
                    if not any(clashes(g, tr) for g in group):
                        euler, rots = trial, tr
                        break
                else:
                    continue
                break
    current = BlockArray(blocks.positions, blocks.dimensions, euler, blocks.material)
    return current, find_intersections(current, clearance)


# ----------------------------------------------------------------------------- export

_FIELDS = ["x_m", "y_m", "z_m", "size_x_m", "size_y_m", "size_z_m", "phi_deg", "theta_deg",
           "psi_deg"]  # fmt: skip


def save_block_spec(blocks: BlockArray, path: str | Path) -> None:
    """Write a block array as CSV (one row per block) or JSON (by file extension).

    Angles follow the block-spec convention ``R = Rz(phi) Rx(theta) Rz(psi)``, with each
    block magnetized along its local +z. JSON also stores the material.
    """
    path = Path(path)
    rows = np.column_stack([blocks.positions, blocks.dimensions, blocks.euler_deg])
    if path.suffix.lower() == ".json":
        mat = blocks.material
        doc = {
            "convention": "R = Rz(phi) Rx(theta) Rz(psi); magnetized along local +z; SI units",
            "material": {"name": mat.name, "remanence_T": mat.remanence, "mu_r": mat.mu_r},
            "blocks": [dict(zip(_FIELDS, map(float, r), strict=True)) for r in rows],
        }
        path.write_text(json.dumps(doc, indent=1))
    else:
        with path.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(_FIELDS)
            w.writerows(rows.tolist())


def load_block_spec(path: str | Path, material: Material | None = None) -> BlockArray:
    """Read a block array written by ``save_block_spec``."""
    path = Path(path)
    if path.suffix.lower() == ".json":
        doc = json.loads(path.read_text())
        rows = np.array([[b[k] for k in _FIELDS] for b in doc["blocks"]])
        m = doc.get("material")
        if material is None and m:
            material = Material(m["remanence_T"], m["mu_r"], m["name"])
    else:
        rows = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return BlockArray(rows[:, 0:3], rows[:, 3:6], rows[:, 6:9], material or Material())
