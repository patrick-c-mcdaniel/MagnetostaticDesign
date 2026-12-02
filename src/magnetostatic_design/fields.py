"""Magnetic field of block arrays, with or without the magnets' material response.

Two models are available:

* **Rigid magnets** (``material_response=False``): every block keeps its remanent
  polarization ``Br``; fields come from magpylib's closed-form cuboid solution.
* **Material response** (default): each block is a linear magnet with
  ``B = mu0 * mu_r * H + Br``. The polarization of every block is solved
  self-consistently, including self-demagnetization and the blocks' mutual
  interaction, with ``magpylib-material-response`` (method of moments on cells).
  This replaces the COMSOL simulation of the final design.

All ``magpylib-material-response`` calls go through this module, because that
package is still alpha and its API may change (``docs/02_requirements.md``, N6).
"""

from __future__ import annotations

import magpylib as magpy
import numpy as np

from magnetostatic_design.geometry import BlockArray

__all__ = ["compute_field", "solve", "to_magpylib"]


def to_magpylib(blocks: BlockArray, *, with_susceptibility: bool = False) -> magpy.Collection:
    """Convert a :class:`BlockArray` to a magpylib ``Collection`` of ``Cuboid`` magnets.

    Blocks with zero volume are skipped.
    """
    rot = blocks.rotations
    mags = []
    for i in np.flatnonzero(blocks.present):
        cub = magpy.magnet.Cuboid(
            polarization=(0.0, 0.0, blocks.material.remanence),
            dimension=blocks.dimensions[i],
            position=blocks.positions[i],
            orientation=rot[i],
            style_label=f"block {i}",
        )
        if with_susceptibility:
            cub.susceptibility = blocks.material.susceptibility
        mags.append(cub)
    return magpy.Collection(*mags, style_label="block array")


def solve(
    blocks: BlockArray, *, material_response: bool = True, cells_per_block: int = 1
) -> magpy.Collection:
    """Return a magpylib source for the block array, optionally with its material response solved.

    Parameters
    ----------
    blocks : BlockArray
    material_response : bool
        Solve for self- and mutual demagnetization (linear, ``mu_r`` from the material).
    cells_per_block : int
        Cells per block for the solver. 1 treats each block as uniformly magnetized,
        which already matches the COMSOL reference to < 0.1% for the Chapter 7 design.
        More cells resolve non-uniform polarization inside blocks, at a cost that
        grows quickly (dense solver).
    """
    if not material_response or blocks.material.susceptibility == 0:
        return to_magpylib(blocks)

    from magpylib_material_response import disable_logging, solve_cells
    from magpylib_material_response.meshing import mesh_Cuboid

    disable_logging()
    col = to_magpylib(blocks, with_susceptibility=True)
    if cells_per_block > 1:
        children = list(col.children)
        col.remove(*children)
        col = magpy.Collection(*[mesh_Cuboid(c, target_elems=cells_per_block) for c in children])
    return solve_cells(col)


def compute_field(
    blocks: BlockArray,
    points: np.ndarray,
    *,
    material_response: bool = True,
    cells_per_block: int = 1,
) -> np.ndarray:
    """Flux density B (T) of the block array at ``points`` (shape (M, 3), m).

    Points must lie outside the magnets. See :func:`solve` for the parameters.
    """
    source = solve(blocks, material_response=material_response, cells_per_block=cells_per_block)
    return np.asarray(magpy.getB(source, np.asarray(points, dtype=float)))
