"""Export of block arrays to triangle meshes and STL files.

Three kinds of solids are produced for each block, mirroring the MATLAB scripts
``gen_STL_Blocks_example_200625.m`` / ``Mspec2blocks_plug.m`` /
``Mspec2blocks_cof_exttol.m``. They are meant for boolean operations in CAD with
the magnet former (see ``matlab/InventorFiles/MagnetArray``):

``"blocks"``
    The magnet blocks themselves.
``"plugs"``
    Each block grown by a clearance ``tolerance`` on every side, with one face (the
    *opening face*) pushed a further ``plug_height`` outward. This carves the pocket
    plus an insertion channel out of the former.
``"coffers"``
    A shell-sized box around each block (``tolerance + wall`` thicker on every side,
    plus ``extension``), whose opening face is pulled back to just past the block
    surface. These are added to the former so that every pocket has walls.

Opening faces are numbered as in the MATLAB code (local axes of the block):
1 = +z, 2 = +x, 3 = -z, 4 = -x, 5 = -y, 6 = +y, and 0 = none.
"""

from __future__ import annotations

from pathlib import Path
from typing import Literal

import numpy as np
import trimesh

from magnetostatic_design.geometry import BlockArray

__all__ = ["auto_opening_faces", "block_mesh", "write_stl"]

# Corner signs in the MATLAB vertex order (gen_facver*.m).
_CORNER_SIGNS = np.array(
    [
        [-1, -1, +1],
        [-1, +1, +1],
        [+1, +1, +1],
        [+1, -1, +1],
        [-1, -1, -1],
        [-1, +1, -1],
        [+1, +1, -1],
        [+1, -1, -1],
    ],
    dtype=float,
)
# Triangles (0-based) in the MATLAB order; wound with outward normals.
# fmt: off
_TRIANGLES = np.array([
    [1, 4, 2], [3, 2, 4],  # +z
    [4, 8, 3], [7, 3, 8],  # +x
    [8, 5, 7], [6, 7, 5],  # -z
    [5, 1, 6], [2, 6, 1],  # -x
    [5, 8, 1], [4, 1, 8],  # -y
    [6, 2, 7], [3, 7, 2],  # +y
]) - 1
# fmt: on
# Opening face number -> (local axis index, sign).
_FACES = {1: (2, +1), 2: (0, +1), 3: (2, -1), 4: (0, -1), 5: (1, -1), 6: (1, +1)}

Kind = Literal["blocks", "plugs", "coffers"]


def auto_opening_faces(blocks: BlockArray, center: np.ndarray | None = None) -> np.ndarray:
    """Pick, per block, the face whose outward normal points most directly away from ``center``.

    For a magnet array built on a former around the ROI, this is the face through
    which the block is inserted. ``center`` defaults to the origin.
    """
    center = np.zeros(3) if center is None else np.asarray(center, dtype=float)
    radial = blocks.positions - center
    radial /= np.linalg.norm(radial, axis=1, keepdims=True)
    rot = blocks.rotations.as_matrix()  # columns are the local axes in global coordinates
    scores = np.empty((len(blocks), 6))
    for face, (axis, sign) in _FACES.items():
        scores[:, face - 1] = sign * np.einsum("ni,ni->n", rot[:, :, axis], radial)
    return np.argmax(scores, axis=1) + 1


def _half_extents(
    blocks: BlockArray,
    kind: Kind,
    tolerance: float,
    plug_height: float,
    wall: float,
    extension: float,
    opening_faces: np.ndarray,
) -> np.ndarray:
    """Per-corner local coordinates, shape (N, 8, 3), following the MATLAB construction."""
    half = blocks.dimensions / 2.0
    if kind == "blocks":
        outer, opening = half, None
    elif kind == "plugs":
        outer = half + tolerance
        # MATLAB: the opening face sits at (size + 2 tol)/2 + hplug from the center
        opening = half + tolerance + plug_height
    elif kind == "coffers":
        outer = half + tolerance + wall + extension
        opening = half + extension
    else:
        raise ValueError(f"unknown kind {kind!r}")

    local = _CORNER_SIGNS[None, :, :] * outer[:, None, :]
    if opening is not None:
        for face, (axis, sign) in _FACES.items():
            sel = np.flatnonzero(opening_faces == face)
            if sel.size == 0:
                continue
            on_face = _CORNER_SIGNS[:, axis] == sign
            local[np.ix_(sel, on_face, [axis])] = sign * opening[sel, axis][:, None, None]
    return local


def block_mesh(
    blocks: BlockArray,
    kind: Kind = "blocks",
    *,
    tolerance: float = 0.0,
    plug_height: float = 0.0,
    wall: float = 3e-3,
    extension: float = 0.5e-3,
    opening_faces: np.ndarray | None = None,
    include_empty: bool = False,
) -> trimesh.Trimesh:
    """Triangle mesh (one closed box per block) of the requested ``kind``.

    Parameters
    ----------
    blocks : BlockArray
    kind : {"blocks", "plugs", "coffers"}
        See the module docstring.
    tolerance : float, m
        Clearance between block and pocket (``TOLblk`` in MATLAB; 0.2 mm in the example).
    plug_height : float, m
        Extra length of the plug beyond the grown opening face (``HPLUG``; 26 mm).
    wall : float, m
        Coffer wall thickness (``t_coffer``; 3 mm).
    extension : float, m
        Coffer extension tolerance (``EXTTOL``; 0.5 mm).
    opening_faces : (N,) int array, optional
        Opening face per block (1..6, or 0 for none). Required for ``"plugs"`` and
        ``"coffers"``: the right face depends on how the former is built, so it is a
        design choice. :func:`auto_opening_faces` gives a radial first guess, and
        :func:`magnetostatic_design.io.reference.chapter7_opening_faces` the faces
        chosen for the thesis design.
    include_empty : bool
        Keep zero-volume blocks (as the MATLAB code does). Default False.
    """
    if opening_faces is None:
        if kind != "blocks":
            raise ValueError(f"opening_faces is required for kind={kind!r}")
        opening_faces = np.zeros(len(blocks), dtype=int)
    opening_faces = np.asarray(opening_faces, dtype=int)
    local = _half_extents(blocks, kind, tolerance, plug_height, wall, extension, opening_faces)
    rot = blocks.rotations.as_matrix()
    verts = np.einsum("nij,nkj->nki", rot, local) + blocks.positions[:, None, :]
    keep = np.ones(len(blocks), bool) if include_empty else blocks.present
    verts = verts[keep]
    faces = _TRIANGLES[None, :, :] + 8 * np.arange(verts.shape[0])[:, None, None]
    return trimesh.Trimesh(vertices=verts.reshape(-1, 3), faces=faces.reshape(-1, 3), process=False)


def write_stl(mesh: trimesh.Trimesh, path: str | Path, *, units: Literal["m", "mm"] = "m") -> Path:
    """Write a binary STL. ``units="mm"`` scales coordinates by 1000 (common for CAD)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    out = mesh.copy()
    if units == "mm":
        out.apply_scale(1000.0)
    out.export(path, file_type="stl")
    return path
