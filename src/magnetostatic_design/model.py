"""In-optimization forward model: block multipoles to the field at target points (S2.4).

This is the Python counterpart of ``Bcomp135_Mred.m`` + ``proc_Dmatrix_L{1,3,5}.m``:

1. the block library gives each block's moments in its own frame, from its y-size;
2. the moments are rotated by the block's orientation (real-SH rotation matrices);
3. precomputed field matrices map the moments at the block centers to B at the targets.

Mutual demagnetization between blocks is not modeled (by design, see requirement D13);
``fields.solve`` gives the full solution for a finished design.
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy.spatial.transform import Rotation

from magnetostatic_design.geometry import BlockArray
from magnetostatic_design.library import BlockLibrary
from magnetostatic_design.multipole import field_matrices, rotation_matrix_zyz

__all__ = ["MultipoleArrayModel", "rotate_moments"]


def _zyz_angles(rotations) -> np.ndarray:
    """(N, 3) angles (phi, theta, psi) with R = Rz(phi) Ry(theta) Rz(psi).

    ``rotations`` is a scipy ``Rotation`` or an (N, 3, 3) array of rotation matrices.
    """
    rot = rotations if isinstance(rotations, Rotation) else Rotation.from_matrix(rotations)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # gimbal lock at theta = 0 is harmless
        return np.atleast_2d(rot.as_euler("ZYZ"))


def rotate_moments(moments: list[np.ndarray], rotations: np.ndarray, degrees) -> dict:
    """Rotate local-frame moments (list over l of (N, 2l+1)) by N rotations.

    ``rotations``: a scipy ``Rotation`` or (N, 3, 3) matrices (local to global).
    """
    ang = _zyz_angles(rotations)
    out = {}
    for l in degrees:
        d = rotation_matrix_zyz(l, ang[:, 0], ang[:, 1], ang[:, 2])
        out[l] = np.einsum("nij,nj->ni", d, moments[l])
    return out


class MultipoleArrayModel:
    """B at fixed target points from blocks at fixed positions, described by multipoles.

    Parameters
    ----------
    positions : (C, 3) block centers (m).
    points : (P, 3) target points (m).
    library : the block family's ``BlockLibrary``.
    degrees : multipole degrees to include. The default (1, 3, 5) is exact up to degree
        5, because the even degrees of a centered cuboid vanish by symmetry.
    max_matrix_bytes : field matrices are precomputed if they fit, else built in chunks
        on every call.
    """

    def __init__(
        self,
        positions: np.ndarray,
        points: np.ndarray,
        library: BlockLibrary,
        degrees: tuple[int, ...] = (1, 3, 5),
        max_matrix_bytes: float = 1.5e9,
        chunk: int = 1024,
    ):
        self.positions = np.asarray(positions, float)
        self.points = np.asarray(points, float)
        self.library = library
        self.degrees = tuple(d for d in degrees if d <= library.lmax)
        self.chunk = chunk
        n_cols = self.positions.shape[0] * sum(2 * d + 1 for d in self.degrees)
        nbytes = 8 * 3 * self.points.shape[0] * n_cols
        self.matrices: dict[int, np.ndarray] | None = None
        if nbytes <= max_matrix_bytes:
            self.matrices = self._matrices(self.points)

    @classmethod
    def from_blocks(cls, blocks: BlockArray, points: np.ndarray, library: BlockLibrary, **kw):
        return cls(blocks.positions, points, library, **kw)

    def _matrices(self, pts: np.ndarray) -> dict[int, np.ndarray]:
        """(3P, C*(2l+1)) matrix per degree; rows interleave (Bx, By, Bz) per point."""
        g = field_matrices(pts, self.positions, self.degrees)  # (P, 3, C, 2l+1)
        return {d: m.reshape(pts.shape[0] * 3, -1) for d, m in g.items()}

    def moments(self, y_sizes: np.ndarray, rotations: np.ndarray) -> dict[int, np.ndarray]:
        """Global-frame moments of every block: dict l -> (C, 2l+1)."""
        local = self.library.moments(y_sizes)
        return rotate_moments(local, rotations, self.degrees)

    def field(self, y_sizes: np.ndarray, rotations: np.ndarray) -> np.ndarray:
        """B (P, 3) for block y-sizes (C,) and orientations (scipy ``Rotation`` or (C, 3, 3))."""
        q = self.moments(y_sizes, rotations)
        if self.matrices is not None:
            b = sum(self.matrices[d] @ q[d].ravel() for d in self.degrees)
            return b.reshape(-1, 3)
        out = np.empty((self.points.shape[0], 3))
        for s in range(0, self.points.shape[0], self.chunk):
            pts = self.points[s : s + self.chunk]
            mats = self._matrices(pts)
            b = sum(mats[d] @ q[d].ravel() for d in self.degrees)
            out[s : s + self.chunk] = b.reshape(-1, 3)
        return out

    def field_of(self, blocks: BlockArray) -> np.ndarray:
        """B (P, 3) for a ``BlockArray`` at this model's positions."""
        if not np.allclose(blocks.positions, self.positions):
            raise ValueError("block positions differ from the model's positions")
        lib = self.library
        dims = blocks.dimensions[blocks.dimensions[:, 1] > 0]
        if not (np.allclose(dims[:, 0], lib.x_size) and np.allclose(dims[:, 2], lib.z_size)):
            raise ValueError("block x/z sizes differ from the library's block family")
        return self.field(blocks.dimensions[:, 1], blocks.rotations)
