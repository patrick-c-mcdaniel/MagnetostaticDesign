"""Geometry of magnet-block arrays and target regions.

Conventions (these match the original MATLAB/COMSOL code, see ``docs/mismatches.md``):

* Each block is a cuboid with edge lengths ``dimensions = (dx, dy, dz)`` along its
  *local* axes, centered on ``position``.
* The block is magnetized along its local **+z** axis.
* Orientation is given by three Euler angles ``(phi, theta, psi)`` in degrees, as
  stored in the MATLAB ``MagBlkSpec`` struct (``phi_adj, tht_adj, psi_adj``). The
  rotation from local to global coordinates is the intrinsic z-x-z sequence

      R = Rz(phi) @ Rx(theta) @ Rz(psi)

  i.e. ``scipy.spatial.transform.Rotation.from_euler("ZXZ", [phi, theta, psi])``.
  This is the rotation applied to the block geometry in the MATLAB COMSOL builder
  (``placecube_3ang_BScon.m``) and STL writer (``gen_facver*.m``), and it gives the
  magnetization direction ``[sin(phi) sin(theta), -cos(phi) sin(theta), cos(theta)]``
  used for the COMSOL remanent flux density.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from scipy.spatial.transform import Rotation

from magnetostatic_design.io.reference import BlockSpecData, MagnetROIData

__all__ = ["ROI", "BlockArray", "Material"]

MU0 = 4e-7 * np.pi  #: vacuum permeability, T*m/A


@dataclass(frozen=True)
class Material:
    """A linear permanent-magnet material (straight-line demagnetization curve).

    Parameters
    ----------
    remanence : float, T
        Remanent flux density ``Br``.
    mu_r : float
        Relative recoil permeability. ``mu_r = 1`` means an ideal, rigid magnet.
    name : str
        Label only.

    The constitutive relation is ``B = mu0 * mu_r * H + Br``, as in COMSOL's
    "remanent flux density" model.
    """

    remanence: float = 1.42
    mu_r: float = 1.05
    name: str = "NdFeB N52"

    @property
    def susceptibility(self) -> float:
        """Magnetic susceptibility ``chi = mu_r - 1``."""
        return self.mu_r - 1.0

    @property
    def magnetization(self) -> float:
        """Remanent magnetization ``Br / mu0``, A/m."""
        return self.remanence / MU0


@dataclass(frozen=True)
class BlockArray:
    """An array of uniformly magnetized cuboid blocks (all lengths in m, angles in degrees).

    Attributes
    ----------
    positions : (N, 3) array
        Block centers.
    dimensions : (N, 3) array
        Edge lengths along the local x, y, z axes. A block with any zero edge is
        treated as absent.
    euler_deg : (N, 3) array
        ``(phi, theta, psi)`` per block; see the module docstring for the convention.
    material : Material
        Shared by all blocks.
    """

    positions: np.ndarray
    dimensions: np.ndarray
    euler_deg: np.ndarray
    material: Material = field(default_factory=Material)

    def __post_init__(self) -> None:
        for name in ("positions", "dimensions", "euler_deg"):
            arr = np.asarray(getattr(self, name), dtype=float)
            if arr.ndim != 2 or arr.shape[1] != 3:
                raise ValueError(f"{name} must have shape (N, 3), got {arr.shape}")
            object.__setattr__(self, name, arr)
        n = {a.shape[0] for a in (self.positions, self.dimensions, self.euler_deg)}
        if len(n) != 1:
            raise ValueError("positions, dimensions and euler_deg must have the same length")

    @classmethod
    def from_reference(cls, spec: BlockSpecData, material: Material | None = None) -> BlockArray:
        """Build from a MATLAB ``MagBlkSpec`` (see ``io.reference.load_block_spec``)."""
        return cls(
            positions=spec.positions,
            dimensions=spec.dimensions,
            euler_deg=np.column_stack([spec.phi_deg, spec.theta_deg, spec.psi_deg]),
            material=material or Material(),
        )

    def __len__(self) -> int:
        return self.positions.shape[0]

    @property
    def present(self) -> np.ndarray:
        """Boolean mask of blocks with nonzero volume."""
        return np.all(self.dimensions > 0, axis=1)

    @property
    def volumes(self) -> np.ndarray:
        """Block volumes, m^3."""
        return np.prod(self.dimensions, axis=1)

    @property
    def rotations(self) -> Rotation:
        """Local-to-global rotations of all blocks (a stacked scipy ``Rotation``)."""
        return Rotation.from_euler("ZXZ", self.euler_deg, degrees=True)

    @property
    def magnetization_directions(self) -> np.ndarray:
        """Unit magnetization vectors (global frame), shape (N, 3)."""
        return self.rotations.apply([0.0, 0.0, 1.0])

    @property
    def dipole_moments(self) -> np.ndarray:
        """Dipole moment vectors ``Br/mu0 * V * direction`` (no demagnetization), A*m^2."""
        return self.material.magnetization * self.volumes[:, None] * self.magnetization_directions

    def corners(self) -> np.ndarray:
        """Global coordinates of the 8 corners of each block, shape (N, 8, 3)."""
        signs = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])
        local = 0.5 * signs[None, :, :] * self.dimensions[:, None, :]
        rot = self.rotations.as_matrix()
        return np.einsum("nij,nkj->nki", rot, local) + self.positions[:, None, :]

    def with_dimensions(self, dimensions: np.ndarray) -> BlockArray:
        """Return a copy with new block dimensions (e.g. after rounding sizes)."""
        return replace(self, dimensions=np.asarray(dimensions, dtype=float))


@dataclass(frozen=True)
class ROI:
    """A region of interest: a boolean mask on a regular 3D grid (coordinates in m).

    Points are ordered as NumPy boolean indexing orders them (C order of the mask),
    and :meth:`to_volume` scatters per-point values back onto the grid.
    """

    grid_x: np.ndarray
    grid_y: np.ndarray
    grid_z: np.ndarray
    mask: np.ndarray

    def __post_init__(self) -> None:
        shapes = {np.shape(a) for a in (self.grid_x, self.grid_y, self.grid_z, self.mask)}
        if len(shapes) != 1 or len(next(iter(shapes))) != 3:
            raise ValueError("grid arrays and mask must be 3D arrays of the same shape")
        object.__setattr__(self, "mask", np.asarray(self.mask, dtype=bool))

    @classmethod
    def from_reference(cls, roi: MagnetROIData, which: str = "volume") -> ROI:
        """ROI of the Chapter 7 helmet magnet. ``which`` is ``"volume"`` or ``"surface"``."""
        masks = {"volume": roi.roi_volume, "surface": roi.roi_surface}
        if which not in masks:
            raise ValueError(f"which must be 'volume' or 'surface', got {which!r}")
        return cls(roi.grid_x, roi.grid_y, roi.grid_z, masks[which])

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.mask.shape

    @property
    def points(self) -> np.ndarray:
        """ROI point coordinates, shape (M, 3)."""
        m = self.mask
        return np.column_stack([self.grid_x[m], self.grid_y[m], self.grid_z[m]])

    @property
    def n_points(self) -> int:
        return int(self.mask.sum())

    def to_volume(self, values: np.ndarray, fill: float = np.nan) -> np.ndarray:
        """Scatter per-point values of shape (M,) or (M, k) onto the grid (outside = ``fill``)."""
        values = np.asarray(values)
        out = np.full(self.shape + values.shape[1:], fill, dtype=float)
        out[self.mask] = values
        return out

    def extent(self) -> tuple[tuple[float, float], tuple[float, float], tuple[float, float]]:
        """``((xmin, xmax), (ymin, ymax), (zmin, zmax))`` of the whole grid."""
        g = (self.grid_x, self.grid_y, self.grid_z)
        return tuple((float(a.min()), float(a.max())) for a in g)  # type: ignore[return-value]
