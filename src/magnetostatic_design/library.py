"""Single-block multipole library with self-demagnetization (plan step S2.3).

Replaces the MATLAB ``BlockMultipoleComp`` workflow (COMSOL use (a)). For a block
family with fixed x and z edges and a variable y edge, magnetized along local +z,
the library gives the multipole moments of one block, including its own material
response, as a smooth function of the y-size:

    q_lm(y) = analytic uniform-cuboid moments(y) + correction_lm(y)

The correction is a polynomial in y (degree 5 by default), as in the MATLAB code
(``pf_1p05_*``). It is fitted to moments of single blocks solved with
magpylib-material-response on a fine cell mesh. Mutual demagnetization between
blocks is not included; that is the job of the full solve (``fields.solve``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from magnetostatic_design.geometry import MU0, Material
from magnetostatic_design.multipole import uniform_cuboid_moments

__all__ = ["BlockLibrary", "solve_block_moments"]

_INCH = 0.0254


def solve_block_moments(
    dimensions: tuple[float, float, float],
    material: Material,
    lmax: int = 5,
    cells: int = 1000,
    axial_charge_only: bool = False,
) -> list[np.ndarray]:
    """Moments (list over l of (2l+1,)) of one block magnetized along +z, with self-demag.

    The block is meshed into about ``cells`` cuboid cells and solved with
    magpylib-material-response; the moments are summed exactly over the cells.

    ``axial_charge_only=True`` drops the transverse (x, y) magnetization that the
    demagnetizing field induces, keeping only the charge ``-dMz/dz``. That reproduces
    the post-processing in ``BlockMultipoleComp/procComsol_all_190311_Mz.m`` (and hence
    the ``pf_1p05_*`` corrections) to about 0.05% of each analytic term, but it is less
    accurate: see ``docs/mismatches.md``, M3. Use the default for real work.
    """
    import magpylib as magpy
    from magpylib_material_response import disable_logging, solve_cells
    from magpylib_material_response.meshing import mesh_Cuboid

    disable_logging()
    block = magpy.magnet.Cuboid(polarization=(0, 0, material.remanence), dimension=dimensions)
    block.susceptibility = material.susceptibility
    col = magpy.Collection(mesh_Cuboid(block, target_elems=cells) if cells > 1 else block)
    col = solve_cells(col)
    srcs = list(col.sources_all)
    dims = np.array([s.dimension for s in srcs])
    pos = np.array([s.position for s in srcs])
    rot = np.array([s.orientation.as_matrix() for s in srcs])
    pol = np.array([s.orientation.apply(s.polarization) for s in srcs])
    if axial_charge_only:
        pol[:, :2] = 0.0
    return uniform_cuboid_moments(dims, pol / MU0, lmax, centers=pos, rotations=rot)


def _analytic(x: float, y: np.ndarray, z: float, br: float, lmax: int) -> list[np.ndarray]:
    """Uniform-cuboid moments for each y: list over l of (K, 2l+1). Zero for y <= 0."""
    y = np.atleast_1d(np.asarray(y, float))
    n = y.size
    dims = np.column_stack([np.full(n, x), np.clip(y, 0, None), np.full(n, z)])
    mag = np.tile([0.0, 0.0, br / MU0], (n, 1))
    return uniform_cuboid_moments(dims, mag, lmax, per_cuboid=True)


@dataclass
class BlockLibrary:
    """Multipole moments of a block family ``(x_size, y, z_size)`` as a function of ``y``.

    Attributes
    ----------
    x_size, z_size : fixed edges (m).
    material : remanence and permeability of the blocks.
    lmax : highest multipole degree.
    corrections : dict l -> (2l+1, deg+1) polynomial coefficients in y (highest power
        first, ``numpy.polyval`` convention) added to the analytic moments.
    source : short description of where the corrections came from.
    """

    x_size: float
    z_size: float
    material: Material
    lmax: int = 5
    corrections: dict[int, np.ndarray] = field(default_factory=dict)
    source: str = "analytic"

    # ------------------------------------------------------------------ builders

    @classmethod
    def analytic(
        cls,
        x_size: float = _INCH,
        z_size: float = _INCH,
        material: Material | None = None,
        lmax: int = 5,
    ) -> BlockLibrary:
        """Uniformly magnetized blocks, no material response (the 'rigid magnet' model)."""
        return cls(x_size, z_size, material or Material(), lmax, {}, "analytic")

    @classmethod
    def build(
        cls,
        x_size: float = _INCH,
        z_size: float = _INCH,
        material: Material | None = None,
        *,
        y_sizes: np.ndarray | None = None,
        lmax: int = 5,
        degree: int = 5,
        cells: int = 1000,
    ) -> BlockLibrary:
        """Solve single blocks over ``y_sizes`` and fit polynomial corrections in y.

        ``y_sizes`` defaults to 20 sizes from 1/20 to 1 of ``x_size``, as in
        ``BlockMultipoleComp`` (the y = 0 point, with zero correction, is added).
        """
        mat = material or Material()
        ys = np.linspace(x_size / 20, x_size, 20) if y_sizes is None else np.asarray(y_sizes)
        ys = np.concatenate([[0.0], ys[ys > 0]])
        ana = _analytic(x_size, ys, z_size, mat.remanence, lmax)
        diff = [np.zeros_like(a) for a in ana]
        for k, y in enumerate(ys[1:], start=1):
            q = solve_block_moments((x_size, y, z_size), mat, lmax, cells)
            for l in range(lmax + 1):
                diff[l][k] = q[l] - ana[l][k]
        corr = {}
        for l in range(lmax + 1):
            c = np.zeros((2 * l + 1, degree + 1))
            for m in range(2 * l + 1):
                if np.any(diff[l][:, m] != 0):
                    c[m] = np.polyfit(ys, diff[l][:, m], degree)
            corr[l] = c
        return cls(x_size, z_size, mat, lmax, corr, f"magpylib-material-response, {cells} cells")

    @classmethod
    def from_matlab(cls, coefficients, material: Material | None = None) -> BlockLibrary:
        """The MATLAB model: analytic moments plus the COMSOL-fitted ``pf_1p05_*`` corrections.

        ``coefficients`` is ``io.reference.load_block_correction_coefficients()``.
        """
        mat = material or Material(remanence=1.42, mu_r=1.05)
        corr = {l: np.zeros((2 * l + 1, 6)) for l in range(6)}
        for (l, m), p in zip(coefficients.terms, coefficients.polynomials, strict=True):
            corr[l][m + l] = p
        return cls(_INCH, _INCH, mat, 5, corr, "MATLAB pf_1p05 (COMSOL)")

    # ------------------------------------------------------------------ evaluation

    def moments(self, y_sizes: np.ndarray) -> list[np.ndarray]:
        """Local-frame moments for each y-size: list over l of (N, 2l+1).

        Zero-size blocks get zero moments (as ``Bcomp135_Mred`` does).
        """
        y = np.atleast_1d(np.asarray(y_sizes, float))
        out = _analytic(self.x_size, y, self.z_size, self.material.remanence, self.lmax)
        for l, c in self.corrections.items():
            if l > self.lmax:
                continue
            out[l] = out[l] + np.where(
                (y > 0)[:, None], np.stack([np.polyval(cm, y) for cm in c], axis=1), 0.0
            )
        return out

    # ------------------------------------------------------------------ persistence

    def save(self, path: str | Path) -> None:
        arrays = {f"corr_l{l}": c for l, c in self.corrections.items()}
        np.savez(
            path,
            x_size=self.x_size,
            z_size=self.z_size,
            remanence=self.material.remanence,
            mu_r=self.material.mu_r,
            name=self.material.name,
            lmax=self.lmax,
            source=self.source,
            **arrays,
        )

    @classmethod
    def load(cls, path: str | Path) -> BlockLibrary:
        d = np.load(path)
        corr = {int(k[6:]): d[k] for k in d.files if k.startswith("corr_l")}
        mat = Material(float(d["remanence"]), float(d["mu_r"]), str(d["name"]))
        return cls(
            float(d["x_size"]), float(d["z_size"]), mat, int(d["lmax"]), corr, str(d["source"])
        )
