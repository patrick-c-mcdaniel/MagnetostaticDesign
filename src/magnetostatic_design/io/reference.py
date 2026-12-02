"""Loaders for the reference data saved by the original MATLAB toolbox.

The MATLAB implementation in the repository's ``matlab/`` directory is the
specification for this package. Its saved inputs and outputs (``.mat`` files and
COMSOL text exports) are used as regression references. These loaders read them
into plain NumPy arrays with documented shapes, units and index conventions, so
that the rest of the package never has to deal with MATLAB quirks.

Conventions applied here:

* MATLAB arrays are column-major. 3D grids are returned with the same index order
  as in MATLAB (``[ix, iy, iz]``), i.e. data read from flat files is reshaped with
  ``order="F"``.
* MATLAB 1-based index vectors are converted to 0-based ``int64`` arrays.
* Units are SI (m, T, A/m, A*m^2) unless a docstring says otherwise.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy.io

__all__ = [
    "MAGNET_ARRAY_DIR",
    "BlockCorrectionCoefficients",
    "BlockSpecData",
    "ComsolFieldMap",
    "MagnetROIData",
    "OptimizationResult",
    "ReferenceDataNotFoundError",
    "chapter7_opening_faces",
    "load_block_correction_coefficients",
    "load_block_spec",
    "load_comsol_field_map",
    "load_magnet_roi",
    "load_mat",
    "load_optimization_result",
    "reference_file",
    "reference_root",
]

#: Path of the B0 magnet-array example, relative to the reference root.
MAGNET_ARRAY_DIR = Path("ExampleScripts") / "HeadOptimizedMagnetArray"

#: Environment variable that overrides the location of the MATLAB reference folder.
REFERENCE_ENV_VAR = "MAGNETOSTATIC_DESIGN_REFERENCE"


class ReferenceDataNotFoundError(FileNotFoundError):
    """Raised when the MATLAB reference folder (or a file inside it) can't be found."""


def reference_root() -> Path:
    """Return the folder that holds the MATLAB reference implementation and data.

    The folder is found, in order, from:

    1. the ``MAGNETOSTATIC_DESIGN_REFERENCE`` environment variable, or
    2. a ``matlab/`` folder in the current directory or any parent directory, or
    3. a ``matlab/`` folder next to the source tree (editable installs).

    Raises
    ------
    ReferenceDataNotFoundError
        If no candidate folder exists.
    """
    env = os.environ.get(REFERENCE_ENV_VAR)
    if env:
        path = Path(env).expanduser()
        if path.is_dir():
            return path
        raise ReferenceDataNotFoundError(f"{REFERENCE_ENV_VAR}={env!r} is not a directory")

    candidates = [p / "matlab" for p in (Path.cwd(), *Path.cwd().parents)]
    candidates += [p / "matlab" for p in Path(__file__).resolve().parents]
    for path in candidates:
        if (path / "ExampleScripts").is_dir():
            return path
    raise ReferenceDataNotFoundError(
        "MATLAB reference folder not found. Run from inside the repository, "
        f"or set {REFERENCE_ENV_VAR} to the path of its matlab/ folder."
    )


def reference_file(relpath: str | Path, root: Path | None = None) -> Path:
    """Path of a file in the reference folder (``matlab/``); raises if it is missing."""
    path = (root or reference_root()) / relpath
    if not path.is_file():
        raise ReferenceDataNotFoundError(f"reference file not found: {path}")
    return path


_resolve = reference_file


def load_mat(relpath: str | Path, root: Path | None = None) -> dict[str, object]:
    """Load a MATLAB v5 ``.mat`` file from the reference folder.

    Structs come back as ``scipy.io.matlab.mat_struct`` objects with attribute
    access, and singleton dimensions are squeezed. MATLAB-internal entries
    (``__header__`` etc.) are dropped.
    """
    data = scipy.io.loadmat(
        _resolve(relpath, root), squeeze_me=True, struct_as_record=False, chars_as_strings=True
    )
    return {k: v for k, v in data.items() if not k.startswith("__")}


def _index0(values: object) -> np.ndarray:
    """Convert a MATLAB 1-based index vector to a 0-based int64 array."""
    return np.atleast_1d(np.asarray(values, dtype=np.int64)) - 1


@dataclass(frozen=True)
class MagnetROIData:
    """Magnet positions, initial guess and target ROI of the Chapter 7 helmet magnet.

    Source: ``proc_ROImask_190528_v01.m`` → ``precomp/MagROI_190528_v01.mat``.

    Attributes
    ----------
    block_positions : (N, 3) float array, m
        Block centers (``xx_a, yy_a, zz_a``); N = 326.
    initial_theta, initial_phi : (N,) float arrays, rad
        Polar/azimuthal angles of the Halbach-style initial magnetization
        (``tt_ba, pp_ba``), in the convention of the optimizer.
    initial_moment : (N,) float array, A*m^2
        Magnitude of the initial dipole moment (``mm_ba``).
    initial_moment_xyz : (N, 3) float array, A*m^2
        Initial dipole moment vectors (``mx_ba, my_ba, mz_ba``).
    grid_x, grid_y, grid_z : (43, 43, 43) float arrays, m
        Target grid coordinates (``x3tar`` etc.).
    roi_surface : (43, 43, 43) bool array
        ROI boundary voxels used inside the optimization (``ROImsk_or``).
    roi_volume : (43, 43, 43) bool array
        Full ROI volume used for field maps (``ROImsk_or_vol``).
    idx_mid, idx_pos, idx_neg : int arrays (0-based)
        Mirror-symmetry index sets: blocks on the symmetry plane, and the
        "positive" blocks with their mirrored "negative" partners.
    """

    block_positions: np.ndarray
    initial_theta: np.ndarray
    initial_phi: np.ndarray
    initial_moment: np.ndarray
    initial_moment_xyz: np.ndarray
    grid_x: np.ndarray
    grid_y: np.ndarray
    grid_z: np.ndarray
    roi_surface: np.ndarray
    roi_volume: np.ndarray
    idx_mid: np.ndarray
    idx_pos: np.ndarray
    idx_neg: np.ndarray

    @property
    def n_blocks(self) -> int:
        return self.block_positions.shape[0]


def load_magnet_roi(root: Path | None = None) -> MagnetROIData:
    """Load ``MagROI_190528_v01.mat`` (geometry and ROI of the helmet magnet)."""
    d = load_mat(MAGNET_ARRAY_DIR / "precomp" / "MagROI_190528_v01.mat", root)

    def f(key: str) -> np.ndarray:
        return np.asarray(d[key], dtype=float)

    return MagnetROIData(
        block_positions=np.column_stack([f("xx_a"), f("yy_a"), f("zz_a")]),
        initial_theta=f("tt_ba"),
        initial_phi=f("pp_ba"),
        initial_moment=f("mm_ba"),
        initial_moment_xyz=np.column_stack([f("mx_ba"), f("my_ba"), f("mz_ba")]),
        grid_x=f("x3tar"),
        grid_y=f("y3tar"),
        grid_z=f("z3tar"),
        roi_surface=np.asarray(d["ROImsk_or"]).astype(bool),
        roi_volume=np.asarray(d["ROImsk_or_vol"]).astype(bool),
        idx_mid=_index0(d["inds_mid"]),
        idx_pos=_index0(d["inds_pos"]),
        idx_neg=_index0(d["inds_neg"]),
    )


@dataclass(frozen=True)
class BlockSpecData:
    """A manufacturable magnet-block specification as saved by MATLAB.

    Source: ``gen_block_model_example.m`` → ``optresults/MagStruct_OptExample_200625.mat``
    (struct ``MagBlkSpec``).

    Attributes
    ----------
    positions : (N, 3) float array, m
        Block centers.
    dimensions : (N, 3) float array, m
        Block edge lengths along the block's local x, y, z axes.
    theta_deg, phi_deg, psi_deg : (N,) float arrays, degrees
        Euler angles as stored (``tht_adj, phi_adj, psi_adj``). Note: these are
        *not* the textbook spherical convention; see ``CLAUDE.md`` ("Known
        conventions") for how they map to a rotation.
    moment : (N,) float array, A*m^2
        Dipole moment magnitude ``Br/mu0 * volume`` (``Mm``).
    """

    positions: np.ndarray
    dimensions: np.ndarray
    theta_deg: np.ndarray
    phi_deg: np.ndarray
    psi_deg: np.ndarray
    moment: np.ndarray

    @property
    def n_blocks(self) -> int:
        return self.positions.shape[0]


def load_block_spec(
    relpath: str | Path = MAGNET_ARRAY_DIR / "optresults" / "MagStruct_OptExample_200625.mat",
    root: Path | None = None,
) -> BlockSpecData:
    """Load a ``MagBlkSpec`` struct (default: the final Chapter 7 example design)."""
    s = load_mat(relpath, root)["MagBlkSpec"]

    def f(key: str) -> np.ndarray:
        return np.asarray(getattr(s, key), dtype=float).ravel()

    return BlockSpecData(
        positions=np.column_stack([f("xx_a"), f("yy_a"), f("zz_a")]),
        dimensions=np.column_stack([f("xsz_all"), f("ysz_all"), f("zsz_all")]),
        theta_deg=f("tht_adj"),
        phi_deg=f("phi_adj"),
        psi_deg=f("psi_adj"),
        moment=f("Mm"),
    )


@dataclass(frozen=True)
class OptimizationResult:
    """Output of a MATLAB ``fmincon`` run of the helmet magnet (``optresults/Mout_*.mat``).

    Attributes
    ----------
    x : (n,) float array
        Reduced design vector ``Mout`` (symmetry-reduced dipole components, A*m^2).
    max_moment : float, A*m^2
        Per-block moment bound used (``Mmax``).
    mean_field_min : float, T
        Minimum mean |B| constraint (``BMEAN``).
    run_time_s : float, s
        Optimizer wall time (``T_run``).
    """

    x: np.ndarray
    max_moment: float
    mean_field_min: float
    run_time_s: float


def load_optimization_result(
    relpath: str | Path = MAGNET_ARRAY_DIR / "optresults" / "Mout_Run2Example_test.mat",
    root: Path | None = None,
) -> OptimizationResult:
    """Load a saved ``fmincon`` result of the helmet magnet (default: the Run2 example)."""
    d = load_mat(relpath, root)
    return OptimizationResult(
        x=np.asarray(d["Mout"], dtype=float).ravel(),
        max_moment=float(d["Mmax"]),
        mean_field_min=float(d["BMEAN"]),
        run_time_s=float(d["T_run"]),
    )


@dataclass(frozen=True)
class BlockCorrectionCoefficients:
    """COMSOL-fitted multipole corrections for a 1" x y x 1" block (mu_r = 1.05).

    Source: ``BlockMultipoleComp/procAnal_all_190311_Mz.m`` → ``matfiles/pf_1p05_L*M*.mat``.

    For each multipole term ``(l, m)`` the stored polynomial gives the difference
    between the COMSOL-computed multipole coefficient and the analytic one for a
    uniformly magnetized cuboid, as a function of the block's y-dimension (m).

    Attributes
    ----------
    terms : tuple of (l, m)
        ``((1, 0), (3, 0), (3, 2), (5, 0), (5, 2), (5, 4))``.
    polynomials : (6, 6) float array
        Row i holds the coefficients for ``terms[i]``, highest power first
        (``numpy.polyval`` convention, as MATLAB's ``polyfit``).
    """

    terms: tuple[tuple[int, int], ...]
    polynomials: np.ndarray

    def evaluate(self, y_size: np.ndarray | float) -> np.ndarray:
        """Return the corrections for each term at the given y-sizes, shape ``(6, *y.shape)``."""
        y = np.asarray(y_size, dtype=float)
        return np.stack([np.polyval(p, y) for p in self.polynomials])


_CORRECTION_TERMS = ((1, 0), (3, 0), (3, 2), (5, 0), (5, 2), (5, 4))


def load_block_correction_coefficients(root: Path | None = None) -> BlockCorrectionCoefficients:
    """Load the six ``pf_1p05_L{l}M{m}.mat`` correction polynomials."""
    rows = []
    for ell, m in _CORRECTION_TERMS:
        name = f"pf_1p05_L{ell}M{m}"
        d = load_mat(
            Path("ExampleScripts") / "BlockMultipoleComp" / "matfiles" / f"{name}.mat", root
        )
        rows.append(np.asarray(d[name], dtype=float).ravel())
    return BlockCorrectionCoefficients(terms=_CORRECTION_TERMS, polynomials=np.vstack(rows))


@dataclass(frozen=True)
class ComsolFieldMap:
    """A COMSOL field export on a regular grid.

    Attributes
    ----------
    x, y, z : (nx, ny, nz) float arrays, m
        Grid coordinates.
    B : (nx, ny, nz, 3) float array, T
        Flux density components.
    """

    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    B: np.ndarray

    @property
    def B_magnitude(self) -> np.ndarray:
        return np.linalg.norm(self.B, axis=-1)


DEFAULT_COMSOL_FIELD = (
    MAGNET_ARRAY_DIR
    / "COMSOLfiles"
    / "DataFiles"
    / "Dat_example_200625_N026_w0_Br1p42_mur1p05_20200625T142950_vol7m.txt"
)


def load_comsol_field_map(
    relpath: str | Path = DEFAULT_COMSOL_FIELD,
    shape: tuple[int, int, int] = (43, 43, 43),
    root: Path | None = None,
) -> ComsolFieldMap:
    """Load a COMSOL text export with columns ``x y z Bx By Bz`` (SI units).

    The rows run with x fastest, then y, then z (MATLAB column-major order), as
    written by ``Comsol_buildmodel_func_example_200625.m``.
    """
    data = np.loadtxt(_resolve(relpath, root), comments="%")
    if data.shape != (int(np.prod(shape)), 6):
        raise ValueError(f"expected {int(np.prod(shape))} rows x 6 columns, got {data.shape}")
    cols = [data[:, i].reshape(shape, order="F") for i in range(6)]
    return ComsolFieldMap(x=cols[0], y=cols[1], z=cols[2], B=np.stack(cols[3:], axis=-1))


def chapter7_opening_faces() -> np.ndarray:
    """Opening face (1..6) of each of the 326 blocks of the Chapter 7 design.

    Transcribed from ``FACNUMs`` in ``gen_STL_Blocks_example_200625.m``, where the
    faces were chosen by hand for the magnet former. Face numbering: 1 = +z, 2 = +x,
    3 = -z, 4 = -x, 5 = -y, 6 = +y (block-local axes).
    """
    f = np.ones(326, dtype=np.int64)
    # MATLAB 1-based ranges a:b become a-1:b
    for (a, b), face in {
        (201, 239): 4,
        (240, 278): 2,
        (279, 296): 3,
        (29, 49): 4,
        (50, 70): 2,
        (71, 119): 3,
        (120, 140): 2,
        (141, 161): 4,
    }.items():
        f[a - 1 : b] = face
    f[[26 - 1, 166 - 1]] = 4
    f[296:311] = [3, 6, 5, 2, 6, 5, 6, 4, 4, 4, 5, 5, 1, 4, 5]
    f[311:326] = [3, 5, 6, 2, 5, 6, 5, 4, 4, 4, 6, 6, 1, 4, 6]
    return f
