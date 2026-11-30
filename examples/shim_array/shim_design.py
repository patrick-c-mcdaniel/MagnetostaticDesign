"""Design a passive shim array for the measured field of the helmet magnet (thesis Section 7.4).

The target is the field measured in the built magnet and extrapolated over the ROI
(``matlab/datafiles/Bxyz_ROI_200110_v01.mat``: 71.6 mT mean, 3.03 mT range). The shim
array has 890 candidate positions on a cylinder-and-sphere surface around the head,
each holding nothing or a small N45 block magnetized along a fixed Halbach direction.
The blocks are modeled as point dipoles, and a genetic algorithm picks which positions
to fill so that the range of the total field over the ROI is smallest.

Two recipes are run:

* **thesis**: the MATLAB recipe (``optrun_jotunn_200110_v05_3opts.m`` and
  ``proc_results_200110_v05p3.m``). Three options (empty, a half block, a full
  1/4" x 1/4" x 1/8" block, ideal remanence), mean field at least 70 mT, several GA
  runs, the best kept. The half block was only an optimization aid, so it is then
  replaced by "empty", which costs some homogeneity (here a lot: this GA uses the half
  block far more than MATLAB's did).
* **buildable**: only the options that will be built (empty, full block), with each
  block's remanence reduced by its own demagnetization (``shim.effective_remanence``),
  several GA runs (population 300) and a local polish of the best.

Both are compared with the saved thesis result (``Bxyz_ShimExampleBest_200626.mat``,
0.80 mT before and 0.88 mT after the half-block replacement). The buildable design is
then checked with a full magpylib solve of the cuboids with material response, and
exported: a block spec (JSON), the blocks as STL, and a shim tray (a magnet former with
a pocket at every one of the 890 positions, so the array can be re-shimmed later).

Run from the repository root::

    python examples/shim_array/shim_design.py            # 5 GA runs per recipe
    python examples/shim_array/shim_design.py --quick    # 1 run per recipe

Outputs go to ``outputs/shim_design[_quick]/``.
"""

from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear

from magnetostatic_design.discrete import DiscreteProblem, optimize_ga, polish
from magnetostatic_design.export import block_mesh, write_stl
from magnetostatic_design.fields import compute_field
from magnetostatic_design.former import build_former, choose_insertion_faces, face_directions
from magnetostatic_design.geometry import MU0, ROI, Material
from magnetostatic_design.io import reference as ref
from magnetostatic_design.shim import (
    INCH,
    ShimLayout,
    dipole_field_matrix,
    effective_remanence,
    helmet_shim_layout,
    shim_blocks,
)

ROOT = Path(__file__).resolve().parents[2]
SHIM_DIR = "ExampleScripts/HeadOptimizedShimArray"
BR_N45 = 1.38
N45 = Material(remanence=BR_N45, mu_r=1.05, name="NdFeB N45")
#: the full shim block: 1/4" x 1/4" footprint, 1/8" thick (along the magnetization)
FULL_HEIGHT = INCH / 8
#: moment of the full block with ideal remanence (2 x ``M_N45_2x`` in MATLAB)
M_FULL = BR_N45 / MU0 * (INCH / 4) ** 2 * FULL_HEIGHT
MEAN_MIN = 0.07  # T, as ``BMEAN`` in the MATLAB run


@dataclass
class ShimSetup:
    """Everything the shim design needs: layout, target field, and the dipole matrices."""

    layout: ShimLayout
    surface: ROI  # ROI surface, mirrored to both sides of y = 0 (the optimization points)
    volume: ROI  # ROI volume (field maps and checks)
    measured: np.ndarray  # measured |B| on the 43^3 grid (zero outside the ROI), T
    d_surface: np.ndarray  # (n_surface, 890): Bz per unit moment, T / (A m^2)
    d_volume: np.ndarray  # (n_volume, 890)

    def problem(self, option_moments, where: str = "surface") -> DiscreteProblem:
        """A shim problem with the given moment per option (A m^2)."""
        roi, d = (
            (self.surface, self.d_surface) if where == "surface" else (self.volume, self.d_volume)
        )
        return DiscreteProblem.from_linear(d, option_moments, self.measured[roi.mask], MEAN_MIN)


def setup(root: Path | None = None) -> ShimSetup:
    """Load the measured field and ROI, and build the dipole matrices (``ShimPerm_genD``)."""
    r = ref.load_magnet_roi(root)
    # the shim scripts mirror the half-ROI surface mask (ShimPerm_ptsROI_200110_v01.m)
    surf = r.roi_surface | r.roi_surface[:, ::-1, :]
    surface = ROI(r.grid_x, r.grid_y, r.grid_z, surf)
    volume = ROI(r.grid_x, r.grid_y, r.grid_z, r.roi_volume | r.roi_volume[:, ::-1, :])
    measured = np.asarray(ref.load_mat("datafiles/Bxyz_ROI_200110_v01.mat", root)["Bm_ROI_ext_mat"])
    layout = helmet_shim_layout()

    # the measured field is treated as pure Bz (ShimPerm_genD_200110_v01.m)
    def dmat(roi):
        z = np.tile([0.0, 0.0, 1.0], (roi.n_points, 1))
        return dipole_field_matrix(roi.points, layout.positions, layout.directions, z)

    return ShimSetup(layout, surface, volume, measured, dmat(surface), dmat(volume))


def saved_thesis_field(s: ShimSetup, root: Path | None = None) -> np.ndarray:
    """The saved best thesis shim field on the 43^3 grid (``Bxyz_ShimExampleBest_200626.mat``)."""
    d = ref.load_mat(f"{SHIM_DIR}/optresults/Bxyz_ShimExampleBest_200626.mat", root)
    return np.asarray(d["Bm_ROI_ext_mat"])


def recover_thesis_design(s: ShimSetup, root: Path | None = None) -> np.ndarray:
    """The thesis design (options 0, 1, 2 per position), recovered from its saved field.

    Only the field was saved. It is an exact integer combination of the dipole columns,
    and a bounded least-squares fit finds it (506 empty, 3 half, 381 full blocks).
    """
    m = s.surface.mask
    shim = saved_thesis_field(s, root)[m] - s.measured[m]
    scale = 1.0 / np.abs(shim).max()
    a = s.d_surface * (M_FULL / 2) * scale
    fit = lsq_linear(a, shim * scale, bounds=(0, 2), method="bvls", tol=1e-15)
    x = np.rint(fit.x).astype(int)
    if np.abs(fit.x - x).max() > 1e-6:
        raise RuntimeError("the saved thesis field is not an integer design over this model")
    return x


def best_of_runs(problem: DiscreteProblem, n_runs: int, seed: int, verbose: bool = False, **ga):
    """Run the GA ``n_runs`` times (seeds from ``seed``): best design, its log, all costs."""
    runs = []
    for k in range(n_runs):
        t0 = time.perf_counter()
        x, res, log = optimize_ga(problem, seed=seed + k, **ga)
        runs.append((res.fun, x, log, time.perf_counter() - t0))
        if verbose:
            dt = runs[-1][3]
            print(
                f"  run {k + 1}/{n_runs}: {res.fun * 1e3:.3f} mT, {res.nit} generations, {dt:.0f} s"
            )
    best = min(runs, key=lambda r: r[0])
    return best[1], best[2], [r[0] for r in runs]


def _plain(o):
    return o.item() if hasattr(o, "item") else float(o)


def stats(field: np.ndarray) -> dict:
    return {"range_mT": float(np.ptp(field) * 1e3), "mean_mT": float(field.mean() * 1e3)}


def run(
    quick: bool = False,
    out_dir: Path | None = None,
    n_runs: int | None = None,
    seed: int = 0,
    root: Path | None = None,
    verbose: bool = True,
) -> dict:
    """Run both recipes, check and export the buildable design. Returns a results dict."""
    out_dir = Path(out_dir or ROOT / "outputs" / ("shim_design_quick" if quick else "shim_design"))
    out_dir.mkdir(parents=True, exist_ok=True)
    n_runs = n_runs or (1 if quick else 5)
    say = print if verbose else (lambda *a, **k: None)
    t_start = time.perf_counter()

    s = setup(root)
    vol = s.volume.mask
    results: dict = {"n_runs": n_runs, "measured": stats(s.measured[vol])}
    m = results["measured"]
    say(f"measured: range {m['range_mT']:.3f} mT, mean {m['mean_mT']:.2f} mT over the ROI")

    # the saved thesis design, and its half-block-free version
    x_th = recover_thesis_design(s, root)
    pv = s.problem([0.0, M_FULL / 2, M_FULL], "volume")
    results["thesis_saved"] = stats(pv.field(x_th)) | {
        "options": np.bincount(x_th, minlength=3).tolist()
    }
    x_th0 = np.where(x_th == 1, 0, x_th)
    results["thesis_saved_no_half"] = stats(pv.field(x_th0))

    # recipe 1: as in MATLAB
    say(f"thesis recipe: 3 options, {n_runs} GA run(s)")
    p3 = s.problem([0.0, M_FULL / 2, M_FULL])
    x3, log3, costs3 = best_of_runs(p3, n_runs, seed, verbose)
    x3_0 = np.where(x3 == 1, 0, x3)
    results["thesis_recipe"] = stats(pv.field(x3)) | {
        "options": np.bincount(x3, minlength=3).tolist(),
        "run_ranges_mT": [c * 1e3 for c in costs3],
    }
    results["thesis_recipe_no_half"] = stats(pv.field(x3_0))
    # the same, polished with only the empty and full options left
    p3_2 = DiscreteProblem(p3.fields[:, [0, 2]], p3.base, p3.mean_field_min)
    x3_0p = 2 * polish(p3_2, x3_0 // 2)[0]
    results["thesis_recipe_no_half_polished"] = stats(pv.field(x3_0p))

    # recipe 2: buildable options only, with the blocks' own demagnetization
    f_eff = effective_remanence([[INCH / 4, INCH / 4, FULL_HEIGHT]], N45)[0] / BR_N45
    say(f"buildable recipe: 2 options (block moment x {f_eff:.4f}), {n_runs} GA run(s)")
    p2 = s.problem([0.0, f_eff * M_FULL])
    # a larger population than MATLAB's 150: this binary problem stalls early otherwise
    x2, log2, costs2 = best_of_runs(p2, n_runs, seed, verbose, population_size=300)
    x2p, moves = polish(p2, x2)
    pv2 = s.problem([0.0, f_eff * M_FULL], "volume")
    results["buildable"] = stats(pv2.field(x2p)) | {
        "blocks": int(x2p.sum()),
        "run_ranges_mT": [c * 1e3 for c in costs2],
        "ga_range_mT": float(p2.cost(x2) * 1e3),
        "polish_moves": int(moves),
        "effective_remanence_factor": float(f_eff),
    }
    say(f"  best: {results['buildable']['range_mT']:.3f} mT after polishing ({moves} moves)")

    # full solve of the cuboids with material response, and |B| instead of Bz
    blocks = shim_blocks(s.layout, x2p * FULL_HEIGHT, material=N45)
    b_shim = compute_field(blocks, s.volume.points)
    b_tot = b_shim + np.column_stack([np.zeros((s.volume.n_points, 2)), s.measured[vol]])
    dipole_shim = pv2.field(x2p) - s.measured[vol]
    rel = np.linalg.norm(b_shim[:, 2] - dipole_shim) / np.linalg.norm(b_shim[:, 2])
    results["buildable_full_solve"] = stats(np.linalg.norm(b_tot, axis=1)) | {
        "shim_field_rel_diff": float(rel)
    }
    say(f"  full solve: range {results['buildable_full_solve']['range_mT']:.3f} mT")

    # export: block spec, blocks STL, shim tray with a pocket at every position
    spec = {
        "description": (
            "Helmet shim array (buildable recipe). N45 blocks, 1/4 x 1/4 in footprint, "
            "1/8 in along the magnetization; Euler angles (phi, theta, psi) in degrees, "
            "R = Rz(phi) Rx(theta) Rz(psi)."
        ),
        "positions_m": blocks.positions[blocks.present].tolist(),
        "dimensions_m": blocks.dimensions[blocks.present].tolist(),
        "euler_deg": blocks.euler_deg[blocks.present].tolist(),
        "layout_index": np.flatnonzero(blocks.present).tolist(),
        "remanence_T": BR_N45,
    }
    (out_dir / "shim_blocks.json").write_text(json.dumps(spec, indent=1))
    write_stl(block_mesh(blocks), out_dir / "shim_blocks.stl", units="mm")
    all_pos = shim_blocks(s.layout, np.full(len(s.layout), FULL_HEIGHT), material=N45)
    faces = choose_insertion_faces(all_pos, interior=s.volume.points)
    tray = build_former(all_pos, face_directions(all_pos, faces), bridges=0.04)
    write_stl(tray.former, out_dir / "shim_tray.stl", units="mm")
    results["tray"] = tray.summary()
    np.savez(
        out_dir / "designs.npz",
        thesis_saved=x_th,
        thesis_recipe=x3,
        thesis_recipe_no_half_polished=x3_0p,
        buildable=x2p,
        buildable_ga=x2,
        faces=faces,
        log_thesis=np.array(log3.best_cost),
        log_buildable=np.array(log2.best_cost),
    )
    results["seconds"] = time.perf_counter() - t_start
    (out_dir / "results.json").write_text(json.dumps(results, indent=1, default=_plain))
    say(f"done in {results['seconds']:.0f} s; outputs in {out_dir}")
    return results


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--quick", action="store_true", help="one GA run per recipe")
    ap.add_argument(
        "--runs", type=int, default=None, help="GA runs per recipe (default 5; 1 with --quick)"
    )
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    run(quick=args.quick, n_runs=args.runs, seed=args.seed)


if __name__ == "__main__":
    main()
