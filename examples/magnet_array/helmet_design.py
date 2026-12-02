"""Design the Chapter 7 helmet B0 magnet from scratch (plan step S3.4).

Pipeline:

1. block library: multipole moments of a 1" x y x 1" block versus its y size,
   from single-block solves with material response (or the analytic model in quick mode);
2. optimize the block dipole moments for a uniform |B| on the ROI surface, starting
   from the Halbach-like initial guess (mean |B| >= 70 mT, mirror symmetry in y);
3. make it buildable: choose psi per block to clear overlaps, then re-optimize with a
   no-overlap constraint;
4. bring in mutual demagnetization: alternate optimization with full solves;
5. round the block sizes to a purchasable set (13 sizes, as in the thesis), then
   re-optimize the block directions with the sizes fixed;
6. full solve with material response on the ROI volume, metrics, plots;
7. export the block spec (CSV, JSON) and STL files.

Run from the repository root::

    python examples/magnet_array/helmet_design.py --quick     # about 11 minutes
    python examples/magnet_array/helmet_design.py             # about 1.5 hours

Results go to ``outputs/helmet_design[_quick]/`` in the repository.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from magnetostatic_design.buildable import (
    assign_psi,
    find_intersections,
    round_sizes,
    save_block_spec,
    size_levels,
)
from magnetostatic_design.design import (
    MagnetArrayProblem,
    MirrorSymmetry,
    optimize,
    optimize_with_full_solve,
    refine_rounded,
)
from magnetostatic_design.export import auto_opening_faces, block_mesh, write_stl
from magnetostatic_design.fields import compute_field
from magnetostatic_design.geometry import MU0, ROI
from magnetostatic_design.io import reference as ref
from magnetostatic_design.library import BlockLibrary

INCH = 0.0254


def _log(msg: str, t0: float) -> None:
    print(f"[{time.perf_counter() - t0:7.0f} s] {msg}", flush=True)


def _metrics(B: np.ndarray) -> dict[str, float]:
    bm = np.linalg.norm(B, axis=1) * 1e3
    return {
        "mean (mT)": float(bm.mean()),
        "range (mT)": float(np.ptp(bm)),
        "range/mean (ppm)": float(np.ptp(bm) / bm.mean() * 1e6),
    }


def run(
    quick: bool = False,
    out_dir: str | Path | None = None,
    library: BlockLibrary | None = None,
    clearance: float = 0.0,
    n_sizes: int = 13,
) -> dict:
    """Run the pipeline; returns a dict of results (designs, metrics, histories, paths).

    ``quick`` uses the analytic block library, every 4th ROI surface point and fewer
    iterations. ``clearance`` (m) is the minimum gap between neighboring blocks.
    """
    t0 = time.perf_counter()
    root = Path(__file__).resolve().parents[2]  # the repository
    out = Path(out_dir or root / "outputs" / f"helmet_design{'_quick' if quick else ''}")
    out.mkdir(parents=True, exist_ok=True)
    it = {"start": 60, "clear": 200, "full": 80, "rounds": 1} if quick else \
         {"start": 400, "clear": 400, "full": 150, "rounds": 2}  # fmt: skip

    # 1. library ---------------------------------------------------------------------
    if library is None:
        cache = out / "block_library.npz"
        if quick:
            library = BlockLibrary.analytic()
        elif cache.exists():
            library = BlockLibrary.load(cache)
        else:
            _log("building the block library (20 single-block solves)", t0)
            library = BlockLibrary.build(cells=1000)
            library.save(cache)
    _log(f"library: {library.source}", t0)

    # 2. problem and the first optimization -----------------------------------------
    r = ref.load_magnet_roi()
    sym = MirrorSymmetry(len(r.block_positions), r.idx_mid, r.idx_pos, r.idx_neg)
    max_moment = np.full(len(r.block_positions), library.material.remanence * INCH**3 / MU0)
    max_moment[-30:] /= 2  # the outer ring holds half-height blocks, as in the thesis
    surface = ROI.from_reference(r, "surface")
    volume = ROI.from_reference(r, "volume")
    points = surface.points[::4] if quick else surface.points
    prob = MagnetArrayProblem(r.block_positions, points, library, max_moment, 0.07,
                              symmetry=sym)  # fmt: skip
    x0 = sym.reduce(r.initial_moment_xyz / 2)
    _log(f"{prob.n_blocks} blocks, {prob.n_vars} variables, {len(points)} target points", t0)
    x1, _, log1 = optimize(prob, x0, maxiter=it["start"])
    s1 = prob.summary(x1)
    n_over = len(find_intersections(prob.blocks(x1), clearance))
    _log(f"optimized (overlaps allowed): {s1['range (mT)']:.4f} mT range, {n_over} overlaps", t0)

    # 3. buildable: psi, shrink, re-optimize with the no-overlap constraint ----------
    fixed, remaining = assign_psi(prob.blocks(x1), clearance=clearance, partners=sym.partner)
    prob.psi = np.radians(fixed.euler_deg[:, 2]) + np.pi / 2  # block spec -> optimizer
    _log(f"psi assignment cleared {n_over - len(remaining)} of {n_over} overlaps", t0)
    # SLSQP clears the remaining overlaps itself. (Shrinking blocks can't: some
    # neighbors are exactly 1" apart, so only their orientations can separate them.)
    x2, _, log2 = optimize(prob, x1, maxiter=it["clear"], clearance=clearance)
    s2 = prob.summary(x2)
    n_over2 = len(find_intersections(prob.blocks(x2), clearance))
    _log(f"optimized without overlaps: {s2['range (mT)']:.4f} mT range, {n_over2} overlaps", t0)

    # 4. mutual demagnetization -------------------------------------------------------
    x3, hist = optimize_with_full_solve(prob, x2, rounds=it["rounds"], maxiter=it["full"],
                                        clearance=clearance)  # fmt: skip
    _log(f"after full-solve rounds: {hist[-1]}", t0)

    # 5. rounding, then re-optimizing the directions at the rounded sizes -------------
    continuous = prob.blocks(x3)
    levels = size_levels(n_sizes, INCH)
    rounded_only, rinfo = round_sizes(continuous, levels)
    _log(f"rounded to {n_sizes} sizes: RMS error {rinfo['rms_error_m'] * 1e3:.3f} mm", t0)
    x4, _, rhist = refine_rounded(prob, x3, levels, clearance=clearance,
                                  full_solve_rounds=it["rounds"], maxiter=it["full"])  # fmt: skip
    rounded, _ = round_sizes(prob.blocks(x4), levels)  # snap to the levels exactly
    _log(f"directions re-optimized at the rounded sizes: {rhist[-1]}", t0)

    # 6. full solves on the volume ROI ------------------------------------------------
    results = {}
    designs = (("continuous", continuous), ("rounded only", rounded_only),
               ("rounded, re-optimized", rounded))  # fmt: skip
    for name, blocks in designs:
        B = compute_field(blocks, volume.points)
        results[name] = {
            **_metrics(B),
            "overlaps": len(find_intersections(blocks, clearance)),
        }
        _log(f"{name}: {results[name]}", t0)

    # 7. export -----------------------------------------------------------------------
    paths = {
        "spec_csv": out / "helmet_blocks.csv",
        "spec_json": out / "helmet_blocks.json",
        "stl_blocks": out / "helmet_blocks.stl",
        "stl_coffers": out / "helmet_coffers.stl",
    }
    save_block_spec(rounded, paths["spec_csv"])
    save_block_spec(rounded, paths["spec_json"])
    write_stl(block_mesh(rounded, "blocks"), paths["stl_blocks"], units="mm")
    # coffers (block holders) open on the face pointing away from the ROI center
    coffers = block_mesh(rounded, "coffers", tolerance=0.2e-3,
                         opening_faces=auto_opening_faces(rounded))  # fmt: skip
    write_stl(coffers, paths["stl_coffers"], units="mm")
    np.savez(out / "design.npz", x_start=x1, x_buildable=x2, x_continuous=x3, x_rounded=x4,
             psi=prob.psi)  # fmt: skip

    summary = {
        "quick": quick,
        "library": library.source,
        "target points": len(points),
        "model, overlaps allowed": {k: float(v) for k, v in s1.items()},
        "overlaps before psi": n_over,
        "overlaps after psi": len(remaining),
        "model, no overlaps": {k: float(v) for k, v in s2.items()},
        "overlaps after re-optimization": n_over2,
        "full-solve rounds": hist,
        "rounding": rinfo,
        "re-optimization at rounded sizes": rhist,
        "volume ROI, full solve": results,
        "seconds": time.perf_counter() - t0,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    _log(f"done; results in {out}", t0)
    return {
        "summary": summary,
        "problem": prob,
        "continuous": continuous,
        "rounded": rounded,
        "logs": (log1, log2),
        "paths": paths,
        "volume": volume,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--quick", action="store_true", help="analytic library, decimated ROI")
    ap.add_argument("--out", default=None, help="output folder")
    ap.add_argument("--clearance-mm", type=float, default=0.0)
    ap.add_argument("--sizes", type=int, default=13, help="number of block sizes")
    a = ap.parse_args()
    run(a.quick, a.out, clearance=a.clearance_mm * 1e-3, n_sizes=a.sizes)
