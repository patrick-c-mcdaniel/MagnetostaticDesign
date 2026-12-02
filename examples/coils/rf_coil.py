"""Design the helmet RF (B1) coil (thesis Section 7.6; plan step S5.6).

The Python version of ``genMesh_import_RF_*``, ``RF_y_OptSetup_*``, ``RF_y_OptRun_*``,
``proc_RF_*`` and ``procRFv05_genSTL_*``:

1. **mesh**: a cylinder of radius 102.5 mm (x from 0 to 168 mm) closed by a hemisphere,
   with the vertices in front of the face removed (x >= 93.46 mm and z <= -39.14 mm),
   then moved radially onto the inner surface of the CAD helmet
   (``mesh_import/Helmet_v6p1_RFsurfonly_200119_v02_meter_bin.stl``), as MATLAB does.
   This reproduces the saved MATLAB mesh. ``--ideal`` keeps the cylinder and sphere.
2. **targets**: on the 7 mm grid of the magnet ROI, B_y = 1 inside the head region
   ``(x >= 0 and r_yz < 80 mm) or r < 80 mm`` up to the top of the ROI volume, and
   B_y = 0 in the same region above it (toward the neck).
3. **solve**: stream function, standard Tikhonov with λ = 6e-6, field component y.
   Compared with the saved MATLAB stream function.
4. **wires**: 16 contour levels, decimated to 7 mm steps; contours shorter than
   ``MIN_LENGTH`` are dropped. (MATLAB smoothed the contours in a spherical
   coordinate frame, picked 14 of 22 by hand, mirrored them in y and bent the ones
   under the nose onto a nose STL; those manual steps are not repeated here. The
   saved MATLAB wires, ``BSfiles/BS_RFLR_Example_200626.biot``, are evaluated the
   same way for comparison.)
5. **check**: Biot-Savart field of the wires: B1 per ampere at the isocenter and the
   homogeneity of the transverse field over the uniform and null target regions.
6. **export**: 2D ribbons and 3D windings (combined and one STL each).

Run from the repository root::

    python examples/coils/rf_coil.py
    python examples/coils/rf_coil.py --quick     # coarser mesh
    python examples/coils/rf_coil.py --ideal     # without the CAD helmet surface
    python examples/coils/rf_coil.py --smooth    # smoothed wires instead of decimated

Outputs go to ``outputs/rf_coil[_quick][_ideal][_smooth]/``.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import trimesh

from magnetostatic_design.coils import (
    StreamFunctionDesign,
    contour_levels,
    decimate,
    helmet_coil_mesh,
    isocontours,
    min_wire_spacing,
    project_radially,
    read_biot,
    smooth_wires,
    wire_field,
    write_windings,
)
from magnetostatic_design.geometry import ROI
from magnetostatic_design.io import reference as ref

ROOT = Path(__file__).resolve().parents[2]
RF_DIR = "ExampleScripts/HeadOptimizedRFCoil"
CAD_SURFACE = f"{RF_DIR}/mesh_import/Helmet_v6p1_RFsurfonly_200119_v02_meter_bin.stl"
RADIUS = 0.1025  # Dcyl = Dsph = 205 mm
X_MAX = 0.168
FACE_CUT = (0.09346, -0.03914)  # remove vertices with x >= 93.46 mm and z <= -39.14 mm
R_ROI = 0.08
REG = 6e-6
N_LEVELS = 16
MIN_LENGTH = 0.05  # m: shorter contours are dropped
SMOOTH_WIDTH = 5e-3  # m, standard deviation of the smoothing along the wire (--smooth)
SMOOTH_STEP = 3e-3  # m, point spacing of the smoothed wires
RHO_CU = 1.68e-8
WIRE_AREA = 1e-3 * 2e-3
#: thesis Section 7.6.1 (y-polarized design, transverse field |B_xy|): mean efficiency
#: over the uniform ROI (uT/A), its standard deviation (%), mean null-ROI field (%)
THESIS = {"mean_uT_per_A": 49.4, "std_pct": 14.9, "null_pct": 17.0}


def keep_mask(v: np.ndarray) -> np.ndarray:
    """Vertices kept by ``genMesh_import_RF``: all but the face opening.

    (MATLAB also splits at x = 0.2 m into a "cylinder" part, which is empty.)
    """
    return (v[:, 0] < 0.2) & ((v[:, 0] < FACE_CUT[0]) | (v[:, 2] > FACE_CUT[1]))


def rf_mesh(n_circ: int = 64, *, surface: str = "cad", root: Path | None = None):
    """The RF former: hemisphere-capped cylinder with the face opening cut out.

    ``surface="cad"`` moves it onto the CAD helmet surface (as MATLAB); ``"ideal"``
    keeps the cylinder and sphere of radius 102.5 mm.
    """
    m = helmet_coil_mesh(r_cyl=RADIUS, r_sph=RADIUS, x_max=X_MAX, n_circ=n_circ,
                         annulus_width=None)  # fmt: skip
    if surface == "ideal":
        return m.remove_vertices(~keep_mask(m.vertices))
    cad = trimesh.load(ref.reference_file(CAD_SURFACE, root), process=False)
    return project_radially(m, cad, keep_mask)


def target_points(root: Path | None = None) -> tuple[np.ndarray, np.ndarray, int]:
    """Target points and B_y values (unity points first, MATLAB column-major order).

    Returns ``(points, b_target, n_unity)``.
    """
    r = ref.load_magnet_roi(root)
    x, y, z = r.grid_x, r.grid_y, r.grid_z
    x_top = x[r.roi_volume].max()
    head = ((x >= 0) & (np.hypot(y, z) < R_ROI)) | (np.sqrt(x**2 + y**2 + z**2) < R_ROI)
    masks = [(x <= x_top) & head, (x > x_top) & head]
    pts = np.vstack([
        np.column_stack([g.ravel(order="F")[m.ravel(order="F")] for g in (x, y, z)])
        for m in masks
    ])  # fmt: skip
    n1 = int(masks[0].sum())
    return pts, np.r_[np.ones(n1), np.zeros(len(pts) - n1)], n1


def design(*, quick: bool = False, surface: str = "cad", root: Path | None = None) -> dict:
    mesh = rf_mesh(32 if quick else 64, surface=surface, root=root)
    pts, tgt, n1 = target_points(root)
    d = StreamFunctionDesign(mesh, pts, tgt, "y")
    return {"design": d, "psi": d.solve(REG), "n_unity": n1}


def wires(d: StreamFunctionDesign, psi: np.ndarray, n_levels: int = N_LEVELS, *,
          smooth_width: float | None = None):  # fmt: skip
    """Wire paths longer than ``MIN_LENGTH``, the current per wire and how many were
    dropped. Decimated to 7 mm steps, or smoothed with ``smooth_width`` (m)."""
    levels = contour_levels(psi, n_levels)
    raw = isocontours(d.mesh, psi, levels)
    if smooth_width:
        long = [c for c in raw if c.length >= MIN_LENGTH]
        kept = smooth_wires(long, d.mesh, width=smooth_width, step=SMOOTH_STEP,
                            min_spacing=min_wire_spacing(long)[0])  # fmt: skip
    else:
        kept = [c for c in (decimate(c) for c in raw) if c.length >= MIN_LENGTH]
    return kept, float(levels[1] - levels[0]), len(raw) - len(kept)


def _homogeneity(b: np.ndarray) -> dict:
    mean = float(b.mean())
    return {
        "mean": mean,
        "rms_deviation_pct": float(b.std() / abs(mean) * 100),
        "peak_to_peak_pct": float(np.ptp(b) / abs(mean) * 100),
    }


def check(paths, d: StreamFunctionDesign, n_unity: int, volume: ROI) -> dict:
    """Efficiency and homogeneity of the wire field (1 A in each wire).

    As in the thesis, the transverse field |B_xy| is compared over the uniform and
    null target regions. The design targets only B_y, so the null region is also
    reported for |B_y| alone; B_y is reported over the ROI volume.
    """
    b_iso = wire_field(paths, 1.0, np.zeros((1, 3)))[0]
    b_t = wire_field(paths, 1.0, d.points)
    b_xy = np.hypot(b_t[:, 0], b_t[:, 1]) * 1e6  # uT/A
    b_v = wire_field(paths, 1.0, volume.points)[:, 1] * 1e6
    uni = _homogeneity(b_xy[:n_unity])
    length = float(sum(c.length for c in paths))
    return {
        "wires": len(paths),
        "b1_at_isocenter_uT_per_A": float(b_iso[1] * 1e6),
        "uniform_roi_bxy_uT_per_A": uni,
        "null_roi_bxy_mean_pct": float(b_xy[n_unity:].mean() / uni["mean"] * 100),
        "null_roi_by_mean_pct": float(
            np.abs(b_t[n_unity:, 1]).mean() / np.abs(b_t[:n_unity, 1]).mean() * 100
        ),
        "roi_volume_by_uT_per_A": _homogeneity(b_v),
        "wire_length_m": length,
        "resistance_ohm": RHO_CU * length / WIRE_AREA,
    }


def compare_with_saved(d: StreamFunctionDesign, psi: np.ndarray, n_unity: int, volume: ROI,
                       root=None) -> dict:  # fmt: skip
    """The saved MATLAB stream function and wires (``optresults``, ``BSfiles``)."""
    s = ref.load_mat(f"{RF_DIR}/optresults/coil_red_RFLR_Example_200626.mat", root)["coil_red"]
    out = {}
    if len(psi) == len(s.s):
        from scipy.spatial import cKDTree

        dist, k = cKDTree(d.mesh.vertices).query(s.listNode)
        out["mesh_max_vertex_distance_m"] = float(dist.max())
        out["psi_rel_rmse"] = float(np.linalg.norm(psi[k] - s.s) / np.linalg.norm(s.s))
        out["psi_correlation"] = float(np.corrcoef(psi[k], s.s)[0, 1])
    wires = read_biot(ref.reference_file(f"{RF_DIR}/BSfiles/BS_RFLR_Example_200626.biot", root))
    # about 0.2 mm point spacing in the file: thinning to 2 mm changes the field by < 1e-4
    out["wires"] = check([decimate(w, dist_tol=2e-3) for w in wires], d, n_unity, volume)
    return out


def run(quick: bool = False, out_dir: Path | None = None, root=None, verbose: bool = True,
        surface: str = "cad", smooth: bool = False):  # fmt: skip
    name = "rf_coil" + ("_quick" if quick else "") + ("_ideal" if surface == "ideal" else "")
    name += "_smooth" if smooth else ""
    out_dir = Path(out_dir or ROOT / "outputs" / name)
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    res = design(quick=quick, surface=surface, root=root)
    d, psi, n1 = res["design"], res["psi"], res["n_unity"]
    paths, step, dropped = wires(d, psi, smooth_width=SMOOTH_WIDTH if smooth else None)
    volume = ROI.from_reference(ref.load_magnet_roi(root), "volume")
    summ = check(paths, d, n1, volume)
    b_sheet = d.field(psi)[:, 1]
    fit = np.linalg.norm(b_sheet - d.target) / np.linalg.norm(d.target)
    summ["thesis"] = THESIS
    summ["surface"] = surface
    summ["matlab"] = compare_with_saved(d, psi, n1, volume, root)
    summ |= {
        "vertices": d.mesh.n_vertices,
        "boundary_loops": len(d.mesh.boundary_loops()),
        "target_points": len(d.points),
        "unity_points": n1,
        "level_step": step,
        "dropped_short_contours": dropped,
        "sheet_target_region": _homogeneity(b_sheet[:n1]),
        "target_fit_rel_error": float(fit),
    }  # fmt: skip
    exp = write_windings(d.mesh, paths, out_dir, "RF")
    summ["stl"] = {k: str(v) for k, v in exp["paths"].items()} | exp["summary"]
    d.mesh.save(out_dir / "RF_mesh.obj")
    np.save(out_dir / "RF_psi.npy", psi)
    summ["seconds"] = time.perf_counter() - t0
    (out_dir / "results.json").write_text(json.dumps(summ, indent=1))
    if verbose:
        u = summ["uniform_roi_bxy_uT_per_A"]
        print(
            f"RF: {summ['wires']} wires ({dropped} short ones dropped), "
            f"{summ['wire_length_m']:.1f} m, "
            f"{summ['b1_at_isocenter_uT_per_A']:.1f} uT/A at the isocenter "
            f"({summ['seconds']:.0f} s)"
        )
        print(
            f"    uniform ROI |B_xy|: mean {u['mean']:.1f} uT/A, "
            f"std {u['rms_deviation_pct']:.1f}%; null ROI {summ['null_roi_bxy_mean_pct']:.1f}% "
            f"(|B_y| alone {summ['null_roi_by_mean_pct']:.1f}%) "
            f"(thesis {THESIS['mean_uT_per_A']} uT/A, {THESIS['std_pct']}%, "
            f"{THESIS['null_pct']}%)"
        )
        mt = summ["matlab"]
        w = mt["wires"]["uniform_roi_bxy_uT_per_A"]
        if "psi_rel_rmse" in mt:
            print(f"    vs MATLAB: psi relative RMS difference {mt['psi_rel_rmse']:.3f}, "
                  f"correlation {mt['psi_correlation']:.5f}")  # fmt: skip
        print(
            f"    MATLAB wires ({mt['wires']['wires']}): mean {w['mean']:.1f} uT/A, "
            f"std {w['rms_deviation_pct']:.1f}%; "
            f"null ROI {mt['wires']['null_roi_bxy_mean_pct']:.1f}%"
        )
    return summ


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--quick", action="store_true", help="coarser mesh (32 vertices around)")
    ap.add_argument("--ideal", action="store_true", help="cylinder and sphere, no CAD surface")
    ap.add_argument("--smooth", action="store_true", help="smooth the wires")
    args = ap.parse_args()
    run(args.quick, surface="ideal" if args.ideal else "cad", smooth=args.smooth)


if __name__ == "__main__":
    main()
