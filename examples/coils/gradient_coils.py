"""Design the helmet gradient coils Gx, Gy, Gz (thesis Section 7.5; plan step S5.5).

One parameterized pipeline for the three MATLAB copies (``genMesh_G*``, ``OptSetupG*``,
``OptRunG*``, ``procG*``, ``STLgenG*``):

1. **mesh**: a cylinder (x up to 177 mm) joined to a spherical cap; Gx adds a 30 mm flat
   annulus at the open end. Each coil sits on its own radius so the three nest.
2. **targets**: the boundary of the ROI volume swept toward the opening (by 3 + 3 voxels
   for Gx, 2 + 2 for Gy, Gz), with B_z = G * (x, y or z), G = 0.5 mT/m.
3. **solve**: stream function on the mesh, standard Tikhonov with λ = 1e-6.
4. **wires**: 30 contour levels (MATLAB levels), decimated to 7 mm steps; each wire
   carries the level step (the current for G = 0.5 mT/m).
5. **check**: Biot-Savart field of the wires: efficiency at the isocenter (mT/m per A,
   one layer of windings; the built coils had two), gradient and linearity over the
   ROI volume, wire length and resistance.
6. **export**: 2D ribbons, 3D windings (combined and one STL each), 1.074 mm wide.

Each coil is compared with the saved MATLAB stream function, contours and wires
(``optresults/G*_coil_red_*``, ``cont_G*_all_*``, ``BSfiles/*.biot``).

Run from the repository root::

    python examples/coils/gradient_coils.py            # x, y and z
    python examples/coils/gradient_coils.py --axes x --quick

Outputs go to ``outputs/gradient_coils[_quick]/``.
"""

from __future__ import annotations

import argparse
import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy import ndimage

from magnetostatic_design.coils import (
    StreamFunctionDesign,
    contour_levels,
    decimate,
    helmet_coil_mesh,
    isocontours,
    read_biot,
    wire_field,
    write_windings,
)
from magnetostatic_design.geometry import ROI
from magnetostatic_design.io import reference as ref

ROOT = Path(__file__).resolve().parents[2]
GRAD_DIR = "ExampleScripts/HeadOptimizedGradient"
GRADIENT = 0.5e-3  # T/m: target B_z = 0.5 mT/m * coordinate (``0.005 * 0.1``)
REG = 1e-6
N_LEVELS = 30
RHO_CU = 1.68e-8
WIRE_AREA = 1e-3 * 2e-3  # the MATLAB wire: 1 mm x 2 mm
AWG18_OHM_PER_M = 0.02095  # the wire the thesis coils were wound with
#: thesis Section 7.5 (two layers of AWG18 per coil): simulated isocenter efficiency
#: (mT/m/A), and the wire length used (m)
THESIS = {"x": (0.488, 84.7), "y": (0.946, 84.6), "z": (1.081, 91.1)}

#: per-axis setup from genMesh_G*.m and OptSetupG*.m
COILS = {
    "x": {"r_cyl": 0.177, "r_sph": 0.192, "annulus_width": 0.03, "shift": 3},
    "y": {"r_cyl": 0.180, "r_sph": 0.195, "annulus_width": None, "shift": 2},
    "z": {"r_cyl": 0.183, "r_sph": 0.198, "annulus_width": None, "shift": 2},
}


def target_points(shift: int, root: Path | None = None) -> np.ndarray:
    """Boundary voxels of the ROI volume swept along +x by ``shift`` and ``2 shift`` voxels.

    As ``OptSetupG*.m``: ``imerode`` with a 3x3x3 cube (outside counts as inside), and
    the points in MATLAB (column-major) order.
    """
    r = ref.load_magnet_roi(root)
    v = r.roi_volume
    m = v | np.roll(v, shift, 0) | np.roll(v, 2 * shift, 0)
    b = m & ~ndimage.binary_erosion(m, np.ones((3, 3, 3)), border_value=1)
    grids = (r.grid_x, r.grid_y, r.grid_z)
    return np.column_stack([g.ravel(order="F")[b.ravel(order="F")] for g in grids])


def design(axis: str, *, quick: bool = False, root: Path | None = None) -> dict:
    """Mesh, targets and stream function for one axis. Returns a dict of the pieces."""
    cfg = COILS[axis]
    n_circ = 32 if quick else 64
    mesh = helmet_coil_mesh(r_cyl=cfg["r_cyl"], r_sph=cfg["r_sph"],
                            annulus_width=cfg["annulus_width"], n_circ=n_circ)  # fmt: skip
    pts = target_points(cfg["shift"], root)
    idx = "xyz".index(axis)
    d = StreamFunctionDesign(mesh, pts, GRADIENT * pts[:, idx], "z")
    psi = d.solve(REG)
    return {"design": d, "psi": psi, "axis": axis}


def wires(d: StreamFunctionDesign, psi: np.ndarray, n_levels: int = N_LEVELS):
    levels = contour_levels(psi, n_levels)
    paths = [decimate(c) for c in isocontours(d.mesh, psi, levels)]
    return paths, float(levels[1] - levels[0])


def check(axis: str, paths, step: float, volume: ROI) -> dict:
    """Field of the wires (current ``step`` each) over the ROI volume."""
    idx = "xyz".index(axis)
    pts = volume.points
    bz = wire_field(paths, step, pts)[:, 2]
    coord = pts[:, idx]
    g_fit = float(np.dot(coord, bz) / np.dot(coord, coord))
    dev = bz - g_fit * coord
    length = float(sum(c.length for c in paths))
    eff = isocenter_efficiency(axis, paths)
    scale = abs(g_fit) * np.abs(coord).max() / 100
    return {
        "wires": len(paths),
        "current_per_wire_A": step,
        "efficiency_mT_per_m_per_A": eff,
        "gradient_in_roi_mT_per_m": g_fit * 1e3,
        "max_linearity_error_pct": float(np.abs(dev).max() / scale),
        "rms_linearity_error_pct": float(np.sqrt(np.mean(dev**2)) / scale),
        "wire_length_m": length,
        "resistance_ohm": RHO_CU * length / WIRE_AREA,
        "resistance_awg18_ohm": AWG18_OHM_PER_M * length,
    }  # fmt: skip


#: saved MATLAB wire files (BiotSavart format), one layer, 1 A
BIOT_FILES = {
    "x": "coilGxBS_Example_200626.biot",
    "y": "coilGy_190614_v04p0.biot",
    "z": "coilGz_190614_v05p0.biot",
}


def isocenter_efficiency(axis: str, paths) -> float:
    """dB_z/d(axis) at the isocenter (mT/m per A in every wire), over ±5 mm."""
    h = 5e-3
    ends = np.zeros((2, 3))
    ends[:, "xyz".index(axis)] = [-h, h]
    b = wire_field(paths, 1.0, ends)[:, 2]
    return float((b[1] - b[0]) / (2 * h)) * 1e3


def _densify(paths, step: float = 2e-4) -> np.ndarray:
    out = []
    for c in paths:
        p = np.vstack([c.points, c.points[:1]]) if c.closed else c.points
        for a, b in itertools.pairwise(p):
            n = max(2, int(np.linalg.norm(b - a) / step))
            out.append(a + np.linspace(0, 1, n)[:, None] * (b - a))
    return np.vstack(out)


def compare_with_saved(axis: str, d: StreamFunctionDesign, psi: np.ndarray, paths=None,
                       root=None) -> dict:  # fmt: skip
    """The saved MATLAB stream function, contours and wires (``optresults``, ``BSfiles``)."""
    g = f"G{axis}"
    s = ref.load_mat(f"{GRAD_DIR}/optresults/{g}_coil_red_Example_200626.mat", root)["coil_red"]
    c = ref.load_mat(f"{GRAD_DIR}/optresults/cont_{g}_all_Example_200626.mat", root)
    c = c[f"cont_{g}_all"]
    out = {"saved_contours": len(c),
           "saved_wire_length_m": float(sum(np.linalg.norm(np.diff(x.T, axis=0), axis=1).sum()
                                            for x in c))}  # fmt: skip
    if len(psi) == len(s.s):
        # the saved mesh is the same mesh with its vertices sorted (boundary first)
        from scipy.spatial import cKDTree

        _, k = cKDTree(d.mesh.vertices).query(s.listNode)
        out["psi_rel_rmse"] = float(np.linalg.norm(psi[k] - s.s) / np.linalg.norm(s.s))
        out["psi_correlation"] = float(np.corrcoef(psi[k], s.s)[0, 1])
    wires = read_biot(ref.reference_file(f"{GRAD_DIR}/BSfiles/{BIOT_FILES[axis]}", root))
    out["biot_wires"] = len(wires)
    out["biot_wire_length_m"] = float(sum(w.length for w in wires))
    # the .biot files run the current the other way round: report the magnitude
    out["biot_efficiency_mT_per_m_per_A"] = abs(isocenter_efficiency(axis, wires))
    if paths is not None:
        from scipy.spatial import cKDTree

        # distance from the saved wires (about 0.2 mm point spacing) to these wire paths
        dist = cKDTree(_densify(paths)).query(np.vstack([w.points for w in wires]))[0]
        out["wire_distance_median_mm"] = float(np.median(dist) * 1e3)
        out["wire_distance_p95_mm"] = float(np.percentile(dist, 95) * 1e3)
    return out


def run(axes: str = "xyz", quick: bool = False, out_dir: Path | None = None, root=None,
        verbose: bool = True) -> dict:  # fmt: skip
    out_dir = Path(
        out_dir or ROOT / "outputs" / ("gradient_coils_quick" if quick else "gradient_coils")
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    r = ref.load_magnet_roi(root)
    volume = ROI.from_reference(r, "volume")
    results = {}
    for axis in axes:
        t0 = time.perf_counter()
        res = design(axis, quick=quick, root=root)
        d, psi = res["design"], res["psi"]
        paths, step = wires(d, psi)
        summ = check(axis, paths, step, volume)
        summ["target_fit_rel_error"] = float(
            np.linalg.norm(d.field(psi)[:, 2] - d.target) / np.linalg.norm(d.target)
        )
        summ["vertices"] = d.mesh.n_vertices
        summ["target_points"] = len(d.points)
        eff_t, len_t = THESIS[axis]
        summ["thesis"] = {
            "efficiency_mT_per_m_per_A": eff_t,
            "wire_length_m": len_t,
            "two_layer_efficiency_mT_per_m_per_A": 2 * summ["efficiency_mT_per_m_per_A"],
            "two_layer_wire_length_m": 2 * summ["wire_length_m"],
        }
        summ["matlab"] = compare_with_saved(axis, d, psi, paths, root)
        exp = write_windings(d.mesh, paths, out_dir, f"G{axis}")
        summ["stl"] = {k: str(v) for k, v in exp["paths"].items()} | exp["summary"]
        d.mesh.save(out_dir / f"G{axis}_mesh.obj")
        np.save(out_dir / f"G{axis}_psi.npy", psi)
        summ["seconds"] = time.perf_counter() - t0
        results[axis] = summ
        if verbose:
            print(
                f"G{axis}: {summ['wires']} wires, "
                f"{summ['efficiency_mT_per_m_per_A']:.3f} mT/m/A, "
                f"{summ['wire_length_m']:.1f} m, {summ['resistance_ohm']:.3f} ohm, "
                f"linearity error max {summ['max_linearity_error_pct']:.1f}% "
                f"({summ['seconds']:.0f} s)"
            )
            t = summ["thesis"]
            print(
                f"    two layers: {t['two_layer_efficiency_mT_per_m_per_A']:.3f} mT/m/A, "
                f"{t['two_layer_wire_length_m']:.1f} m "
                f"(thesis {eff_t:.3f} mT/m/A, {len_t:.1f} m)"
            )
            mt = summ["matlab"]
            psi_txt = (f"psi relative RMS difference {mt['psi_rel_rmse']:.1e}, "
                       if "psi_rel_rmse" in mt else "")  # fmt: skip
            print(
                f"    vs MATLAB: {psi_txt}saved wires {mt['biot_wires']}, "
                f"{mt['biot_wire_length_m']:.1f} m, "
                f"{mt['biot_efficiency_mT_per_m_per_A']:.3f} mT/m/A; distance to them "
                f"median {mt['wire_distance_median_mm']:.2f} mm, "
                f"95% {mt['wire_distance_p95_mm']:.2f} mm"
            )
    (out_dir / "results.json").write_text(json.dumps(results, indent=1))
    return results


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--axes", default="xyz")
    ap.add_argument("--quick", action="store_true", help="coarser meshes (32 vertices around)")
    args = ap.parse_args()
    run(args.axes, args.quick)


if __name__ == "__main__":
    main()
