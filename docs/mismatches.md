# Unresolved mismatches

Discrepancies between the Python results, the saved MATLAB/COMSOL outputs, and the thesis that couldn't be resolved. Policy (Patrick, 2026-11-30): record them here and keep implementing.

Each entry gives what was compared, the numbers, the suspected causes, what was tried, and the status.

## M1. Saved COMSOL field map vs thesis homogeneity figures

- **Compared**: `matlab/ExampleScripts/HeadOptimizedMagnetArray/COMSOLfiles/DataFiles/Dat_example_200625_N026_w0_Br1p42_mur1p05_20200625T142950_vol7m.txt` over `ROImsk_or_vol` (11,617 voxels) vs thesis §7.3.
- **Numbers**: saved file: mean |B| 69.88 mT, range 1.35 mT, range/mean 1.93%. Thesis: continuous design 69.9 mT, range 0.76 mT (1.09%); discrete design 70.0 mT, range 1.02 mT (1.46%).
- **Found (S1.3)**: the saved file is the **continuous** design. `Comsol_buildmodel_func_example_200625.m` computes rounded sizes (N = 26 levels, saved to `Mag_ydims_Rounded_N026_*.mat`), but then overrides them with `ysz_all = ysz_all_unrnd` before building the model. So the `N026` in the file name refers to that unused rounding. The Python field with the continuous sizes matches this file to 0.074%.
- **Found (M2)**: the range difference comes from the blocks' ψ angles (rotation about each block's own magnetization axis). The optimizer (`optrun_jotunn_190528_v03_solload_run2.m`) fixes ψ = 0 in its own convention (`sss = zeros(Nmag,1)`, i.e. `psi_adj = -90°`). `gen_block_model_example.m` then loads ψ from `datafiles/Mag_psi_adj_ExampleNonzero_200625.mat` ("ExampleNonzero"), and the COMSOL example model was built with those angles. ψ doesn't change a block's dipole, but it does change its degree-3 and 5 moments. With the optimizer's ψ, the Python full solve (material response) gives mean 69.94 mT and **range 0.738 mT** (10,550 ppm) over the same volume ROI. The thesis reports 69.9 mT and 0.76 mT. With the example's nonzero ψ, it gives 1.289 mT, close to the COMSOL file.
- **Status**: explained, with a **provisional assumption**: the thesis metrics were computed with ψ = 0 (optimizer convention). Patrick (2026-11-30) can't confirm this from memory but finds it plausible given how closely the ψ = 0 Python numbers match the thesis. The example's ψ angles appear to be a demonstration of the ψ feature, not the thesis design. Revisit if the thesis-era block spec turns up.

## M2. magpylib full-design field vs saved COMSOL field — resolved

- **Was**: 0.60% relative vector RMSE, range/mean 3.02% (Python) vs 1.93% (COMSOL).
- **Cause**: my block rotation applied ψ about the wrong local axis (an intrinsic z-y-z rotation with φ − 90°, which gives the right magnetization direction but swaps the block's local x and y edges in its own plane). The MATLAB code (`placecube_3ang_BScon.m`, `gen_facver*.m`) uses `Rz(φ)·Rx(θ)·Rz(ψ)`.
- **Now**: 0.074% relative vector RMSE (1 cell per block; 0.063% with 8). Mean 69.93 vs 69.88 mT. Range/mean 1.84% vs 1.93%. Covered by `tests/test_fields.py::test_chapter7_design_matches_comsol`.
- **Status**: resolved 2026-11-30.

## M3. Block self-demagnetization corrections: Python vs COMSOL (`pf_1p05_*`)

- **Compared**: multipole corrections (solved block minus uniform block) for a 1" x y x 1" block, μr = 1.05, Br = 1.42 T, y from 1.27 to 25.4 mm. Python: magpylib-material-response with about 1,000 cells, with the moments summed exactly over the cells (`library.BlockLibrary.build`). MATLAB: COMSOL, projected onto spherical harmonics by `procComsol_all_190311_Mz.m`, then fitted with degree-5 polynomials.
- **Numbers** (largest difference over y, as a fraction of the largest analytic term of that (l, m)): L1M0 < 0.01% (the dipole correction agrees to 3 to 4 digits); L3M0 4.4%; L3M2 0.3%; L5M0 0.2%; L5M2 0.6%; L5M4 1.1%.
- **Effect on the field**: on the Chapter 7 design (volume ROI), the forward model with the Python library and with the MATLAB library differ by 0.0095% relative vector RMSE. That is well below every other error in the chain.
- **Cause (found 2026-11-30)**: the COMSOL post-processing kept only the **axial** magnetic charge. `procComsol_all_190311_Mz.m` integrates `-d/dz` of the z-component of the exported field quantity against `r^l Y_lm`, so it drops the transverse (x, y) magnetization that the demagnetizing field induces near the block's edges (up to 1.7% of Mz). Dropping those components from the Python solution (`solve_block_moments(..., axial_charge_only=True)`) reproduces all six `pf_1p05_*` corrections to within 0.05% of each analytic term. The dipole is unaffected because its z-moment is `∫ Mz dV` either way, which is why L1M0 agrees.
- **Which is right**: the full moments. At 80 mm from a solved ½" block, its L ≤ 5 multipole field matches the exact (magpylib) field to 1.5e-5 with the full moments, and only to 2.0e-4 with the axial-only moments (`tests/test_library.py`).
- **Status**: explained. The Python library uses the full moments. `tests/test_library.py` checks both the reproduction of `pf_1p05_*` with axial-only charge and the better field accuracy of the full moments.


## M4. Optimized homogeneity: Python vs thesis — not a mismatch, recorded for context

- **Compared**: the M3 pipeline from the Halbach start vs the thesis designs, full solve with material response over the volume ROI.
- **Numbers**: Python rounded (13 sizes) and buildable: range 0.055 mT at 70.0 mT. Thesis: 0.76 mT continuous, 1.02 mT discrete.
- **Why Python is about 15x better**: (1) the thesis optimizer ran from `fmincon` to a stopping point well above the optimum the same model allows (at the saved `Mout`, the model surface range is 0.72 mT; Python reaches 0.016 mT with the same model form and constraints (and its own block library) when overlaps are allowed); (2) Python folds mutual demagnetization into the optimization (full-solve offset rounds), which the thesis left out; (3) after rounding, Python re-optimizes block directions at the fixed sizes instead of accepting the rounding loss. Not yet checked: sensitivity to manufacturing tolerances (Br spread, angle and position errors), which may dominate at this level.
- **Status**: open for review by Patrick; no code change expected.

## M5. Half-block "dummy option" in the shim GA: MATLAB vs Python

- **Compared**: the shim design with three options (empty, half block, full block), then the half blocks replaced by "empty" (`proc_results_200110_v05p3.m`), MATLAB `ga` vs `discrete.optimize_ga` with the same settings.
- **Numbers**: the saved MATLAB result uses the half block at 3 of 890 positions (0.800 mT; 0.878 mT without them). The thesis (Section 3.5.2) reports 4 of 889 and 0.721 mT for a "3 Block Options" run, and 1.741 mT for a run with only two options. The Python GA reaches a slightly better 3-option range (0.725 mT), but uses the half block at about 220 positions, so removing them gives 1.1 to 1.35 mT (0.85 mT after a polish with two options).
- **Suspected cause**: MATLAB's integer `ga` uses its own operators (Laplace crossover, power mutation, a penalty for constraints), which evidently push variables toward the bounds; the Python GA picks options uniformly. In the thesis, the dummy option helped the two-option MATLAB run (1.741 mT) a lot.
- **Resolution in practice**: with the Python GA, the two-option problem works better on its own: 0.692 mT (0.703 mT in a full solve with material response), better than the thesis shim as built. The example's "buildable" recipe does that.
- **Status**: open, low priority; no code change planned unless Patrick wants MATLAB's operators reproduced.

## M6. Gx gradient efficiency: Python vs thesis

- **Compared**: isocenter efficiency of the Gx wires (Biot-Savart, 1 A per wire, finite difference over ±5 mm), two layers, vs thesis Section 7.5.
- **Numbers**: Python 0.584 mT/m/A vs thesis 0.488 (+20%). Gy: 0.947 vs 0.946; Gz: 1.075 vs 1.081. Wire lengths agree to within 2% for Gx and Gy (82.8 vs 84.7 m, 84.5 vs 84.6 m), 4% for Gz.
- **What matches**: the Gx stream function reproduces the saved MATLAB result (relative RMS difference 1.1e-4) and the saved Gx contours have nearly the same total length (41.67 vs 41.40 m per layer). So the difference is downstream of the solve.
- **Possible causes, not checked**: the thesis value may be for a different Gx variant (Fig. 7-22 compares Gx with and without the annulus), for the hand-edited contour set as wound, or measured at a different point than the isocenter. The saved `.biot` files and the Bfield-of-wires scripts would settle it.
- **Status**: open for review by Patrick.

## M7. RF coil: missing CAD surface and saved results

- **Missing**: `mesh_import/Helmet_v6p1_RFsurfonly_200119_v02_meter_bin.stl` (the CAD helmet surface the RF mesh was projected onto), `STL_import/Helmet_v6p1_nose_v01_200120_meter_bin.stl`, and `optresults/coil_red_RFLR_Example_200626.mat`. The S5.6 *R* validation planned against the saved RF result is not possible.
- **What Python does instead**: designs on the ideal surface (cylinder and hemisphere of radius 102.5 mm, the face opening cut as in `genMesh_import_RF_200119_v01.m`). In that script the cylinder mask is `x >= 0.2`, which is empty, so effectively all kept vertices go through the spherical projection; the cut condition is the same either way.
- **Numbers vs thesis Section 7.6.1**: uniform-ROI |B_xy| std 13.4% vs 14.9%; mean 38.5 vs 49.4 µT/A (the CAD surface sits closer to the head, and the thesis wound a hand-picked contour set); null ROI 40% (|B_xy|) or 20% (|B_y| only) vs 17%. The design targets only B_y, so B_x near the neck is unconstrained.
- **Status**: open. With the two STLs, `CoilMesh.load` plus a radial projection would reproduce the MATLAB mesh.

## M8. No saved coil STLs; MATLAB mesh orientation — recorded for context

- The plan's S5.4 *R* check (Hausdorff distance to the saved `Gx_*_3d.stl` and per-winding STLs) is not possible: no coil STLs are saved in the repository. S5.4 is validated analytically instead (watertight solids, exact volume and ribbon area).
- The saved Gx mesh is inconsistently wound (6,032 of 7,568 faces point inward). The CoilDesign toolbox doesn't need consistent winding because `basisFunction4` orients each face away from `coil.center`. Python does the same in `StreamFunctionDesign` (`CoilMesh.facing_away_from`), which is what makes the saved stream function reproducible. For surfaces that aren't star-shaped about a center, `CoilMesh.oriented` gives consistent winding instead.
- **Status**: no action needed.

