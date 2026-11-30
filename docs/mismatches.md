# Unresolved mismatches

Discrepancies between the Python results, the saved MATLAB/COMSOL outputs, and the thesis that couldn't be resolved. Policy (Patrick, 2026-11-30): record them here and keep implementing.

Each entry gives what was compared, the numbers, the suspected causes, what was tried, and the status.

## M1. Saved COMSOL field map vs thesis homogeneity figures

- **Compared**: `matlab/ExampleScripts/HeadOptimizedMagnetArray/COMSOLfiles/DataFiles/Dat_example_200625_N026_w0_Br1p42_mur1p05_20200625T142950_vol7m.txt` over `ROImsk_or_vol` (11,617 voxels) vs thesis §7.3.
- **Numbers**: saved file: mean |B| 69.88 mT, range 1.35 mT, range/mean 1.93%. Thesis: continuous design 69.9 mT, range 0.76 mT (1.09%); discrete design 70.0 mT, range 1.02 mT (1.46%).
- **Found (S1.3)**: the saved file is the **continuous** design. `Comsol_buildmodel_func_example_200625.m` computes rounded sizes (N = 26 levels, saved to `Mag_ydims_Rounded_N026_*.mat`), but then overrides them with `ysz_all = ysz_all_unrnd` before building the model. So the `N026` in the file name refers to that unused rounding. The Python field with the continuous sizes matches this file to 0.074%.
- **Found (M2)**: the range difference comes from the blocks' ψ angles (rotation about each block's own magnetization axis). The optimizer (`optrun_jotunn_190528_v03_solload_run2.m`) fixes ψ = 0 in its own convention (`sss = zeros(Nmag,1)`, i.e. `psi_adj = -90°`). `gen_block_model_example.m` then loads ψ from `datafiles/Mag_psi_adj_ExampleNonzero_200625.mat` ("ExampleNonzero"), and the COMSOL example model was built with those angles. ψ doesn't change a block's dipole, but it does change its degree-3 and 5 moments. With the optimizer's ψ, the Python full solve (material response) gives mean 69.94 mT and **range 0.738 mT** (10,550 ppm) over the same volume ROI. The thesis reports 69.9 mT and 0.76 mT. With the example's nonzero ψ, it gives 1.289 mT, close to the COMSOL file.
- **Status**: explained (pending Patrick's confirmation that the thesis design used ψ = 0). The example's ψ angles appear to be a demonstration of the ψ feature, not the thesis design.

## M2. magpylib full-design field vs saved COMSOL field — resolved

- **Was**: 0.60% relative vector RMSE, range/mean 3.02% (Python) vs 1.93% (COMSOL).
- **Cause**: my block rotation applied ψ about the wrong local axis (an intrinsic z-y-z rotation with φ − 90°, which gives the right magnetization direction but swaps the block's local x and y edges in its own plane). The MATLAB code (`placecube_3ang_BScon.m`, `gen_facver*.m`) uses `Rz(φ)·Rx(θ)·Rz(ψ)`.
- **Now**: 0.074% relative vector RMSE (1 cell per block; 0.063% with 8). Mean 69.93 vs 69.88 mT. Range/mean 1.84% vs 1.93%. Covered by `tests/test_fields.py::test_chapter7_design_matches_comsol`.
- **Status**: resolved 2026-11-30.

## M3. Block self-demagnetization corrections: Python vs COMSOL (`pf_1p05_*`)

- **Compared**: multipole corrections (solved block minus uniform block) for a 1" x y x 1" block, μr = 1.05, Br = 1.42 T, y from 1.27 to 25.4 mm. Python: magpylib-material-response with about 1,000 cells, with the moments summed exactly over the cells (`library.BlockLibrary.build`). MATLAB: COMSOL, projected onto spherical harmonics by `procComsol_all_190311_Mz.m`, then fitted with degree-5 polynomials.
- **Numbers** (largest difference over y, as a fraction of the largest analytic term of that (l, m)): L1M0 < 0.01% (the dipole correction agrees to 3 to 4 digits); L3M0 4.4%; L3M2 0.3%; L5M0 0.2%; L5M2 0.6%; L5M4 1.1%.
- **Effect on the field**: on the Chapter 7 design (volume ROI), the forward model with the Python library and with the MATLAB library differ by 0.0095% relative vector RMSE. That is well below every other error in the chain.
- **Suspected cause**: the COMSOL post-processing. It estimates the charge density from a finite difference of Bz on a grid, after 8-fold symmetrization and `smooth3`, over a truncated box. The Python moments are exact sums over the solved cells, converged to about 1e-4 between 1,000 and 3,600 cells. The dipole term is the most robust to that post-processing, and it agrees.
- **Status**: recorded, not blocking. `tests/test_library.py::test_python_library_vs_comsol_corrections` guards the agreement.

