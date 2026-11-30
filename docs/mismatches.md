# Unresolved mismatches

Discrepancies between the Python results, the saved MATLAB/COMSOL outputs, and the thesis that couldn't be resolved. Policy (Patrick, 2026-11-30): record them here and keep implementing.

Each entry gives what was compared, the numbers, the suspected causes, what was tried, and the status.

## M1. Saved COMSOL field map vs thesis homogeneity figures

- **Compared**: `matlab/ExampleScripts/HeadOptimizedMagnetArray/COMSOLfiles/DataFiles/Dat_example_200625_N026_w0_Br1p42_mur1p05_20200625T142950_vol7m.txt` over `ROImsk_or_vol` (11,617 voxels) vs thesis §7.3.
- **Numbers**: saved file: mean |B| 69.88 mT, range 1.35 mT, range/mean 1.93%. Thesis: continuous design 69.9 mT, range 0.76 mT (1.09%); discrete design 70.0 mT, range 1.02 mT (1.46%).
- **Found (S1.3)**: the saved file is the **continuous** design. `Comsol_buildmodel_func_example_200625.m` computes rounded sizes (N = 26 levels, saved to `Mag_ydims_Rounded_N026_*.mat`), but then overrides them with `ysz_all = ysz_all_unrnd` before building the model. So the `N026` in the file name refers to that unused rounding. The Python field with the continuous sizes matches this file to 0.074%.
- **Still open**: the mean field agrees with the thesis (69.9 mT), but the range does not (1.35 vs 0.76 mT). The likely explanation is that the thesis figure used a different (e.g. eroded or surface) ROI, or the thesis-era design differs slightly from the example files. Patrick recalls that all computations used the same ROI.
- **Status**: open, not blocking.

## M2. magpylib full-design field vs saved COMSOL field — resolved

- **Was**: 0.60% relative vector RMSE, range/mean 3.02% (Python) vs 1.93% (COMSOL).
- **Cause**: my block rotation applied ψ about the wrong local axis (an intrinsic z-y-z rotation with φ − 90°, which gives the right magnetization direction but swaps the block's local x and y edges in its own plane). The MATLAB code (`placecube_3ang_BScon.m`, `gen_facver*.m`) uses `Rz(φ)·Rx(θ)·Rz(ψ)`.
- **Now**: 0.074% relative vector RMSE (1 cell per block; 0.063% with 8). Mean 69.93 vs 69.88 mT. Range/mean 1.84% vs 1.93%. Covered by `tests/test_fields.py::test_chapter7_design_matches_comsol`.
- **Status**: resolved 2026-11-30.
