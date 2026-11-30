# Unresolved mismatches

Discrepancies between the Python results, the saved MATLAB/COMSOL outputs, and the thesis that couldn't be resolved. Policy (Patrick, 2026-11-30): record them here and keep implementing.

Each entry gives what was compared, the numbers, the suspected causes, what was tried, and the status.

## M1. Saved COMSOL field map vs thesis homogeneity figures

- **Compared**: `matlab/ExampleScripts/HeadOptimizedMagnetArray/COMSOLfiles/DataFiles/Dat_example_200625_N026_w0_Br1p42_mur1p05_20200625T142950_vol7m.txt` over `ROImsk_or_vol` (11,617 voxels) vs thesis §7.3.
- **Numbers**: saved file: mean |B| 69.88 mT, range/mean 1.93%. Thesis: continuous design 69.9 mT, range 0.76 mT (1.09%); discrete design 70.0 mT, range 1.02 mT (1.46%).
- **Suspected causes**: the file may be a different design (its name says `Rounded_N026`, while the thesis rounds to 13 sizes), or a different ROI or mask edge. Patrick recalls all computations used the same ROI.
- **Tried**: nothing beyond the comparison so far. Next: plan step S1.3.
- **Status**: open.

## M2. magpylib full-design field vs saved COMSOL field

- **Compared**: magpylib cuboids built from `MagStruct_OptExample_200625.mat` (continuous sizes), with material response (χ = 0.05, 1 cell per block), vs the same COMSOL file.
- **Numbers**: relative vector RMSE 0.60%. Mean |B| 69.85 vs 69.88 mT. Range/mean 3.02% (Python) vs 1.93% (COMSOL).
- **Suspected causes**: continuous vs rounded block sizes; COMSOL mesh error; voxels near the ROI edge dominate range/mean.
- **Tried**: 8 cells per block (0.66%, no better). Next: plan step S1.3.
- **Status**: open. It meets the ≤ 0.6% vector-RMSE target, but the range/mean difference is unexplained.
