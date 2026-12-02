# Phase 2: Requirements for the Python rewrite

*Drafted 2026-11-29 from the Phase 1 findings and Patrick's decisions; updated 2026-11-30 with his answers to the open questions (D9–D14). Status: draft for review.*

## 1. Goal

A clean, documented, pip-installable Python package that reproduces every design capability of the MATLAB toolkit in `matlab/` (the reference spec), with no paid software (no MATLAB, no COMSOL). It also comes with example scripts and notebooks that redo the thesis designs, so other people can follow and reuse the work.

## 2. Decisions already made

| # | Decision |
|---|---|
| D1 | Rewrite with the MATLAB code as the spec. Don't port line by line. |
| D2 | Python >= 3.13, developed in a local venv (`.venv/` in the repo root). |
| D3 | Pip-installable core package in `src/`. Design-specific examples live outside the package, as scripts and notebooks. |
| D4 | All four design pipelines and all their examples are in scope. Order: permanent magnets first (B0 array, then shims), then coils (gradient, then RF). |
| D5 | Remove the root-level `python/` directory. Keep `matlab/` unchanged as the reference. The unused MATLAB folders (`genrecon/`, `pulse/`, `FieldMapping/`) are not ported, but stay in `matlab/` as part of the record. |
| D6 | External PyPI dependencies are fine. |
| D7 | Field computation uses magpylib (or similar) in place of both COMSOL uses. **Modeling the magnet material's response (self- and mutual demagnetization) is required**, not optional. |
| D8 | The thesis PDF (`docs/McDaniel_ThesisPhD_EECS_200807.pdf`, 55.9 MB) is the reference for equations and figures. It is a local file and isn't committed yet. Committing it (possibly via Git LFS) is Patrick's call. |
| D9 | **Accuracy metric**: relative vector RMSE over the ROI voxels, `sqrt(Σ‖B_py − B_ref‖² / Σ‖B_ref‖²)`. Target: **≤ 0.6%** against the saved COMSOL field map in the full regression test (relaxed from 0.5% on 2026-11-30 to match the current magpylib-vs-COMSOL agreement, because other error sources such as block rounding and COMSOL mesh error are still unresolved). This may be tuned during development. Spatial error maps (Python vs COMSOL) are a required diagnostic output. |
| D10 | Distribution name `magnetostatic-design` (import name `magnetostatic_design`). |
| D11 | License: BSD 3-Clause. |
| D12 | Both continuous and discrete magnet parametrizations must be supported. Start with continuous (the Chapter 7 helmet B0 magnet). The design must leave room for discrete problems solved with genetic algorithms (shims, Chapter 6-style designs). |
| D13 | **Material response follows the thesis approach.** Precompute the field of single magnet blocks of each size, with self-demagnetization, and reduce it to spherical-harmonic (multipole) coefficients, so that the optimizer uses those. The material response is not recomputed inside the optimization loop. The full design, with self- and mutual demagnetization, is solved once after optimization for validation. |
| D14 | `.biot` export is dropped (it can be added later if needed). |

## 3. Repository layout (target)

```
pyproject.toml              package metadata, dependencies, tool config (ruff, pytest)
README.md                   what this is, install, quick start, link to thesis
LICENSE                     BSD 3-Clause
CLAUDE.md                   standing rules for contributors / Claude
docs/                       thesis PDF + phase docs (01_findings, 02_requirements, 03_plan, ...)
src/magnetostatic_design/   the installable package (`pip install magnetostatic-design`)
tests/                      pytest suite: unit, physics, and regression-vs-MATLAB tests
examples/
  magnet_array/             scripts + notebook reproducing HeadOptimizedMagnetArray
  shim_array/
  gradient_coils/
  rf_coil/
  block_validation/         Python replacement for BlockMultipoleComp (magpylib vs saved data)
matlab/                     unchanged reference implementation and data
```

Generated outputs (large matrices, results, STLs) go in a git-ignored `outputs/` directory, never into `src/` or `matlab/`.

## 4. Functional requirements

### 4.1 Core: geometry and targets (`geometry`, `roi`)
- R1. Define a region of interest (ROI) from a voxel mask (e.g. the brain mask in `matlab/datafiles`), from a primitive (sphere, ellipsoid, cylinder), or from points. Support "surface" and "volume" target sets, as the MATLAB code does.
- R2. Define magnet-block candidate positions on a surface (helmet/former), with optional mirror symmetry that reduces the number of design variables.
- R3. Coordinate and angle conventions are explicit, documented, and tested (the stored angles are an intrinsic z-x-z Euler rotation, `Rz(φ)·Rx(θ)·Rz(ψ)`, as used by the MATLAB COMSOL builder; see `geometry.py`).

### 4.2 Core: magnetic field computation (`fields`)
- R4. Field of permanent-magnet cuboid arrays via magpylib's analytic cuboid solution, as the default.
- R5. **Block library precomputation (replaces COMSOL use (a) and `BlockMultipoleComp`)**: for a block family (fixed dimensions plus one or more size parameters, material Br and μr or χ), solve each single block with self-demagnetization (`magpylib-material-response`), then extract its multipole coefficients up to a configurable degree (L = 5 as in the thesis). Store them as a function of block size (tabulated + interpolated, or as a polynomial correction to the analytic uniform-cuboid terms, as in the MATLAB code). The library is cached to disk and reusable across designs. It is validated against the saved `pf_1p05_*` coefficients and against direct single-block field evaluation.
- R6. **In-optimization field model**: B at ROI points = sum of rotated, translated block multipoles (Wigner/real-SH rotation, as in thesis §3.4.5), using precomputed per-position field matrices (as the MATLAB D1/D3/D5 matrices). This model excludes mutual demagnetization by design.
- R6b. **Full-design validation (replaces COMSOL use (b))**: solve the complete final design, with self- and mutual demagnetization, via `magpylib-material-response` (configurable cells per block). Report the field map, the in-optimization-model vs full-solve difference, and the metrics from R8.
- R6c. Discrete block options (for GA problems): precomputed per-option fields superposed during optimization, including the Chapter 6 trick of shifting precomputed field maps on a grid.
- R7. Biot-Savart field of wire paths (polylines) and surface current distributions for coils.
- R8. Field post-processing: |B|, mean, inhomogeneity (ppm, range/mean and std/mean), gradient linearity/efficiency, spherical-harmonic decomposition.

### 4.3 Design optimization (`design`)
- R9. **B0 magnet array (first target: Chapter 7 helmet)**: continuous optimization of block y-size and two orientation angles to minimize inhomogeneity, subject to a minimum mean field and per-block magnetization limits. Replaces `fmincon` with scipy (`trust-constr`/SLSQP), using analytic gradients where practical.
- R10. Conversion of an optimization result into a manufacturable block spec: rounding to a user-chosen discrete set of block sizes (the thesis used 13), reporting the RMS size error, Euler angles, and user-adjustable third angles (ψ) to avoid self-intersection, plus an intersection check.
- R11. **Discrete designs (passive shim array, and general discrete block arrays)**: discrete block-option optimization against a measured or target field. Replaces `ga`; the optimizer interface is shared with the continuous case where possible.
- R12. **Coils (gradient, RF)**: stream-function boundary-element design on a triangle mesh, i.e. basis functions, field (C), resistance (R), optional inductance (L) matrices, boundary-node reduction, and Tikhonov / generalized Tikhonov solves. Optional constrained QP via cvxpy.
- R13. Stream function → wire paths: mesh upsampling, isocontours, decimation, and smoothing.

### 4.4 Export and import (`io`)
- R14. Read MATLAB `.mat` reference data (scipy), OBJ/STL meshes, and the COMSOL text field export.
- R15. STL export: magnet blocks, tolerance "plugs", "coffers"; 2D and 3D coil windings, as combined and per-winding files. The meshes must be watertight (checked in tests).
- R16. Export field maps (`.npz`/CSV, optionally VTK) and block specs (JSON/CSV).

### 4.5 Visualization (`viz`)
- R18. 2D: slice mosaics of |B| or components with ROI masks, convergence plots, stream-function plots on the mesh (matplotlib).
- R19. 3D: magnet blocks colored by magnetization, coil windings, ROI, field on surfaces (pyvista or plotly, interactive in notebooks).

### 4.6 Examples
- R20. One example per MATLAB pipeline (magnet array, shim array, Gx/Gy/Gz, RF coil, block validation), each runnable end to end from a fresh venv. Each has a short "quick" mode (minutes on a laptop) and a "full" mode that reproduces the thesis results.
- R21. Each example compares its result against the saved MATLAB/COMSOL outputs and prints the agreement.

## 5. Validation requirements

- V1. Every module has unit tests. Every physics routine has at least one analytic test (dipole, uniformly magnetized sphere with and without χ, cuboid, current loop on axis, ideal gradient).
- V2. Regression tests against saved MATLAB outputs, with explicit tolerances. Field comparisons use the D9 metric.
- V3. **Magnet field acceptance test**: the Python full-design field (R6b) of the final example design must match the saved COMSOL field map (`Dat_example_..._vol7m.txt`) over the ROI with relative vector RMSE ≤ 0.6% (D9). Current measurement: **0.074%** (step S1.3 found that the 0.60% in §7 came from a 90° error in my ψ convention; see `docs/mismatches.md`, M2).
- V3b. The block library (R5) must reproduce the saved MATLAB correction coefficients `pf_1p05_*`, and the in-optimization model (R6) must reproduce the full single-block field to the D9 metric. Measured in M2: the dipole correction agrees to < 0.01%; the degree-3/5 corrections differ by up to 4.4% of the analytic term, because the COMSOL post-processing kept only the axial charge (`docs/mismatches.md`, M3); with that simplification Python reproduces `pf_1p05_*` to 0.05%. The difference changes the design's field by 0.0095%. A solved block's L ≤ 5 multipole field matches its full field to < 2e-5 outside the block's bounding sphere. On the Chapter 7 design, the in-optimization model (no mutual demagnetization) is 0.26% from the full solve and 0.32% from COMSOL; truncating at L = 5 costs 2.5e-6.
- V4. Optimizers are validated on outcome metrics (inhomogeneity, mean field, constraint satisfaction), not on matching the MATLAB parameters exactly, since a different optimizer will find a different but comparable optimum.
- V5. CI (GitHub Actions) runs the fast test suite on Windows and Linux on every PR. Slow "full" tests are marked and run on demand.

## 6. Non-functional requirements

- N1. Python >= 3.13; `pip install -e ".[dev]"` inside `.venv` sets up everything. Install instructions cover Windows (PowerShell) and Linux/macOS.
- N2. Readability: type hints, NumPy-style docstrings with units, no hidden global state, no date-stamped filenames, functions over scripts.
- N3. Tooling: ruff (lint + format), pytest, and optionally mypy. Pinned minimum versions in `pyproject.toml`.
- N4. Performance: the quick examples finish in minutes on a laptop (4 cores, 16 GB). No step needs the ~1 GB precomputed matrices of the MATLAB version unless asked.
- N5. Units are SI throughout. Inputs and outputs state their units.
- N6. `magpylib-material-response` is alpha (v0.16, "breaking API changes may happen"). Wrap it behind our own small interface and pin the version range, so an upstream change touches one module.

## 7. Evidence: can magpylib-material-response model material response?

**Short answer: yes, for the linear (recoil) regime that matters here, and it reproduces your COMSOL result.**

What it is: a BSD-3-licensed add-on from the magpylib organization (v0.16.0, alpha, Python >= 3.11). It has three solvers. `solve_face_charge` uses surface charges on uniform linear parts. `solve_cells` uses the method of moments on cells, and supports nonlinear B-H curves (`BHCurve`), anisotropic or varying susceptibility, and GMRES with FFT products. `solve_fem` (NGSolve, optional) is a finite-element cross-check. A solved model is an ordinary magpylib source.

Checks I ran (throwaway scripts, to be turned into proper tests in Phase 4):

| Test | Result |
|---|---|
| Uniformly magnetized sphere, Jr = 1.42 T, χ = 0.05, field outside vs exact analytic (J = Jr/(1+χ/3)) | error 2.5e-5 (with demag); 1.7% if demag is ignored |
| Single 1"×½"×1" block: cell solver (27 → 1000 cells) vs face-charge solver | agree to 1e-3 → 1e-4 |
| **Full 326-block example design vs saved COMSOL field (Br 1.42 T, μr 1.05), 11,617 ROI voxels** | see below |

| Model | mean \|B\| | relative vector error vs COMSOL |
|---|---|---|
| COMSOL (reference) | 69.88 mT | — |
| magpylib, no material response | 71.04 mT | 1.78% |
| magpylib + material response (1 cell/block, < 1 s) | 69.85 mT | **0.60%** |
| magpylib + material response (8 cells/block, 61 s) | 69.73 mT | 0.66% |
| *Update (S1.3), corrected block rotation `Rz(φ)Rx(θ)Rz(ψ)`*: material response, 1 cell/block | 69.93 mT | **0.074%** |
| *same, 8 cells/block* | 69.84 mT | 0.063% |

So including the material response cuts the error by about 3× and brings the mean field to within 0.04%. Caveats:
- The remaining ~0.6% (and a larger difference in the range/mean inhomogeneity: 30,200 vs 19,300 ppm) is most likely because COMSOL used *rounded* block sizes (`Mag_ydims_Rounded_N026_*.mat`) while I used the continuous sizes. COMSOL's own mesh error is also unknown. Range/mean is very sensitive to a few voxels at the ROI edge. This is investigated (time-boxed) in plan step S1.3.
- The face-charge solver can't handle all 326 blocks at once (≈58k unknowns, ≈27 GB dense), so the array needs the cell solver.
- Nonlinear behavior (operating beyond the knee of the demagnetization curve) is supported through `BHCurve` in the cell solver. At ~70 mT in an array like this, the blocks should stay in the linear region, but the package lets us check that.
- Maturity risk: it's alpha, single-maintainer, with frequent API changes (see N6). Fallback if it becomes unusable: a self-written linear method-of-moments solver on cuboid cells using magpylib's cuboid fields as the kernel. That's a few hundred lines, and we can validate it against the same tests.

## 8. Does the precompute-then-validate approach match the MATLAB code and the thesis?

Yes. This is what both did:
- `BlockMultipoleComp/` simulated a single 1"×y×1" N52 block, magnetized along z with μr = 1.05, in COMSOL for 20 y-sizes. It then projected the field onto spherical harmonics up to L = 5, subtracted the analytic uniform-cuboid multipoles, and fit 5th-order polynomials in y to the differences (`pf_1p05_L{1,3,5}M*`). Self-demagnetization lives entirely in those corrections.
- `Bcomp135_Mred` evaluates analytic multipoles + polynomial corrections for each block's size, rotates them with real-SH rotation matrices, and multiplies by the precomputed D1/D3/D5 field matrices. The optimizer never sees mutual demagnetization.
- Thesis §3.4.5 describes the same thing ("interpolating along these six curves"). §7.3 states that the final design was simulated in COMSOL and matched the in-optimization computation.
- Chapter 6 (the earlier discrete design) used a different precompute: full COMSOL field maps per block option, superposed and grid-shifted during a `ga` search. That is the model for R6c.

Differences or open points:
1. **Accuracy**: 0.60% today against the ≤ 0.6% target (D9). A likely contributor is that I used continuous block sizes while the COMSOL model looks like the rounded design.
2. **Which design is in the saved COMSOL file?** Its file name says `Rounded_N026`, but the thesis says the sizes were rounded to 13 values. The thesis also gives 1.09% (continuous) and 1.46% (discrete) ROI range, while this file shows 1.93% over `ROImsk_or_vol`. Patrick doesn't recall which file the thesis used, but all computations should have used the same ROI. Phase 3 checks it against `Mag_ydims_Rounded_N026_*.mat`. If it can't be resolved, it's logged in `docs/mismatches.md` and implementation continues.
3. The MATLAB method is specific to one block family (1"×y×1", magnetized along local z, one size parameter). The Python library generalizes the precompute to any block family and material, using the same API.
4. Python doesn't need COMSOL's numerical smoothing, the 8-fold symmetrization, or the finite-difference charge density used in `procComsol_all_*`. It can compute the multipoles of the solved block directly from the cell polarizations, which are available exactly.

## 9. Remaining open questions

1. Should the thesis PDF be committed (possibly via Git LFS) or stay local?

**Policy for historical questions** (Patrick, 2026-11-30): not every file or tool from the thesis work is available, so some discrepancies may never be resolved. When one persists, record it in `docs/mismatches.md` (what was compared, the numbers, suspected causes, what was tried) and continue implementing.
