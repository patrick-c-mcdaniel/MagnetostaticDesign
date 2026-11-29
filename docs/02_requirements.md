# Phase 2: Requirements for the Python rewrite

*Drafted 2026-11-29 from the Phase 1 findings and Patrick's decisions. Status: draft for review.*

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

## 3. Repository layout (target)

```
pyproject.toml              package metadata, dependencies, tool config (ruff, pytest)
README.md                   what this is, install, quick start, link to thesis
LICENSE                     (to choose; see open questions)
CLAUDE.md                   standing rules for contributors / Claude
docs/                       thesis PDF + phase docs (01_findings, 02_requirements, 03_plan, ...)
src/magnetostatic_design/   the installable package (name to confirm)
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
- R3. Coordinate and angle conventions are explicit, documented, and tested (Phase 1 found the stored angles are a ZYZ Euler rotation with φ offset by −90°).

### 4.2 Core: magnetic field computation (`fields`)
- R4. Field of permanent-magnet cuboid arrays via magpylib's analytic cuboid solution, as the default.
- R5. **Material response**: a linear recoil model (μr or χ per block, from Br and coercivity or the datasheet μr), solved for the whole array including mutual interaction, via `magpylib-material-response`. Configurable discretization (cells per block), so accuracy can be traded against speed.
- R6. Fast linear "field matrix" mode for the optimizer inner loop (B = A·m for fixed geometry), with the material response available either inside the loop or as an outer correction step (to be decided in Phase 3 by benchmarking).
- R7. Biot-Savart field of wire paths (polylines) and surface current distributions for coils.
- R8. Field post-processing: |B|, mean, inhomogeneity (ppm, range/mean and std/mean), gradient linearity/efficiency, spherical-harmonic decomposition.

### 4.3 Design optimization (`design`)
- R9. **B0 magnet array**: continuous optimization of block magnetization/orientation (and block size, see Q4) to minimize inhomogeneity, subject to a minimum mean field and per-block magnetization limits. Replaces `fmincon` with scipy (`trust-constr`/SLSQP), using analytic gradients where practical.
- R10. Conversion of an optimization result into a manufacturable block spec, with discrete block sizes, Euler angles, and user-adjustable third angles (ψ) to avoid self-intersection, plus an intersection check.
- R11. **Passive shim array**: discrete (0/1/2-size) block optimization against a measured or target field. Replaces `ga`.
- R12. **Coils (gradient, RF)**: stream-function boundary-element design on a triangle mesh, i.e. basis functions, field (C), resistance (R), optional inductance (L) matrices, boundary-node reduction, and Tikhonov / generalized Tikhonov solves. Optional constrained QP via cvxpy.
- R13. Stream function → wire paths: mesh upsampling, isocontours, decimation, and smoothing.

### 4.4 Export and import (`io`)
- R14. Read MATLAB `.mat` reference data (scipy), OBJ/STL meshes, and the COMSOL text field export.
- R15. STL export: magnet blocks, tolerance "plugs", "coffers"; 2D and 3D coil windings, as combined and per-winding files. The meshes must be watertight (checked in tests).
- R16. Export field maps (`.npz`/CSV, optionally VTK) and block specs (JSON/CSV).
- R17. `.biot` export (Biot-Savart program format) for compatibility. Lower priority (Q6).

### 4.5 Visualization (`viz`)
- R18. 2D: slice mosaics of |B| or components with ROI masks, convergence plots, stream-function plots on the mesh (matplotlib).
- R19. 3D: magnet blocks colored by magnetization, coil windings, ROI, field on surfaces (pyvista or plotly, interactive in notebooks).

### 4.6 Examples
- R20. One example per MATLAB pipeline (magnet array, shim array, Gx/Gy/Gz, RF coil, block validation), each runnable end to end from a fresh venv. Each has a short "quick" mode (minutes on a laptop) and a "full" mode that reproduces the thesis results.
- R21. Each example compares its result against the saved MATLAB/COMSOL outputs and prints the agreement.

## 5. Validation requirements

- V1. Every module has unit tests. Every physics routine has at least one analytic test (dipole, uniformly magnetized sphere with and without χ, cuboid, current loop on axis, ideal gradient).
- V2. Regression tests against saved MATLAB outputs, with explicit tolerances. Tolerances are provisional until Patrick sets the accuracy metric (Q1).
- V3. **Magnet field acceptance test**: the Python field of the final example design must match the saved COMSOL field map (`Dat_example_..._vol7m.txt`) over the ROI. Current measurement (see §7): 0.60% relative vector error and 0.04% mean-field error with material response included.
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

So including the material response cuts the error by about 3× and brings the mean field to within 0.04%. Caveats:
- The remaining ~0.6% (and a larger difference in the range/mean inhomogeneity: 30,200 vs 19,300 ppm) is most likely because COMSOL used *rounded* block sizes (`Mag_ydims_Rounded_N026_*.mat`) while I used the continuous sizes. COMSOL's own mesh error is also unknown. Range/mean is very sensitive to a few voxels at the ROI edge. Pinning this down is the first validation step in Phase 3.
- The face-charge solver can't handle all 326 blocks at once (≈58k unknowns, ≈27 GB dense), so the array needs the cell solver.
- Nonlinear behavior (operating beyond the knee of the demagnetization curve) is supported through `BHCurve` in the cell solver. At ~70 mT in an array like this, the blocks should stay in the linear region, but the package lets us check that.
- Maturity risk: it's alpha, single-maintainer, with frequent API changes (see N6). Fallback if it becomes unusable: a self-written linear method-of-moments solver on cuboid cells using magpylib's cuboid fields as the kernel. That's a few hundred lines, and we can validate it against the same tests.

## 8. Open questions for Patrick

1. **Accuracy metric**: which quantities and tolerances define "accurate enough" (e.g. mean |B| within x%, inhomogeneity within y ppm, vector error within z%)? Until you set them, I'll use the measured numbers above as provisional regression thresholds.
2. **Package name**: `magnetostatic_design` (import) / `magnetostatic-design` (PyPI)? Or something shorter?
3. **License**: the repo has no LICENSE file, so legally others can't reuse the code. MIT or BSD-3 would match the ecosystem. Your choice.
4. **Block sizes in the B0 optimization**: keep continuous y-size as a design variable (as in MATLAB), or optimize over a discrete set of purchasable sizes from the start?
5. **Material response in the optimizer loop**: include it in every iteration (more accurate, slower), or optimize with the linear model and correct afterwards with a few outer iterations? I'd benchmark both in Phase 3 unless you have a preference from experience.
6. **`.biot` export and the Inventor formers**: still useful to you, or can `.biot` be dropped and the formers be documented-only?
