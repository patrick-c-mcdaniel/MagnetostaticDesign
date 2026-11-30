# CLAUDE.md

Standing instructions for Claude (and other contributors) working in this repository.

## What this repo is

MagnetostaticDesign: target-field design of permanent-magnet arrays, passive shims, and gradient/RF coils for a portable head-optimized MRI, from Patrick McDaniel's PhD thesis ("Computational design and fabrication of portable MRI systems", MIT EECS, 2020; PDF in `docs/`). The original MATLAB code lives in `matlab/`. A clean Python rewrite is in progress.

## Layout

- `matlab/`: original MATLAB code and data. This is the read-only reference spec.
- `docs/`: thesis PDF and per-phase docs (`01_findings.md`, `02_requirements.md`, ...). Read these first.
- `src/magnetostatic_design/`: the pip-installable package `magnetostatic-design` (BSD 3-Clause; to be created).
- `tests/`: pytest suite.
- `examples/`: scripts and notebooks that apply the package to the thesis designs.
- `outputs/`: generated files (git-ignored).

## Ground rules

- **`matlab/` is the read-only reference spec.** Never modify, move, or delete anything under `matlab/`.
- **Rewrite, don't port.** Keep the MATLAB physics and outputs, but write idiomatic, documented Python. Collapse copy-paste variants into parameterized functions.
- **No paid external solvers.** No MATLAB or COMSOL. Use magpylib plus magpylib-material-response for magnet fields, with the material response (demagnetization) included, and numpy/scipy for everything else.
- **Every change is validated.** Each step adds pytest tests: analytic physics checks and/or regression checks against saved MATLAB/COMSOL outputs in `matlab/` (loaded with `scipy.io.loadmat`), with explicit tolerances.
- **Small steps.** One plan step per branch and per commit/PR. Branch from `python/master`.
- **Do not push to the remote.** Patrick pushes.
- **Accuracy metric**: relative vector RMSE over ROI voxels, `sqrt(sum|B_py - B_ref|^2 / sum|B_ref|^2)`, target ≤ 0.6% vs the saved COMSOL field map.
- **Material response**: precompute single-block fields (with self-demagnetization) as multipole coefficients for the optimizer; solve the full design with self- and mutual demagnetization only after optimization (see `docs/02_requirements.md`, D13).
- **Unresolved discrepancies** (Python vs COMSOL vs thesis) go in `docs/mismatches.md`, then work continues. Don't stall on historical questions.
- Record decisions in `docs/` (see `docs/README.md`).

## Environment

- Python >= 3.13, local virtual environment at `.venv/` in the repo root (not committed). The package installs with `pip install -e ".[dev]"`.

## Known conventions (from Phases 1 and 2)

- In the MATLAB data, field vectors are interleaved `[Bx1, By1, Bz1, Bx2, ...]`, and 3D grids are column-major (MATLAB/Fortran order). Use `order="F"` when reshaping.
- Magnet blocks in `MagStruct_*.mat`: local dimensions `(xsz, ysz, zsz)`, magnetized along local +z, rotation `R = Rz(phi) @ Rx(theta) @ Rz(psi)` (scipy `from_euler("ZXZ", [phi_adj, tht_adj, psi_adj], degrees=True)`), as in the MATLAB COMSOL builder and STL writer. Implemented in `magnetostatic_design.geometry.BlockArray`. With material response it reproduces the saved COMSOL field to 0.07%.
- Units are SI throughout (m, T, A/m, A·m²).
