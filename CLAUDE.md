# CLAUDE.md

Standing instructions for Claude (and other contributors) working in this repository.

## What this repo is

MagnetostaticDesign: target-field design of permanent-magnet arrays, passive shims, and gradient/RF coils for a portable head-optimized MRI, from Patrick McDaniel's PhD thesis ("Computational design and fabrication of portable MRI systems", MIT EECS, 2020). The original MATLAB code lives in `matlab/`. A clean Python rewrite is in progress.

## Ground rules

- **`matlab/` is the read-only reference spec.** Never modify, move, or delete anything under `matlab/`.
- **Rewrite, don't port.** Keep the MATLAB physics and outputs, but write idiomatic, documented Python. Collapse copy-paste variants into parameterized functions.
- **No paid external solvers.** No MATLAB or COMSOL. Use magpylib (or similar) for magnet fields, and numpy/scipy for everything else.
- **Every change is validated.** Each step adds pytest tests: analytic physics checks and/or regression checks against saved MATLAB outputs in `matlab/` (loaded with `scipy.io.loadmat`), with explicit tolerances.
- **Small steps.** One plan step per branch and per commit/PR. Branch from `python/master`.
- **Do not push to the remote.** Patrick pushes.
- Record decisions in `docs/` (one document per phase; see `docs/README.md`).

## Environment

- Python >= 3.13, local virtual environment at `.venv/` in the repo root (not committed).
- Setup instructions will live in the Python README once the package exists.

## Known conventions (from Phase 1)

- In the MATLAB data, field vectors are interleaved `[Bx1, By1, Bz1, Bx2, ...]`, and 3D grids are column-major (MATLAB/Fortran order). Use `order="F"` when reshaping.
- The stored magnet angles (`tht_adj`, `phi_adj` in `MagStruct_*.mat`) are not the textbook spherical convention. A point-dipole check matched COMSOL only with direction `[sin φ sin θ, −cos φ sin θ, cos θ]`. Verify any convention against saved outputs before relying on it.
- Units are SI throughout (m, T, A/m, A·m²).
