# Changelog

All notable changes to `magnetostatic-design`. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/) (before 1.0, minor versions may change the API).

## [0.1.0] - 2026-12-01

First release: a Python rewrite of the MATLAB toolbox in `matlab/` that covers every
design capability used in the thesis, without MATLAB, COMSOL or paid solvers. Each
milestone below was validated against the saved MATLAB and COMSOL results (details
and numbers in `docs/03_plan.md`; open discrepancies in `docs/mismatches.md`).

### Added

- **Foundation (M0).** Package scaffold (Python ≥ 3.13, BSD 3-Clause), CI on Linux and
  Windows, loaders for the MATLAB reference data (`io.reference`).
- **Magnet fields (M1).** `geometry.BlockArray` and `ROI` with the MATLAB/COMSOL block
  rotation convention; `fields.compute_field` with the magnets' material response
  (self- and mutual demagnetization, through magpylib-material-response), which
  reproduces the saved COMSOL field map of the thesis helmet magnet to 0.074% relative
  vector RMSE; `metrics`; `viz` slice mosaics and 3D views; block STL export (`export`).
- **Multipole model (M2).** Real spherical harmonics, multipole fields and rotations
  (`multipole`); a single-block multipole library with self-demagnetization
  (`library`) that reproduces the MATLAB correction coefficients; the in-optimization
  forward model (`model`), 0.26% from the full solve.
- **Continuous B0 design (M3).** Symmetry-reduced dipole-moment design variables,
  range-of-|B| cost with a mean-field constraint, smooth no-overlap constraints, SLSQP
  with exact gradients (`design`); rounding to stock sizes, ψ assignment, overlap
  checks, block specs (`buildable`); the 3D-printable magnet former (`former`); the
  helmet magnet example from scratch.
- **Discrete designs (M4).** A vectorized genetic algorithm with MATLAB `ga` defaults
  (`discrete`) and passive shim arrays of point-dipole magnets (`shim`), with the helmet
  shim example and a 3D-printable shim tray.
- **Coils (M5).** Stream-function coil design on triangle meshes (`coils`): coil
  surfaces including the helmet formers and projection onto a CAD surface, field and
  resistance matrices, Tikhonov solves, contour wire paths, Biot-Savart checks, winding
  ribbons and solids for STL. Reproduces the saved MATLAB Gx, Gy, Gz stream functions to
  about 1e-4 and their wires to about 0.15 mm; the RF coil example on the CAD helmet.
- **Wire spacing and smoothing (S5.7).** A hard minimum spacing between wires in the
  coil solve (`StreamFunctionDesign.solve_min_spacing`, also across folds and near
  saddles of the stream function), wire spacing measured in 3D, and smoothing of the
  wire paths that keeps them on the surface and apart (`smooth_wires`); flat coil maps
  (`viz.plot_coil_flat`).
- **Release (M6).** Documentation site (MkDocs, API reference from the docstrings),
  quick start, changelog, and a summary notebook.

[0.1.0]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/releases/tag/v0.1.0
