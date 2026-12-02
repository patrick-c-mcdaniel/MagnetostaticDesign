# Phase 3: Incremental plan with validation steps

*Drafted 2026-11-30 from `01_findings.md` and `02_requirements.md`. Status: draft for review.*

## 1. How each step works

- **One step = one branch = one reviewable change.** Branches are named `python/s<step>-<short-name>` (e.g. `python/s0.1-scaffold`) and are cut from `python/master`, or from the previous step's branch until Patrick has merged it.
- **Definition of done** for every step: the code has docstrings and type hints; new tests pass; the full fast suite passes; `ruff` is clean; the step's validation numbers are written into the PR description and, if anything is unresolved, into `docs/mismatches.md`.
- **Where it runs**: Claude develops and runs the tests in its cloud workspace, on a copy of the repo's reference data. Then, on Patrick's Windows machine, it writes the files, runs the tests in `.venv`, and commits locally. Patrick reviews and pushes.
- **Validation types**: *A* = analytic physics test, *R* = regression vs saved MATLAB/COMSOL outputs, *C* = cross-check between two Python methods, *E* = an example runs end to end.
- **Milestone summary notebook**: every milestone (M1 onward) ends with a Jupyter notebook in `examples/milestones/` that runs the milestone's tests, tabulates the results and validation numbers, and demonstrates each new capability with plots, so that Patrick can review what the milestone does. It is the milestone's last step, on its own branch.
- Sizes are rough: S ≈ one sitting, M ≈ a few sittings, L ≈ split further when we get there.

## 2. Milestones at a glance

| Milestone | Delivers | Steps |
|---|---|---|
| M0 Foundation | installable package, CI, reference-data loaders | S0.1–S0.2 |
| M1 Full-design field solve | magnet geometry, material-response field solve, metrics, plots, STL export: the first vertical slice | S1.1–S1.5 |
| M2 In-optimization multipole model | real SH, multipole field matrices, rotations, block library (replaces `BlockMultipoleComp`) | S2.1–S2.4 |
| M3 Continuous B0 design (Ch. 7) | parametrization, optimizer, rounding/post-processing, the helmet example | S3.1–S3.4 |
| M4 Discrete designs | GA framework, shim array example | S4.1–S4.2 |
| M5 Coils | stream-function BEM, Tikhonov, contours, winding STLs, gradient + RF examples, minimum wire spacing and smoothing | S5.1–S5.7 |
| M6 Release | docs, quick start, v0.1.0 (done) | S6.1 |

## 3. Steps

### M0 Foundation

**S0.1 Package scaffold** (S)
- `pyproject.toml` (`magnetostatic-design`, Python ≥ 3.13, BSD-3, dependencies: numpy, scipy, magpylib, magpylib-material-response pinned to a minor range, matplotlib, trimesh; extras `dev`, `viz`), `src/magnetostatic_design/__init__.py`, `tests/`, ruff + pytest config, GitHub Actions workflow (Windows + Linux, fast tests).
- README section "Install (Windows PowerShell / Linux)" with venv commands.
- Validation: *E* fresh `.venv` + `pip install -e ".[dev]"` + `pytest` passes on Patrick's machine. CI goes green once Patrick pushes the branch.

**S0.2 Reference data access** (S)
- `magnetostatic_design.io.reference`: loaders for `MagROI_*.mat`, `MagStruct_*.mat`, `Mout_*.mat`, `pf_1p05_*.mat`, the COMSOL text export, and a `reference_path()` helper that finds `matlab/` from the repo. Tests skip cleanly if `matlab/` is absent (e.g. pip-installed package).
- Validation: *R* shapes, dtypes and spot values match what Phase 1 inspected (e.g. 326 blocks, 43³ grid, 11,617 ROI voxels).

### M1 Full-design field solve (first vertical slice)

**S1.1 Geometry and conventions** (S)
- `Grid` / `ROI` (voxel masks, surface vs volume, F-order handling), `BlockSpec` dataclass (position, dims, Euler angles, material Br/χ), conversion to magpylib objects with the block rotation convention (`Rz(φ)Rx(θ)Rz(ψ)`, magnetized along local +z) documented.
- Validation: *A* rotation equals the explicit `Rot_eul` matrix in `gen_facver*.m` and the COMSOL `Br` direction; *R* dipole moments match the stored `Mm`.

**S1.2 Full-design solve with material response** (M)
- `fields.solve_design(spec, cells_per_block=1, ...)` wrapping magpylib-material-response behind our own interface (requirement N6), plus `fields.evaluate(source, points)`.
- Validation: *A* sphere with χ vs exact (≤ 1e-4); *C* single block: cell solver vs face-charge (≤ 1e-3); *R* **full design vs COMSOL ≤ 0.6% relative vector RMSE** (V3), as a marked "slow" test.

**S1.3 Investigate the COMSOL gap (time-boxed)** (S)
- Stage `Mag_ydims_Rounded_N026_*.mat`, rebuild the design with rounded sizes, and repeat S1.2's comparison. Produce spatial error maps, and test ROI-edge effects (eroded mask) on range/mean.
- Validation: numbers recorded. Update or close mismatches M1/M2. If rounded sizes reduce the error, tighten the V3 threshold accordingly.

**S1.4 Metrics and 2D visualization** (S)
- `metrics`: mean |B|, range/mean, std/mean (ppm), relative vector RMSE (D9). `viz`: slice mosaics with masks, side-by-side Python/COMSOL/error maps.
- Validation: *A* metrics on synthetic fields; *E* the plotting smoke test writes PNGs.

**S1.5 Block STL export and 3D view** (S)
- `export.blocks_to_stl(spec, kind={"blocks","plugs","coffers"}, tolerance=...)`, plus a 3D view of blocks colored by magnetization (pyvista/plotly, optional extra).
- Validation: *A* meshes are watertight, and volume = analytic block volume; *R* bounding box and total volume vs the saved `MagSTL_*_200625.stl`.

*Milestone M1 deliverable*: a short example notebook that loads the thesis design, computes its field with material response, compares it with COMSOL, plots the error maps, and exports STLs.

### M2 In-optimization multipole model

**S2.1 Real spherical harmonics and multipole field matrices** (M)
- Real SH (matching the thesis normalization) and field matrices from multipole moments (L = 1, 3, 5) to B at target points. They replace `proc_Dmatrix_L{1,3,5}`, built lazily or in chunks (no 1 GB files).
- Validation: *A* L = 1 equals the dipole formula; *A* finite-difference check that B = −μ0∇φ; *C* far-field agreement with magpylib cuboids.

**S2.2 Multipole rotations** (M)
- Rotation of real-SH multipole vectors for degree ℓ (Wigner-D or the thesis' J/X construction).
- Validation: *C* field of rotated multipoles = field of a rotated magpylib block, for random rotations, ℓ = 1..5.

**S2.3 Block library (replaces `BlockMultipoleComp` / COMSOL use (a))** (M)
- For a block family (here 1"×y×1", Mz, Br 1.42, μr 1.05), solve single blocks with self-demagnetization over a y grid, extract multipole coefficients up to L = 5, and store analytic terms + correction polynomials (as the MATLAB code does) or tabulated interpolants. Cached to disk.
- Validation: *R* correction coefficients vs `pf_1p05_*` (record the agreement; if it differs, it goes in mismatches); *C* the multipole field of one block vs the full solve of that block outside its bounding sphere.

**S2.4 Design forward model** (S)
- `model.MultipoleArrayModel(positions, library, roi)`: B(ROI) as a function of (y-size, θ, φ, ψ) for every block, vectorized.
- Validation: *R* forward model on the thesis design vs S1.2 full solve (report the difference: this is the "in-optimization vs final" gap the thesis accepted); *R* vs COMSOL.
- Result (M2): 0.26% vs the full solve, 0.32% vs COMSOL, 0.0095% between the Python and MATLAB libraries, 2.5e-6 from truncating at L = 5. One evaluation on the 1,753-point surface ROI takes 25 to 40 ms with precomputed field matrices.

*Milestone M2 deliverable*: `examples/milestones/M2_multipole_model.ipynb`, which runs the M2 tests, tabulates the validation numbers, and demonstrates the multipole model.

### M3 Continuous B0 design (Chapter 7 helmet)

**S3.1 Parametrization, symmetry, constraints** (S)
- Mirror-symmetry reduction (midline / positive / negative blocks, replacing `Mred2Mxyz`/`Mxyz2Mred`), bounds, cost (range/mean, plus smooth alternatives), the mean-field and magnetization constraints, and analytic or autograd-free gradients where practical.
- Validation: *R* reduce/expand round-trip vs the MATLAB index sets; *R* cost and constraints evaluated at the saved `Mout_Run2Example_test.mat` (recorded, compared with what MATLAB reports).

**S3.2 Optimizer** (M)
- scipy SLSQP (default) / `trust-constr`, progress callback, checkpointing (replaces `Mout_tmp_save.mat`), a "quick" mode on a decimated ROI.
- Validation: *R* starting from the saved solution, the optimizer doesn't degrade it; *E* starting from the Halbach initial guess, it reaches a cost within an agreed margin of the saved Run1/Run2 results with constraints satisfied.

**S3.3 Post-processing to a buildable design** (S)
- Rounding to a user-chosen set of block sizes (report the RMS size error; the thesis got 0.30 mm with 13 sizes), the ψ-angle assignment (load the saved manual ψ values), a block self-intersection check, and block spec export (JSON/CSV).
- Validation: *R* rounding the saved continuous design reproduces `MagStruct_OptExample_200625` sizes; *A* the intersection check on known overlapping/non-overlapping pairs.

**S3.4 Helmet magnet example** (S)
- `examples/magnet_array/`: script + notebook, setup → optimize → round → full solve with material response → metrics/plots → STL.
- Validation: *E* quick mode runs in minutes; full mode reproduces thesis-level homogeneity (differences go in mismatches).

**M3 results (2026-11-30).** The default optimizer is SLSQP (epigraph form, exact gradients), not `trust-constr`. Reproduced: the MATLAB cost and constraints at `Mout_Run2Example_test.mat` (0.7215 mT range, 70.124 mT mean on the surface ROI); rounding the saved design with 26 levels reproduces `Mag_ydims_Rounded_N026_*.mat` exactly (RMS 0.293 mm); the thesis design has 0 overlaps with its example ψ and 22 with ψ = 0. From the Halbach start, the full pipeline (full solves with material response on the 11,617-point volume ROI):

| Design | Mean (mT) | Range (mT) | Overlaps |
|---|---|---|---|
| Thesis, continuous (§7.3) | 69.9 | 0.76 | (22 with ψ = 0) |
| Thesis, discrete | 70.0 | 1.02 | |
| Python, continuous, no overlaps, 2 full-solve rounds | 69.98 | 0.075 | 0 (1 pair touching a 0.001 mm block) |
| Python, rounded to 13 sizes only | 70.16 | 1.18 | 18 |
| Python, rounded, directions re-optimized (`refine_rounded`) | 69.99 | 0.055 | 0 |

Two things beyond the thesis flow made the difference: mutual demagnetization in the loop (`optimize_with_full_solve`), and re-optimizing block directions at the rounded sizes. Quick mode (analytic library, every 4th surface point) runs in about 11 minutes (0.20 mT, 0 overlaps).

**S3.5 Magnet former** (S, added by Patrick 2026-11-30)
- `former.py`: the 3D-printable holder from thesis Section 3.6. Slots (block + fit tolerance), insertion volumes (slots swept along each block's insertion direction), holders (slots + wall), former = union(holders [+ base]) − union(insertion volumes [+ access holes]), with manifold3d booleans. Automatic insertion-face choice, conflict check and insertion order; optional bridges between neighboring holders for a one-piece print. Notebook `examples/magnet_array/02_magnet_former.ipynb`.
- Results: both designs give a single watertight former (bridges 40 mm). Insertion faces point outward (away from the nearest ROI voxel) unless that cuts more than 50 mm³ out of a neighbor's pocket (Patrick 2026-11-30: keep the inner surface clear for bosses, shims and RF coils). Thesis design: 26 inward blocks (hand-picked faces: 28), 18 blocked pairs, 1,574 mm³ (hand-picked: 24, 3,442 mm³). M3 design: 19 inward blocks, all near the opening (18 in the inner ring of 30 small blocks), down from 56; 36 blocked pairs, 2,912 mm³. An insertion order exists for both.

### M4 Discrete designs

**S4.1 Discrete-option framework and GA** (M)
- Precomputed per-option field matrices (and the Chapter 6 grid-shift trick), and a GA (scipy `differential_evolution` with `integrality`, or a small dedicated GA) behind the same optimizer interface as M3.
- Validation: *A* toy problems with known optimum; *C* GA vs exhaustive search on a tiny instance.

**S4.2 Shim array example** (M)
- `examples/shim_array/`: measured field `Bxyz_ROI_200110_v01.mat` as the target, three block options, GA, convert the middle option to an "empty block", and STL export.
- Validation: *R* homogeneity improvement comparable to `Bxyz_ShimExampleBest_200626.mat`.

**M4 results (2026-11-30).** The GA is a small dedicated one (`discrete.optimize_ga`, MATLAB `ga` defaults: population 150, 5% elites, crossover fraction 0.8, stall limit 100, 2,500 generations), not `differential_evolution`: a generation evaluates the whole population with one matrix product, so a run on the 890-position shim takes about 10 to 35 s on the development container and 30 s to about 3 minutes on Patrick's PC (32 to 187 s measured), depending on when the stall limit stops it. It matches exhaustive search on small instances (16 of 16 in the M4 notebook, with and without the mean constraint) and finds the known optimum of a 12-variable toy problem. `discrete.polish` (steepest descent over single-variable changes), `tie_variables` (symmetry) and `grid_shift_fields` (the Chapter 6 trick, exact to 2e-15 for a dipole) round it off.

The shim layout and point-dipole model (`shim.py`) reproduce `Bxyz_ShimExampleBest_200626.mat` to 1e-17 T: only the field was saved, but it is an exact integer design over the Python dipole matrix, recovered by bounded least squares (506 empty, 3 half, 381 full blocks). Over the 11,617-voxel volume ROI (`examples/shim_array/shim_design.py`, 5 GA runs per recipe):

| Design | Range (mT) | Mean (mT) |
|---|---|---|
| Measured, no shim | 3.030 | 71.56 |
| Thesis shim, saved (with 3 half blocks) | 0.800 | 72.96 |
| Thesis shim as built (half blocks removed) | 0.878 | 72.95 |
| Python, thesis recipe (3 options) | 0.725 | 72.86 |
| Python, thesis recipe, half blocks removed (then polished) | 1.106 (0.851) | 72.40 |
| Python, buildable recipe (2 options, self-demagnetization, population 300) | 0.692 | 72.74 |
| Same, full solve of the cuboids with material response, \|B\| | 0.703 | 72.74 |

The point-dipole model matches rigid cuboids to 0.09% of the shim field; with μr = 1.05 each 1/8" block keeps 97.1% of its moment (`shim.effective_remanence`), which the buildable recipe includes. The thesis's half-block trick doesn't carry over (mismatches M5). The example also exports a block spec, the blocks' STL and a one-piece shim tray (a former with a pocket at all 890 positions, all insertion faces outward, 3.6 L, bridges 40 mm). Not modeled, as in the thesis: the main magnet's field acting on the shims, and placement and Br tolerances.

### M5 Coils

**S5.1 Mesh and stream-function basis** (M)
- OBJ/STL mesh I/O, boundary detection and node reduction (replacing `NodeSorting2`/`Reduce*Matrix`), and piecewise-linear stream-function basis functions.
- Validation: *A* basis properties (divergence-free surface current, current conservation on boundaries); *R* boundary/node counts on the saved Gx mesh.

**S5.2 Field (C) and resistance (R) matrices, Tikhonov solve** (M)
- The C matrix (Biot-Savart of the surface currents) and the R matrix (optional L), with standard and generalized Tikhonov via SVD or least squares.
- Validation: *A* the field of a known current pattern (e.g. a uniform stream-function step gives a loop current) vs the analytic loop field; *R* designing Gx with the saved setup reproduces the saved stream function `Gx_coil_red_Example_200626.mat` (correlation and RMSE recorded).

**S5.3 Isocontours and wire paths** (M)
- Upsampling, contour extraction on the mesh, and decimation/smoothing (replacing `genisocont_*`, `decimate_cont`).
- Validation: *R* contour count and lengths vs `cont_Gx_all_Example_200626.mat`; *C* the Biot-Savart field of the wire paths vs the stream-function field.

**S5.4 Winding solids and STL** (L)
- Offset contours along surface normals, build 2D and 3D winding solids, and export combined and per-winding STLs.
- Validation: *A* watertight meshes; *R* Hausdorff distance to the saved `Gx_*_3d.stl` / per-winding STLs.

**S5.5 Gradient coil examples (Gx, Gy, Gz)** (S)
- One parameterized script/notebook (not three copies).
- Validation: *E* all three run; *R* gradient efficiency and linearity vs MATLAB outputs.

**S5.6 RF coil example** (M)
- Imported helmet mesh + analytic mesh merge, generalized Tikhonov, and contours/STL.
- Validation: *R* vs `coil_red_RFLR_Example_200626.mat` and the saved RF STLs.

**S5.7 Minimum wire spacing and smoothed wires** (M; added after the M5 review)
- A hard minimum spacing between neighbouring wires in the solve (a cap on |J| per face), across folds of the surface too, and kept between wires of the same level near saddles; smoothing of the jagged contours, kept on the surface and never closer than the spacing.
- Validation: *A* the cap holds on small problems, fold factors on a right angle, smoothing keeps a circle's radius and a loop's field; *C* the spacing measured on the wires in 3D, and the field of smoothed vs unsmoothed wires over the ROI volume.

**M5 results (2026-12-01).** The coil code is in `magnetostatic_design.coils` (`mesh`, `stream`, `contours`, `windings`); there is no inductance matrix yet (optional in S5.2). Validation, all in `tests/test_coils.py` (24 tests, 6 slow):

- *R* `helmet_coil_mesh` reproduces the saved Gx, Gy and Gz meshes vertex for vertex, with the same faces. The RF mesh, moved onto the CAD helmet with `project_radially` (as `genMesh_import_RF`), reproduces `mesh_interp_200119_v01.obj` (3,233 vertices, same faces, within the OBJ's 6 decimals).
- *R* The Gx, Gy and Gz solves reproduce the saved stream functions (`G*_coil_red_Example_200626.mat`) to a relative RMS difference of about 1e-4. The key was the toolbox's orientation rule: every triangle faces away from the coil center, face by face (`CoilMesh.facing_away_from`); the saved meshes are inconsistently wound.
- *R* The wires lie within 0.12 to 0.16 mm (median; 95th percentile 0.55 to 1.2 mm) of MATLAB's final wire files (`BSfiles/*.biot`, read with `read_biot`), and give the same isocenter efficiency to 0.2%.
- *R* The RF solve (targets identical to the saved `rk`, `Btarg`) agrees with `coil_red_RFLR_Example_200626.mat` to 3.4% (correlation 0.9995); the field homogeneity differs by 0.3 percentage points (mismatches M7).
- *A* Flat annulus: sheet field vs the closed form to 2.4e-4, resistance to 0.02%, contours are circles, winding solids watertight with the exact volume. *C* 20 wires vs the sheet: 2e-4 with centered levels, 4.8% with MATLAB's levels (they leave out the outer half steps).
- *A* All 64 + 64 + 96 gradient windings and 20 RF windings are watertight, and `write_windings` runs without the optional `rtree` package.

Gradient coils (`examples/coils/gradient_coils.py`, about 2 to 4 minutes for all three), two layers as built:

| Coil | Efficiency (mT/m/A) | MATLAB wires | Thesis | Wire length (m) | Thesis | Max / rms linearity error |
|---|---|---|---|---|---|---|
| Gx | 0.584 | 0.585 | 0.488 | 82.8 | 84.7 | 11.6% / 2.3% |
| Gy | 0.947 | 0.948 | 0.946 | 84.5 | 84.6 | 5.0% / 1.3% |
| Gz | 1.075 | 1.077 | 1.081 | 94.5 | 91.1 | 3.9% / 1.0% |

The thesis Gx efficiency doesn't match MATLAB's own saved Gx design (mismatches M6). The two-layer AWG18 resistance estimate for Gx, 1.73 Ω, is close to the measured 1.69 Ω.

RF coil (`examples/coils/rf_coil.py`, about 1 to 2 minutes): on the CAD helmet, B_y = 1 in the head region and 0 toward the neck, standard Tikhonov with λ = 6e-6 (the MATLAB setup uses standard, not generalized, Tikhonov). Over the uniform region, |B_xy| per ampere:

| Wires | Mean (µT/A) | Std | Null region |B_xy| |
|---|---|---|---|
| Python, 16 levels, automatic (20 wires, 10.6 m) | 41.2 | 13.9% | 39.7% |
| MATLAB, final hand-picked (14 wires, 10.3 m) | 48.0 | 13.7% | 39.1% |
| Thesis Section 7.6.1 | 49.4 | 14.9% | 17% |

The efficiency difference comes from the wire set (MATLAB's levels and hand-picked contours), not the stream function. The thesis's null-region figure must have been computed differently (mismatches M7). `--ideal` designs on the plain cylinder and hemisphere instead.

**S5.7 results (2026-12-01).** `StreamFunctionDesign.solve_min_spacing` caps |J| at `step / d_min` per face (a second-order-cone constraint, solved by ADMM with a cached Cholesky factor, `capped_least_squares`; two warm-started passes because the step depends on ψ), tightened by sin(α/2) near folds (`fold_factors`, the 90° Gx cylinder/annulus edge); `best_level_offset` shifts all levels by a fraction of a step to keep same-level wires apart near saddles; `smooth_wires` filters each wire along its length (Gaussian, 5 mm, as 2G − G²), limits each point's shift to half its room above `d_min`, resamples adaptively and projects onto the mesh. Spacing is measured on the wires in 3D (`min_wire_spacing`). Tests: `tests/test_spacing.py` (12). `gradient_coils.py --compare-spacing` (about 10 minutes), one layer, smoothed wires:

| Coil | Spacing limit | Min spacing, contours / smoothed (mm) | Fit error | Efficiency (mT/m/A) | Max / rms linearity error | Wire length (m) |
|---|---|---|---|---|---|---|
| Gx | none | 0.48 / 0.47 | 0.135 | 0.292 | 12.1% / 2.4% | 41.0 |
| Gx | 3 mm | 3.15 / 3.11 | 0.141 | 0.285 | 12.4% / 2.4% | 39.0 |
| Gx | 1.5 mm | 1.61 / 1.56 | 0.137 | 0.287 | 11.8% / 2.3% | 40.0 |
| Gy | none | 1.45 / 1.45 | 0.080 | 0.474 | 5.0% / 1.3% | 42.2 |
| Gy | 3 mm | 3.13 / 3.10 | 0.080 | 0.472 | 5.5% / 1.4% | 42.2 |
| Gy | 1.5 mm | 1.62 / 1.58 | 0.080 | 0.474 | 5.5% / 1.4% | 42.3 |
| Gz | none | 0.98 / 0.97 | 0.062 | 0.533 | 4.0% / 1.0% | 47.1 |
| Gz | 3 mm | 3.08 / 3.05 | 0.065 | 0.514 | 3.8% / 1.0% | 45.6 |
| Gz | 1.5 mm | 1.61 / 1.57 | 0.063 | 0.534 | 4.0% / 1.0% | 47.0 |

The contours are asked for 0.1 mm more than the limit, which leaves smoothing room where the wires are closest. Smoothing changes B_z over the ROI volume by at most 0.05% of the largest |B_z| (0.01% rms) and the efficiency by under 0.1%. The RF wires (`rf_coil.py --smooth`) keep their homogeneity to 0.02 percentage points.

Not ported: the inductance matrix, and the manual RF contour editing in `proc_RF_*` (smoothing in a spherical frame, 14 of 22 contours picked by hand, mirroring, bending the contours under the nose onto a nose STL).

### M6 Release

**S6.1 Documentation and v0.1.0** (S)
- README quick start, an examples index, API docs (e.g. mkdocs + mkdocstrings), mismatch summary, changelog, version tag (Patrick tags and pushes).

**M6 results (2026-12-01).** Version 0.1.0. `README.md` with a quick start; `docs/quickstart.md` (a Halbach ring, a gradient coil with and without a 3 mm wire spacing, the thesis magnet), whose code `tests/test_docs.py` runs; a MkDocs site (`mkdocs.yml`, theme Material, API reference from the docstrings with mkdocstrings; `pip install -e ".[docs]"`, `mkdocs serve`) that builds with `--strict`; `docs/examples.md`; `CHANGELOG.md`; a summary table at the top of `docs/mismatches.md`. Packaging: the sdist holds only the package, the tests and the top-level files (the MATLAB data and the thesis PDF stay out); from the sdist, with the wheel installed and no reference data, the tests pass or skip (one test that loaded the ROI without the `ref_root` fixture was fixed). CI gains a documentation job and a package job (build, install the wheel, run the sdist's tests), and two older notebooks were fixed for `ruff check .`. `capped_least_squares` now returns at once when the cap isn't active (it used to run to `max_iter`). Summary notebook: `examples/milestones/M6_release.ipynb`.

## 4. Risks and how the plan handles them

| Risk | Mitigation |
|---|---|
| magpylib-material-response API changes (alpha) | single wrapper module (S1.2), pinned version range, our own analytic tests |
| COMSOL/thesis discrepancies that can't be explained | time-boxed (S1.3), logged in `docs/mismatches.md`, then keep going |
| The scipy optimizer behaves differently from `fmincon` | validate on outcome metrics (V4), keep the saved MATLAB solutions as warm starts |
| Coil geometry code (S5.4) balloons | it's split further when we get there; 2D STL first, 3D second |
| Large dense matrices | built lazily or chunked; float64 by default, float32 optional |

## 5. What Patrick needs to do along the way

- Review and merge each step's branch (or tell Claude to stack on top of an unmerged branch).
- Push when ready; Claude never pushes.
- Answer physics or intent questions when they come up. Historical ones are optional (see the mismatch policy).
