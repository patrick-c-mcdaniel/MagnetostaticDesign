# CLAUDE.md

Standing instructions for Claude (and other contributors) working in this repository.

## What this repo is

MagnetostaticDesign: target-field design of permanent-magnet arrays, passive shims, and gradient/RF coils for a portable head-optimized MRI, from Patrick McDaniel's PhD thesis ("Computational design and fabrication of portable MRI systems", MIT EECS, 2020; PDF in `docs/`). The original MATLAB code lives in `matlab/`. The Python rewrite (`magnetostatic-design`) reached v0.1.0 with milestone M6.

## Layout

- `matlab/`: original MATLAB code and data. This is the read-only reference spec.
- `docs/`: thesis PDF, per-phase docs (`01_findings.md`, `02_requirements.md`, `03_plan.md`; read these first), and the user documentation built by MkDocs (`mkdocs.yml`: `index.md`, `quickstart.md`, `examples.md`, `api/`). `mkdocs build --strict` must pass; the quick-start code is run by `tests/test_docs.py`. Keep `CHANGELOG.md` up to date.
- `src/magnetostatic_design/`: the pip-installable package `magnetostatic-design` (BSD 3-Clause).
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
- **Every milestone ends with a summary notebook.** `examples/milestones/M<n>_<name>.ipynb` runs that milestone's tests and shows the results (a pass/fail table plus the key validation numbers), then demonstrates each new capability with plots. It runs end to end from a fresh `.venv` with `pip install -e ".[dev,notebook]"`, and is committed without outputs. This is part of the milestone's definition of done.
- Record decisions in `docs/` (see `docs/README.md`).

## Environment

- Python >= 3.13, local virtual environment at `.venv/` in the repo root (not committed). The package installs with `pip install -e ".[dev]"`.

## Known conventions (from Phases 1 and 2)

- In the MATLAB data, field vectors are interleaved `[Bx1, By1, Bz1, Bx2, ...]`, and 3D grids are column-major (MATLAB/Fortran order). Use `order="F"` when reshaping.
- Magnet blocks in `MagStruct_*.mat`: local dimensions `(xsz, ysz, zsz)`, magnetized along local +z, rotation `R = Rz(phi) @ Rx(theta) @ Rz(psi)` (scipy `from_euler("ZXZ", [phi_adj, tht_adj, psi_adj], degrees=True)`), as in the MATLAB COMSOL builder and STL writer. Implemented in `magnetostatic_design.geometry.BlockArray`. With material response it reproduces the saved COMSOL field to 0.07%.
- Multipoles (`multipole.py`): real spherical harmonics without the Condon-Shortley phase, ordered m = -l..l; moments `q_lm = sqrt(4π/(2l+1)) ∫ ρ r^l Y_lm` with ρ = -div M (so degree 1 is (m_y, m_z, m_x)). Rotations: `D(Rz(φ)Ry(θ)Rz(ψ)) = X(φ) J X(θ) J X(ψ)`, identical to `Bcomp135_Mred.m`.
- Optimizer angles vs block-spec angles (`Mred2BSfile.m`): `phi_adj = φ + 90°`, `tht_adj = θ`, `psi_adj = ψ − 90°`. The optimizer used ψ = 0 (`psi_adj = −90°`). The example block spec loads nonzero ψ from `Mag_psi_adj_ExampleNonzero_200625.mat`, which degrades the homogeneity from 0.74 to 1.29 mT (see `docs/mismatches.md`, M1).
- Units are SI throughout (m, T, A/m, A·m²).
- Design variables (`design.py`): dipole moments reduced by the y → −y mirror symmetry, in MATLAB `Mred` order (mid blocks (m_x, m_z), then one (m_x, m_y, m_z) per pos/neg pair). Block y size = |m| / (Br/μ0 · x_size · z_size); max moment (Br/μ0)·1"³, half for the last 30 (rim) blocks. Cost = range of |B| on the ROI surface points (y ≥ 0 half), constraint mean |B| ≥ 70 mT.
- The optimizer defaults to SLSQP on the epigraph form with exact gradients (`trust-constr` is available but not the tested path). The no-overlap constraint uses a smooth *lower bound* on the separating-axis gap (`overlap_gaps`, softness 1e-4 in `optimize`); sharper bounds make SLSQP stall at infeasible points. Shrinking blocks can't fix overlaps in the helmet: rim neighbors are exactly 1" apart, so only orientation (ψ, or θ/φ via the optimizer) separates them.
- A block on the mirror plane keeps its symmetry only with ψ ∈ {0, 90°} (optimizer convention); pos/neg partners take opposite ψ (`assign_psi(..., partners=...)`).
- Former (`former.py`): booleans go through manifold3d (meshes are converted to float32 on the way in, so volume checks need ~1 mm³ slack). Insertion conflicts don't count the overlap of two slots themselves (blocks closer than 2 × tolerance share a pocket). Opening faces use the MATLAB numbering 1 = +z, 2 = +x, 3 = −z, 4 = −x, 5 = −y, 6 = +y.
- Discrete designs (`discrete.py`): `DiscreteProblem.fields` is (n_vars, n_options, n_points), a scalar field per point (the component along the field being designed); the GA uses MATLAB `ga` defaults and feasibility rules for the mean constraint. Results vary run to run: keep the best of several runs, as the thesis did.
- Shims (`shim.py`): the helmet layout has 890 positions in `ShimPerm_ptsROI_200110_v01.m` order (cylinder first, x fastest; then sphere rings). The MATLAB option step `M_N45_2x` is the moment of a 1/4" x 1/8" x 1/8" N45 block, so option 2 is the full 1/4" x 1/4" x 1/8" block (1/8" along the magnetization). The shim scripts use the ROI surface mask mirrored to both sides of y = 0 and treat the measured field as pure Bz.
- Coils (`coils/`): ψ is linear on each triangle; on a face (i, j, k) the sheet current is `J = Σ ψ_i (r_k − r_j) / (2A)`. `StreamFunctionDesign` orients every face away from `center` (default origin), face by face, as the CoilDesign toolbox's `basisFunction4` does: the MATLAB meshes are inconsistently wound, and this rule is what reproduces their results. ψ = 0 on the longest boundary loop; each other loop gets one free value (`Reduction`). Field matrix with the 3-point Gauss rule (as `Cn7`), standard Tikhonov by SVD with filter s/(s² + λ²). Gradient targets are the boundary voxels of the ROI swept along +x (by 3 and 6 voxels for Gx, 2 and 4 for Gy/Gz), in column-major order. Contour levels default to MATLAB's (`linspace(min, max, n + 2)[1:-1]`, each wire carrying the step); `mode="centered"` keeps the full current. Contours run in the direction of the current (the MATLAB `.biot` wire files run the other way). The RF former is the hemisphere-capped cylinder moved onto the CAD helmet with `project_radially` (radius interpolated over the map (θ cos φ, θ sin φ), θ from -x, φ = atan2(y, z), as `scatteredInterpolant` in `genMesh_import_RF`). Winding spacing (S5.7): neighbouring wires are `step / |J|` apart; `solve_min_spacing` caps |J| per face (second-order cone, ADMM in `capped_least_squares`), tightened by sin(α/2) near folds (`fold_factors`); same-level wires near saddles of ψ are kept apart by shifting all levels (`best_level_offset`); always measure the result in 3D with `min_wire_spacing`. `smooth_wires` filters along each wire (Gaussian as 2G − G², no shrinking), limits each point's shift to half its room above `min_spacing`, resamples adaptively and projects back onto the mesh; check smoothed wires by their field. `viz.plot_coil_flat` maps a helmet coil around −x with the radius as distance along the surface. `StreamFunctionDesign` reorients faces, so contour with `d.mesh`, not the mesh you passed in.

