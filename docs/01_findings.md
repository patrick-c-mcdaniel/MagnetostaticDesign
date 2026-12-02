# Phase 1: What the existing MATLAB repository does

*MagnetostaticDesign, reviewed read-only on 2026-11-29. Decisions from Patrick's review are recorded in §10.*

## 1. Summary

The repository is a **target-field design toolkit for a portable, head-optimized low-field MRI scanner** (thesis Ch. 7). It designs four hardware components, each as a pipeline of numbered scripts:

| Example | What it designs | Core method | Optimizer |
|---|---|---|---|
| `HeadOptimizedMagnetArray` | B0 permanent-magnet array (326 NdFeB cuboids, ~70 mT) | Dipole + L=3,5 multipole forward model on a 43³ grid; symmetry reduction (326 blocks → 499 parameters) | `fmincon` (interior-point), with a min-mean-field and max-magnetization constraint |
| `HeadOptimizedShimArray` | Passive shim magnets that correct a *measured* field map | Dipole matrix, discrete block sizes {0,1,2} | `ga` (genetic algorithm) |
| `HeadOptimizedGradient` | Gx, Gy, Gz gradient coils on a helmet-like surface | BEM stream-function method (via Gael Bringout's CoilDesign toolbox) | Tikhonov regularized least squares (`csvd`/`tikhonov` from *regu*) |
| `HeadOptimizedRFCoil` | RF (B1) coil on an imported helmet mesh | Same stream-function method | Generalized Tikhonov (`cgsvd`) |
| `BlockMultipoleComp` | Calibration: fits correction coefficients for finite-size cuboid multipoles vs block size | COMSOL sweep of single blocks | Polynomial fit (results saved as `pf_1p05_*.mat`) |

Every pipeline ends with **exports**: STL solids (magnet blocks, tolerance "plugs", "coffers"; 2D and 3D coil windings, one STL per winding), `.biot` files for the commercial *Biot-Savart* simulator, `.obj` meshes, and (for the magnet) a full COMSOL model built through LiveLink.

**Bottom line: the ask is reasonable.** The core physics is closed-form linear algebra that maps directly to numpy/scipy. COMSOL is only used for (a) final validation and (b) the one-off calibration in `BlockMultipoleComp`, and both can be replaced (see §5). The hard parts are the coil pipeline (BEM matrices, isocontour extraction, turning contours into 3D wire solids) and the fact that the gradient/RF code leans on a third-party toolbox that isn't in the repo.

## 2. Repository layout

```
README.md                      top-level overview
python/README_python.md        placeholder ("work in progress")
matlab/
  README_matlab.md             dependency list + quick start
  ThesisCodeNotes_200622_v01.pptx   23-slide walkthrough of the pipelines (the best existing doc)
  datafiles/                   ROI brain mask (396×396×316), measured field map, misc. (.mat)
  ExampleScripts/              the 5 pipelines above, with pre-generated intermediate/final outputs
  Libraries/
    HelmetMag_func/   (98 .m)  magnet forward models, cost/constraint functions, D-matrix builders,
                               spherical-harmonic rotations, Biot-Savart/STL/COMSOL export
      ComsolFunc/              COMSOL LiveLink model-building helpers
    CoilDesign_self/  (13 .m)  local modifications of Bringout's toolbox (Cn7 field matrices, node sorting)
    streamproc/       (9 .m)   stream-function upsampling, isocontours, decimation, .biot writer
    mesh/             (7 .m)   cylinder meshes, OBJ writer, mesh cleanup
    visualization/    (12 .m)  slice mosaics, colormaps, point plots
    miscfunc/         (7 .m)   3D polynomial fit/eval, rounding to a discrete set
    FieldMapping/, genrecon/, pulse/   field-mapping plots, signal/recon sim, WURST pulses (not part of the design pipelines)
  InventorFiles/               Autodesk Inventor parts (.ipt/.iam) + dimension spreadsheets for the mechanical formers
```

Totals: 195 `.m` files, 42 `.mat`, 188 `.stl` (180 are per-winding gradient STLs), 7 `.biot`, 8 `.ipt`.

Git: the checked-out local branch is `python/master`; the remote (`patrick-c-mcdaniel/MagnetostaticDesign` on GitHub) has only `master`.

## 3. How each pipeline works

**Magnet array** (`optsetup` → `optrun_*_run1/2` → `gen_block_model` → `gen_STL_Blocks` → `Comsol_buildmodel` → `Comsol_datproc`)
1. `proc_ROImask_*` turns a brain mask into the target region of interest (ROI) on a 43³ grid (7 mm spacing), defines the 326 magnet positions and a Halbach-style starting guess, and builds left/right symmetry index sets.
2. `proc_Dmatrix_L{1,3,5}` build dense field matrices mapping dipole (L=1) and L=3, L=5 multipole moments to B at ROI points (surface for the optimizer, volume for plots). These are **not saved in the repo** (~1 GB) and must be regenerated.
3. `Bcomp135_Mred` converts the optimization vector (block y-size + two Euler angles per block) into rotated multipole moments using spherical-harmonic rotation matrices (`Xsh3/5`, `J3/J5`) plus the COMSOL-fitted correction polynomials, then B = D·m.
4. `fmincon` minimizes `(max|B| − min|B|)/mean|B|` subject to mean|B| ≥ 70 mT and per-block moment bounds.
5. Post-processing produces the block spec, STL solids, a `.biot` file and a COMSOL model for validation.

**Shim array**: dipole matrix only, discrete sizes, `ga` minimizes the inhomogeneity of (measured field + shim field). Exports STL + `.biot`.

**Gradient / RF coils**: mesh (`.obj`) → Bringout-style BEM matrices (resistance `Rmn9`, field `Cn7_par`, optional inductance/Laplacian) → boundary-node reduction → Tikhonov solve for the stream function → upsample → isocontours (`genisocont_sphcord`, via a projection to a flat parameter space) → decimate/smooth → offset along surface normals → 2D/3D winding STLs + `.biot` wire file.

## 4. Dependencies

| Dependency | Where used | Cost | Python replacement |
|---|---|---|---|
| MATLAB core | everything | paid | numpy |
| Optimization Toolbox (`fmincon`, `optimoptions`) | magnet array | paid | `scipy.optimize.minimize` (`trust-constr` or SLSQP); optionally provide analytic gradients, since B is linear in moments |
| Global Optimization Toolbox (`ga`) | shim array | paid | `scipy.optimize.differential_evolution` with `integrality`, or a small custom GA; a mixed-integer QP via cvxpy is also worth testing |
| Image Processing Toolbox (`imerode`) | ROI/target masks | paid | `scipy.ndimage.binary_erosion` |
| **COMSOL + AC/DC module + LiveLink** | final magnet validation; `BlockMultipoleComp` calibration | expensive | Analytic cuboid fields (e.g. magpylib), which are exact for μr = 1; see §5 |
| Gael Bringout CoilDesign (`importMeshWavefront`, `processMesh`, `basisFunction4`, `Rmn9`, `Lmn10`, `Laplacian3`, `ReduceSquareMatrix4`, `displayStreamFunction`) | gradient, RF | free, GitHub | Reimplement the stream-function BEM in numpy. Check that toolbox's license before translating its code line by line. |
| regu (Hansen): `csvd`, `tikhonov`, `cgsvd` | gradient, RF | free | `numpy.linalg.svd` / `scipy.linalg.lstsq` on the stacked regularized system (a few lines) |
| YALMIP (`solvesdp`) | QP option for coils (not the default path) | free | cvxpy |
| SphericalHarmonics, harmonicY | SH evaluation | free | `scipy.special.sph_harm_y` + explicit real-SH formulas |
| `stlwrite` / `stlread` | all STL export/import | free | trimesh or numpy-stl |
| Biot-Savart (Ripplon) | `.biot` export target only | commercial | keep a text writer for compatibility. It isn't required, because Python can compute the same fields. |
| Autodesk Inventor | `.ipt` mechanical formers | commercial | not portable (proprietary binary). The STLs are meant for boolean ops against these in CAD; document this, or rebuild simple formers parametrically later (e.g. CadQuery) |

All 42 `.mat` files are MATLAB v5 format and **load in scipy without issue** (checked).

## 5. Can COMSOL be removed?

Yes, for this toolkit's purposes. I ran a quick check in plain numpy: summing point-dipole fields from the saved final block spec (`MagStruct_OptExample_200625.mat`) and comparing against the saved COMSOL FEM field (`Dat_example_..._vol7m.txt`) over the 11,617-voxel ROI:

- COMSOL: mean |B| = 69.9 mT. Numpy dipole model: 71.0 mT.
- Vector field relative error: **1.6%**, using only the L=1 term.

So the forward model alone gets within a couple of percent of the FEM result. The L=3/5 terms, block μr = 1.05 and the corner rounding account for the rest. An exact analytic cuboid field (magpylib) would likely close most of the gap and could make the COMSOL-fitted correction coefficients unnecessary. That's a design decision for Phase 2.

One useful lesson from this check: my first attempt was off by 2× because the stored angle convention is rotated 90° in φ relative to the textbook spherical convention. Conventions like this are only recoverable by validating against saved outputs, which is why each step of the port needs a numeric check.

## 6. Validation assets already in the repo (no MATLAB needed)

| Pipeline | Reference data available |
|---|---|
| Magnet | ROI/geometry setup (`MagROI_190528_v01.mat`), optimized solutions (`Mout_*Run1/Run2*.mat`), final block spec, COMSOL field map (79,507 points), `.biot` and STL outputs |
| Shim | measured target field, best-solution field map, `.biot`, STL |
| Gradient (x,y,z) | meshes (`.obj`), setup structs incl. target field, optimized stream functions (`*_coil_red_*.mat`), isocontours (`cont_G*_all_*.mat`), `.biot`, 2D/3D/per-winding STLs |
| RF | imported + interpolated meshes, setup, stream function, contours, STLs |
| Block calibration | fitted coefficients `pf_1p05_*.mat` (raw COMSOL sweep data not included) |

Plus physics checks that need no data at all: dipole far-field, a uniformly magnetized sphere, an analytic cuboid field, a circular loop on-axis field, and an ideal linear gradient. Missing, and must be regenerated: the large D-matrices, `ShimROI_*.mat`, `D1comp_*.mat`, and `J3/J5.mat` (these come from `gen_rotmat35`).

## 7. Things that make the MATLAB code hard to follow

- **Copy-paste variants**: e.g. 10 versions of `Bcomp135_*`, 8 of `Mspec2blocks_*`, 5 of `genisocont_*`, and x/y/z copies of each gradient script. The Python version can collapse these into a few parameterized functions.
- Scripts with `clear; close all;` and shared workspace state, rather than functions with inputs and outputs.
- Date-stamped file names, hard-coded relative paths, and remnants of absolute paths from the lab machine (`/home/patmcd/...`).
- Large blocks of commented-out alternatives; MATLAB-version workarounds (R2015a vs R2017a).
- Implicit conventions (angle definitions, interleaved `[Bx1 By1 Bz1 Bx2 …]` vectors, F-order grids, a z-flip between the ROI mask and the COMSOL grid).
- `genrecon/`, `pulse/`, `FieldMapping/` aren't used by any design pipeline.

## 8. Effort estimate by component (rough)

| Component | Difficulty | Notes |
|---|---|---|
| I/O (.mat, .obj, .stl, .biot, COMSOL txt) | easy | libraries exist |
| Dipole/multipole forward model + ROI handling | easy–medium | multipole rotations need careful testing |
| Magnet array optimization | medium | scipy optimizer behaves differently from fmincon, so expect different (not identical) optima. Validate on cost/field metrics, not parameter-by-parameter. |
| Block spec → STL solids | easy | |
| Shim GA | easy–medium | stochastic, so validate on achieved homogeneity |
| Coil BEM (stream function, R/C matrices, Tikhonov) | medium–hard | biggest piece; good reference data exists |
| Isocontours → 3D winding STLs | hard | geometry-heavy; the most fiddly code in the repo |
| Visualization | easy | matplotlib slices + pyvista/plotly 3D |

## 9. Suggestions for working with Claude on this

1. **One doc per phase, committed to the repo** (e.g. `docs/01_findings.md`, `docs/02_requirements.md`, `docs/03_plan.md`). They become the project's memory, since each new Claude session reads the repo, not old chats. Add a short `CLAUDE.md` at the root with standing rules (layout, style, how to run tests, "never modify `matlab/`").
2. **Keep `matlab/` untouched as the reference** and build the Python package beside it (e.g. `python/` or a top-level `src/magnetostatic_design/`).
3. **Small, validated steps.** Each step is one branch → one pull request with code + tests + a short note on what was validated against what. Steps should be reviewable in ~15 minutes.
4. **Tests are the validation.** Use pytest with two kinds of tests: physics tests (analytic solutions) and regression tests against the saved MATLAB outputs, with stated tolerances. CI on GitHub Actions runs them on every PR, so you don't have to trust Claude's word.
5. **Start with a vertical slice.** Get one example (the magnet array, as forward model → field map plot → STL export) working end to end before broadening. It proves the architecture early.
6. **Rewrite with the MATLAB as the spec** (decided): same physics and outputs, Pythonic structure, free to use better tools (e.g. analytic cuboids) where they're validated.
7. **You review, Claude drafts.** Your thesis knowledge is the scarce input. If the thesis PDF can go in `docs/` (or a link to it), I can cite equations directly.

## 10. Decisions so far (Patrick, 2026-11-29)

1. **Rewrite, with the MATLAB as the spec.** Don't port line by line. Keep the same physics and outputs, in a clean Python structure.
2. **Python >= 3.13**, run from a local virtual environment (venv) inside the repo with all dependencies pinned.
3. **Replace both COMSOL uses with magpylib (or similar)**: (a) the precomputed fields of single magnet blocks used as optimization inputs, and (b) the full-array validation field.
4. `matlab/` stays in the repo, untouched, as the reference implementation.

### Notes on magpylib as the COMSOL replacement

- **(a) Block fields.** `magpylib.magnet.Cuboid` evaluates the closed-form field of a uniformly magnetized cuboid, so the dipole + L3/L5 multipole expansion and its COMSOL-fitted correction polynomials (`pf_1p05_*`) are no longer needed. Remanence maps to the magnetization (|M| = Br/μ0). Coercivity and μr only matter through the block's response to the field around it (see the next point).
- **(b) Array validation.** Plain magpylib superposes the blocks and ignores mutual demagnetization (μr ≈ 1.05 for NdFeB, χ ≈ 0.05). That should be a percent-level effect. If it turns out to matter, the `magpylib-material-response` add-on solves for it self-consistently. Its maturity needs checking in Phase 2. The saved COMSOL field (`Dat_example_..._vol7m.txt`) is the acceptance test: Python should reproduce it to a stated tolerance.
- **Optimization formulation.** For fixed block geometry, B is linear in each block's magnetization, so a precomputed field matrix (from magpylib) keeps the optimizer fast. The MATLAB design also varies each block's y-size, which makes the problem nonlinear. Phase 2 should decide between keeping that (recompute or interpolate per size) and switching to a discrete set of block sizes.

## 11. Open questions for Phase 2

1. Scope: all four design pipelines, or start with magnet + shim and do coils second? Drop `genrecon/`, `pulse/`, `FieldMapping/`?
2. Is a pip-installable package wanted, or scripts/notebooks on top of a package?
3. Is it okay to depend on established libraries like magpylib, trimesh, pyvista, cvxpy, or should dependencies stay minimal?
4. Is the thesis PDF available to include or link?
5. Where should the Python code live (`python/` vs a top-level `src/`)?
