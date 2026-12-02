# API reference

The package is `magnetostatic_design`. Everything is in SI units (m, T, A, A/m), with
magnet-block angles in degrees.

## Magnet arrays (thesis Chapters 3, 5 to 7)

| Module | What it does |
|---|---|
| [`geometry`](geometry.md) | `BlockArray` (cuboid magnets: positions, dimensions, Euler angles, `Material`), `ROI` (target region on a grid) |
| [`fields`](fields.md) | Field of a block array with magpylib, with the magnets' material response (self- and mutual demagnetization) |
| [`metrics`](metrics.md) | Mean field, inhomogeneity (range, std), relative vector RMSE |
| [`multipole`](multipole.md) | Real spherical harmonics, multipole moments and fields, rotations of multipoles |
| [`library`](library.md) | Single-block multipole library with self-demagnetization, for the optimizer |
| [`model`](model.md) | In-optimization forward model: block multipoles to the field at target points |
| [`design`](design.md) | Continuous B0 design: dipole moments as variables, symmetry reduction, SLSQP with exact gradients, no-overlap constraints |
| [`buildable`](buildable.md) | From an optimized design to a buildable one: overlap removal, rounding to stock sizes, block specs |
| [`discrete`](discrete.md) | Designs where each variable picks one of a few precomputed options; genetic algorithm |
| [`shim`](shim.md) | Passive shim arrays of small point-dipole magnets |
| [`export`](export.md) | Block arrays to triangle meshes and STL |
| [`former`](former.md) | The 3D-printable former that holds the blocks: slots, insertion volumes, insertion order |

## Coils (thesis Chapter 4, Sections 7.5 and 7.6)

| Module | What it does |
|---|---|
| [`coils.mesh`](coils_mesh.md) | Coil surfaces: cylinders, annuli, spherical caps, the helmet former, merging, projection onto a CAD surface, OBJ/STL I/O |
| [`coils.stream`](coils_stream.md) | Stream-function basis, field and resistance matrices, Tikhonov solves, minimum wire spacing |
| [`coils.contours`](coils_contours.md) | Wire paths from contours of the stream function, their Biot-Savart field, smoothing, spacing |
| [`coils.windings`](coils_windings.md) | Winding ribbons and solids for STL export |

All of these are also importable from `magnetostatic_design.coils`.

## Plots and data

| Module | What it does |
|---|---|
| [`viz`](viz.md) | Slice mosaics of field maps, comparisons, 3D views of magnets and coils, flat coil maps |
| [`io.reference`](io_reference.md) | Loaders for the data saved by the MATLAB toolbox in `matlab/` |
