# Quick start

## Install

`magnetostatic-design` needs Python 3.13 or newer. It isn't on PyPI yet: clone the
repository and install it into a virtual environment.

```bash
git clone https://github.com/patrick-c-mcdaniel/MagnetostaticDesign.git
cd MagnetostaticDesign
python -m venv .venv
source .venv/bin/activate          # Windows: .\.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev,notebook]"
```

The `dev` extra adds pytest and ruff, `notebook` adds JupyterLab and pandas for the
example notebooks, and `docs` adds what builds this site (`mkdocs serve`).

All quantities are SI: metres, tesla, amperes, A/m. Angles of magnet blocks are in
degrees.

## The field of a magnet array

A `BlockArray` holds cuboid magnets: centers, edge lengths along each block's local
axes, and Euler angles `(φ, θ, ψ)` per block, `R = Rz(φ) Rx(θ) Rz(ψ)`, with each block
magnetized along its local +z. With φ = 90°, θ turns the magnetization within the x-z
plane, from +z toward +x. Here is a ring of eight 1" cubes in that plane, with the
magnetization turning twice as fast as the position around the ring (a small Halbach
dipole), which makes a field along +z in the middle:

```python
import numpy as np

from magnetostatic_design import metrics
from magnetostatic_design.fields import compute_field
from magnetostatic_design.geometry import BlockArray, Material

INCH = 0.0254
a = 2 * np.pi * np.arange(8) / 8  # position of each block around the y axis
blocks = BlockArray(
    positions=0.08 * np.column_stack([np.cos(a), np.zeros(8), np.sin(a)]),
    dimensions=np.full((8, 3), INCH),
    euler_deg=np.column_stack([np.full(8, 90.0), 180 - np.degrees(2 * a), np.zeros(8)]),
    material=Material(remanence=1.42, mu_r=1.05),  # N52
)

# points on a 1 cm sphere around the center
rng = np.random.default_rng(0)
u = rng.normal(size=(500, 3))
points = 0.01 * u / np.linalg.norm(u, axis=1, keepdims=True)

B = compute_field(blocks, points)  # with the magnets' demagnetization (material response)
print(B.mean(axis=0) * 1e3)  # mean field, mT: about 43 mT along +z
print(metrics.summarize(B))
```

`compute_field(..., material_response=False)` treats the magnets as rigid. The design
modules build on this: `multipole` and `library` precompute each block's field as
spherical-harmonic moments, `model` and `design` optimize a block array for a target
field (thesis Chapter 7), `discrete` and `shim` do discrete choices with a genetic
algorithm (passive shims), and `buildable`, `export` and `former` turn a design into
block lists, STL files and a 3D-printable former.

## A gradient coil

Coils are designed with stream functions on triangle meshes. This one is a
z-directed field that grows along x (a "Gx" gradient) on a 20 cm cylinder about the
x axis:

```python
import numpy as np

from magnetostatic_design.coils import (
    StreamFunctionDesign,
    contour_levels,
    cylinder_mesh,
    isocontours,
    min_wire_spacing,
    smooth_wires,
    wire_field,
)

mesh = cylinder_mesh(-0.15, 0.15, 0.1, n_length=30, n_circ=48)
rng = np.random.default_rng(0)
u = rng.normal(size=(400, 3))
targets = 0.05 * u / np.linalg.norm(u, axis=1, keepdims=True)  # a 5 cm sphere
gradient = 1e-3  # T/m
d = StreamFunctionDesign(mesh, targets, gradient * targets[:, 0], "z")

psi = d.solve(1e-7)  # Tikhonov-regularized least squares (λ = 1e-7); psi in A
levels = contour_levels(psi, 20)  # 20 wires, each carrying the level step
current = levels[1] - levels[0]
wires = smooth_wires(isocontours(d.mesh, psi, levels), d.mesh)

bz = wire_field(wires, current, targets)[:, 2]
error = np.linalg.norm(bz - gradient * targets[:, 0]) / np.linalg.norm(gradient * targets[:, 0])
print(
    f"{len(wires)} wires at {current:.2f} A, field error {error:.1%}, "
    f"closest wires {min_wire_spacing(wires)[0] * 1e3:.1f} mm apart"
)

# the same coil with its wires at least 3 mm apart
psi3, info = d.solve_min_spacing(1e-7, 3e-3, 20)
print(info)
```

λ trades the fit against the size of ψ (and so the number of wires and their
spacing); its scale depends on the problem, so sweep it (`d.solve` reuses one SVD).
`coils.write_windings(d.mesh, wires, "out", "Gx")` writes the wires as flat ribbons and
as 3D winding solids (STL, in mm). `viz.plot_coil` (3D, plotly) and
`viz.plot_coil_flat` (a flat map, matplotlib) show a coil, its stream function and
its wires.

## The thesis designs

The repository's `matlab/` folder holds the original MATLAB toolbox and its saved
results; `magnetostatic_design.io.reference` loads them. For example, the final
helmet magnet of thesis Chapter 7 and its field over the head ROI:

```python
from magnetostatic_design import metrics
from magnetostatic_design.fields import compute_field
from magnetostatic_design.geometry import ROI, BlockArray
from magnetostatic_design.io import reference as ref

blocks = BlockArray.from_reference(ref.load_block_spec())
roi = ROI.from_reference(ref.load_magnet_roi(), "volume")
B = compute_field(blocks, roi.points)  # 326 blocks, 11,617 points: a few seconds
print(len(blocks), metrics.summarize(B))
```

The reference loaders find `matlab/` from the repository, or from the
`MAGNETOSTATIC_DESIGN_REFERENCE` environment variable.

## Next

- [Examples](examples.md): notebooks and scripts that redo every thesis design.
- [API reference](api/index.md).
- [Mismatches](mismatches.md): where Python, COMSOL, MATLAB and the thesis disagree.
