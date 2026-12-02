# MagnetostaticDesign

## Summary (written by a human)

This repository contains code for target-field design of permanent-magnet arrays and 
quasi-static electromagnetic coils for low-field MRI. It accompanies the PhD thesis:

   Patrick C. McDaniel, "Computational design and fabrication of portable MRI systems",
   MIT Department of Electrical Engineering and Computer Science, 2020. 
   [https://hdl.handle.net/1721.1/129296](https://hdl.handle.net/1721.1/129296)

The `matlab/` directory contains the original, hand-written code and CAD files created
as part of this thesis work. These are mostly kept as a reference. This directory tree
contains matlab *.m files, Comsol model files, experimental field maps, and CAD/geometry
files. The files in this directory tree are not in the tidiest shape; some of them also
require paid software to use (eg Matlab, Comsol).

The rest of the repository contains a port of this matlab mess into python, along with 
better documentation and jupyter notebooks for specific design examples. This toolbox
requires no $$$ software - it only requires python and an army of PyPI libraries. 

This python library was lovingly vibecoded (starting from the existing Matlab code and 
the PhD thesis mentioned above) using Opus 5.5. Outside of this 
Summary section of the Readme, all of the code and documentation was written by our 
new AI overlords. I have validated that the visualizations generated for the Helmet 
Magnet example look coorect, but have not reviewed all the code, documentation, and 
examples. This remains an ongoing process.

## Summary (not written by a human)

`magnetostatic-design` (in `src/`) is the Python version. It needs no MATLAB, no COMSOL
and no paid solvers. The original MATLAB toolbox and its saved results are kept in
`matlab/` as the reference (see `matlab/README_matlab.md`), and every thesis design is
checked against them.

What it does:

- **Magnet arrays**: the field of arrays of cuboid permanent magnets with their
  demagnetization; optimization of a block array for a homogeneous target field over a
  region of interest; rounding to stock block sizes, overlap removal, block specs.
- **Discrete designs and passive shims**: each position picks one of a few options,
  solved with a genetic algorithm.
- **Coils**: gradient and RF coils on arbitrary surfaces by the stream-function method,
  with an optional minimum spacing between wires; wire paths, their field, smoothing.
- **Fabrication**: STL files for magnet blocks, a 3D-printable former that holds them,
  shim trays, and coil windings.

## Install (Python >= 3.13)

Clone the repository, then create a virtual environment in the repository root and
install the package in editable mode.

Windows (PowerShell):

```powershell
cd MagnetostaticDesign
py -3.13 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e ".[dev,notebook]"
```

If PowerShell refuses to run `Activate.ps1`, run `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once.

Linux / macOS:

```bash
cd MagnetostaticDesign
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev,notebook]"
```

Extras: `dev` (pytest, ruff), `notebook` (JupyterLab, pandas, for the examples), `docs`
(MkDocs, to build the documentation).

## Quick start

The field of a ring of eight 1" N52 cubes (a small Halbach dipole), with the magnets'
demagnetization:

```python
import numpy as np

from magnetostatic_design import metrics
from magnetostatic_design.fields import compute_field
from magnetostatic_design.geometry import BlockArray, Material

INCH = 0.0254
a = 2 * np.pi * np.arange(8) / 8
blocks = BlockArray(
    positions=0.08 * np.column_stack([np.cos(a), np.zeros(8), np.sin(a)]),
    dimensions=np.full((8, 3), INCH),
    euler_deg=np.column_stack([np.full(8, 90.0), 180 - np.degrees(2 * a), np.zeros(8)]),
    material=Material(remanence=1.42, mu_r=1.05),
)
B = compute_field(blocks, np.zeros((1, 3)))  # T, at the center: about 43 mT along +z
```

[`docs/quickstart.md`](docs/quickstart.md) continues with a gradient coil and the
thesis magnet. The examples in [`examples/`](examples/README.md) redo every thesis
design (magnet, former, shims, gradient and RF coils) as notebooks and scripts.

## Documentation

- [`docs/quickstart.md`](docs/quickstart.md): install and first steps.
- The API reference is built from the docstrings: `pip install -e ".[docs]"`, then
  `mkdocs serve` (or `mkdocs build`) in the repository root.
- [`docs/mismatches.md`](docs/mismatches.md): where Python, MATLAB, COMSOL and the
  thesis disagree, and what is known about why.
- [`CHANGELOG.md`](CHANGELOG.md).
- The development documents (findings on the MATLAB code, requirements, the plan with
  every milestone's validation results) are in [`docs/`](docs/README.md).

## Run the tests

```bash
pytest            # fast suite
pytest -m slow    # long-running checks (full-design solves against COMSOL and MATLAB)
ruff check . && ruff format --check .
```

Tests that compare against the saved MATLAB/COMSOL outputs read them from `matlab/`. They
are skipped if that folder is missing; set `MAGNETOSTATIC_DESIGN_REFERENCE` to use a copy
elsewhere.

## License

BSD 3-Clause, see `LICENSE`.
