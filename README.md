# MagnetostaticDesign

The MagnetostaticDesign toolbox allows for target-field design of permanent magnet arrays and quasi-static EM coils. This toolbox accompanies my PhD thesis:

   Patrick C McDaniel. "Computational design and fabrication of portable MRI systems". MIT dept of EECS (2020)

This toolbox allows for:
- Field simulation of permanent magnet/electromagnet structures
- Specification of arbitrary target volume + magnet/coil geometry
- Magnet/coil design optimization
- Conversion to STL model for subsequent CAD, processing, or manufacturing steps

## Status

A Python rewrite (`magnetostatic-design`, in `src/`) is in progress. It needs no MATLAB or COMSOL. The original MATLAB implementation is kept in `matlab/` as the reference (see `matlab/README_matlab.md`). Planning and design documents are in `docs/`: start with `docs/README.md`.

## Install (Python >= 3.13)

Clone the repository, then create a virtual environment in the repository root and install the package in editable mode with the development tools.

Windows (PowerShell):

```powershell
cd MagnetostaticDesign
py -3.13 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

If PowerShell refuses to run `Activate.ps1`, run `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once.

Linux / macOS:

```bash
cd MagnetostaticDesign
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

## Run the tests

```bash
pytest            # fast suite
pytest -m slow    # long-running checks (e.g. full-design field solves against COMSOL)
ruff check . && ruff format --check .
```

Tests that compare against the saved MATLAB/COMSOL outputs read them from `matlab/`. They are skipped if that folder is missing.

## License

BSD 3-Clause, see `LICENSE`.
