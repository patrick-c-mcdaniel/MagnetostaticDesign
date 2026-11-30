# Examples

Scripts and notebooks that apply `magnetostatic-design` to the designs from the thesis. They read the reference data in `matlab/`, so run them from inside the repository.

Install the extra notebook dependencies once, with the venv active:

```bash
python -m pip install -e ".[dev,notebook]"
jupyter lab
```

| Example | What it shows |
|---|---|
| [`magnet_array/01_chapter7_field_and_stl.ipynb`](magnet_array/01_chapter7_field_and_stl.ipynb) | The Chapter 7 helmet B0 magnet: 3D view, field with material response, comparison with the saved COMSOL field map, design what-ifs, STL export |
| [`magnet_array/02_magnet_former.ipynb`](magnet_array/02_magnet_former.ipynb) | The magnet former (3D-printable holder): slots, insertion volumes, coffers, automatic insertion faces and order, for the thesis design and the M3 design, with STL export |
| [`magnet_array/helmet_design.py`](magnet_array/helmet_design.py) | Design the helmet magnet from scratch: optimize, remove overlaps, round to 13 sizes, full solve, block spec and STL. `--quick` runs in about 11 minutes, the full run in about 1.5 hours |
| [`shim_array/01_helmet_shim.ipynb`](shim_array/01_helmet_shim.ipynb) | Passive shim array for the measured field of the helmet magnet: layout, point-dipole model checked against the saved thesis shim, genetic algorithm, full solve, block spec, STL and a 3D-printable shim tray |
| [`shim_array/shim_design.py`](shim_array/shim_design.py) | The shim design from the command line: both recipes with 5 GA runs each (about 4 minutes), or `--quick` with 1 |
| [`milestones/M2_multipole_model.ipynb`](milestones/M2_multipole_model.ipynb) | Milestone M2 summary: the in-optimization multipole model |
| [`milestones/M3_continuous_design.ipynb`](milestones/M3_continuous_design.ipynb) | Milestone M3 summary: test results and a walk through the helmet design pipeline |
| [`milestones/M4_discrete_design.ipynb`](milestones/M4_discrete_design.ipynb) | Milestone M4 summary: test results, the discrete framework on small problems, and the shim array |

Generated files go to `outputs/` (git-ignored).
