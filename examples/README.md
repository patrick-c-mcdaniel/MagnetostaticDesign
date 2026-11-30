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

Generated files go to `outputs/` (git-ignored).
