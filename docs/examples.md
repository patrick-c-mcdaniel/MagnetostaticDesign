# Examples

The examples redo the thesis designs. They read the reference data in the
repository's `matlab/` folder, so run them from a clone of the repository, with the
notebook extra installed (`pip install -e ".[dev,notebook]"`). The full list, with
run times, is in [`examples/README.md`][readme]. Generated files go to `outputs/`.

## Magnet arrays

- [**Chapter 7 helmet magnet**][ch7]: the thesis design, its field with material
  response compared with the saved COMSOL field map, design what-ifs, STL export.
- [**Magnet former**][former]: the 3D-printable holder for the blocks: slots, insertion
  volumes, automatic insertion faces and order.
- [**Helmet design from scratch**][helmet] (script): optimize, remove overlaps, round to
  13 sizes, full solve, block spec and STL.
- [**Passive shim**][shim]: a shim array for the measured field of the helmet magnet,
  by genetic algorithm, with a 3D-printable shim tray. [Script][shimpy].

## Coils

- [**Gradient coils Gx, Gy, Gz**][grad]: the stream-function method step by step, the
  three coils compared with MATLAB and the thesis, a minimum wire spacing (none, 3 mm,
  1.5 mm), smoothed wires checked by their field. [Script][gradpy].
- [**RF coil**][rf]: the helmet RF coil on the CAD surface, uniform and null target
  regions, B1 homogeneity, smoothed wires. [Script][rfpy].

## Milestone summaries

Each development milestone ends with a notebook that runs its tests and shows the
validation numbers: [M2 multipole model][m2], [M3 continuous design][m3],
[M4 discrete design and shims][m4], [M5 coils][m5], [M6 release][m6].

[readme]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/README.md
[ch7]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/magnet_array/01_chapter7_field_and_stl.ipynb
[former]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/magnet_array/02_magnet_former.ipynb
[helmet]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/magnet_array/helmet_design.py
[shim]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/shim_array/01_helmet_shim.ipynb
[shimpy]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/shim_array/shim_design.py
[grad]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/coils/01_gradient_coils.ipynb
[gradpy]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/coils/gradient_coils.py
[rf]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/coils/02_rf_coil.ipynb
[rfpy]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/coils/rf_coil.py
[m2]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/milestones/M2_multipole_model.ipynb
[m3]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/milestones/M3_continuous_design.ipynb
[m4]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/milestones/M4_discrete_design.ipynb
[m5]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/milestones/M5_coils.ipynb
[m6]: https://github.com/patrick-c-mcdaniel/MagnetostaticDesign/blob/HEAD/examples/milestones/M6_release.ipynb
