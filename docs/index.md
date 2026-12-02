# magnetostatic-design

Target-field design of permanent-magnet arrays and quasi-static electromagnetic coils
for low-field MRI. This is the Python rewrite of the MATLAB toolbox that accompanies

> Patrick C. McDaniel, *Computational design and fabrication of portable MRI systems*,
> PhD thesis, MIT Department of Electrical Engineering and Computer Science, 2020.

It needs no MATLAB, no COMSOL and no paid solvers: magnet fields come from
[magpylib](https://magpylib.readthedocs.io) and
[magpylib-material-response](https://github.com/magpylib/magpylib-material-response),
everything else from numpy and scipy.

## What it does

- **Magnet arrays**: the field of arrays of cuboid permanent magnets, including their
  demagnetization; optimization of a block array (positions fixed, sizes and
  orientations free) for a homogeneous target field over a region of interest, with
  the blocks' self-demagnetization in a fast multipole model; conversion to a
  buildable design with stock block sizes and no overlaps.
- **Discrete designs and shims**: each position picks one of a few options (block
  sizes, empty), solved with a genetic algorithm; passive shimming of a measured field.
- **Coils**: gradient and RF coils on arbitrary surfaces by the stream-function method
  (Tikhonov-regularized target-field fit, optional minimum spacing between wires),
  wire paths, their Biot-Savart field, smoothing.
- **Fabrication**: STL files for magnet blocks, the 3D-printable former that holds
  them, shim trays, and coil windings (ribbons and solids).

Every result in the thesis examples is checked against the original MATLAB and
COMSOL outputs, which are kept in the repository's `matlab/` folder; where they
disagree, [Mismatches](mismatches.md) records what was compared and what is known.

## Where to start

- [Quick start](quickstart.md): install, then a magnet array, a coil and a thesis
  design in a few lines each.
- [Examples](examples.md): notebooks and scripts that redo every thesis design.
- [API reference](api/index.md).

## License

BSD 3-Clause.
