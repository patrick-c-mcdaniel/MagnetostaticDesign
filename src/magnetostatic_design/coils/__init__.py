"""Coil design with stream functions on triangle meshes (thesis Chapter 4; plan M5).

* :mod:`.mesh`: coil surfaces (:class:`CoilMesh`), helmet former generators, OBJ/STL I/O;
* :mod:`.stream`: stream-function basis, field and resistance matrices, boundary
  conditions, Tikhonov solves (:class:`StreamFunctionDesign`);
* :mod:`.contours`: wire paths from contours of the stream function, their field;
* :mod:`.windings`: winding ribbons and solids for STL export.
"""

from magnetostatic_design.coils.contours import (
    Contour,
    best_level_offset,
    contour_levels,
    decimate,
    isocontours,
    min_wire_spacing,
    project_to_mesh,
    read_biot,
    smooth,
    smooth_wires,
    wire_field,
)
from magnetostatic_design.coils.mesh import (
    CoilMesh,
    annulus_mesh,
    cylinder_mesh,
    helmet_coil_mesh,
    merge_meshes,
    project_radially,
    spherical_cap_mesh,
)
from magnetostatic_design.coils.stream import (
    Reduction,
    StreamFunctionDesign,
    capped_least_squares,
    current_density,
    current_density_operator,
    field_matrix,
    field_of_stream_function,
    fold_factors,
    resistance_matrix,
    tikhonov,
    triangle_quadrature,
    winding_spacing,
)
from magnetostatic_design.coils.windings import (
    surface_normals,
    winding_ribbon,
    winding_solid,
    write_windings,
)

__all__ = [
    "CoilMesh",
    "Contour",
    "Reduction",
    "StreamFunctionDesign",
    "annulus_mesh",
    "best_level_offset",
    "capped_least_squares",
    "contour_levels",
    "current_density",
    "current_density_operator",
    "cylinder_mesh",
    "decimate",
    "field_matrix",
    "field_of_stream_function",
    "fold_factors",
    "helmet_coil_mesh",
    "isocontours",
    "merge_meshes",
    "min_wire_spacing",
    "project_radially",
    "project_to_mesh",
    "read_biot",
    "resistance_matrix",
    "smooth",
    "smooth_wires",
    "spherical_cap_mesh",
    "surface_normals",
    "tikhonov",
    "triangle_quadrature",
    "winding_ribbon",
    "winding_solid",
    "winding_spacing",
    "wire_field",
    "write_windings",
]
