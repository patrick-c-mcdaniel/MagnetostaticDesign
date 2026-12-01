"""Coil design with stream functions on triangle meshes (thesis Chapter 4; plan M5).

* :mod:`.mesh`: coil surfaces (:class:`CoilMesh`), helmet former generators, OBJ/STL I/O;
* :mod:`.stream`: stream-function basis, field and resistance matrices, boundary
  conditions, Tikhonov solves (:class:`StreamFunctionDesign`);
* :mod:`.contours`: wire paths from contours of the stream function, their field;
* :mod:`.windings`: winding ribbons and solids for STL export.
"""

from magnetostatic_design.coils.contours import (
    Contour,
    contour_levels,
    decimate,
    isocontours,
    read_biot,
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
    current_density,
    field_matrix,
    field_of_stream_function,
    resistance_matrix,
    tikhonov,
    triangle_quadrature,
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
    "contour_levels",
    "current_density",
    "cylinder_mesh",
    "decimate",
    "field_matrix",
    "field_of_stream_function",
    "helmet_coil_mesh",
    "isocontours",
    "merge_meshes",
    "project_radially",
    "read_biot",
    "resistance_matrix",
    "spherical_cap_mesh",
    "surface_normals",
    "tikhonov",
    "triangle_quadrature",
    "winding_ribbon",
    "winding_solid",
    "wire_field",
    "write_windings",
]
