"""Triangle meshes of coil surfaces (plan step S5.1).

A coil is designed on a surface: a triangle mesh of the former the wires will lie on.
:class:`CoilMesh` holds the vertices and faces and the derived quantities the stream
function needs (face areas and normals, boundary loops). Generators build the helmet
former surfaces of the thesis (a cylinder joined to a spherical cap, optionally with a
flat annulus at the open end; ``genMesh_G*.m``, ``genMesh_import_RF_*.m``), and meshes
read and write as OBJ or STL through trimesh.

Orientation matters: the surface current of a stream function ψ is ``grad(ψ) x n``, with the
face normal ``n`` given by the vertex order. The MATLAB meshes are not consistently
wound (their cylinder faces point out, the cap and annulus faces in); the CoilDesign
toolbox orients each face away from a center point instead, which
:meth:`CoilMesh.facing_away_from` reproduces and the stream-function design applies.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import trimesh

__all__ = [
    "CoilMesh",
    "annulus_mesh",
    "cylinder_mesh",
    "helmet_coil_mesh",
    "merge_meshes",
    "project_radially",
    "spherical_cap_mesh",
]


@dataclass
class CoilMesh:
    """A triangle mesh (vertices in m, faces as 0-based vertex indices)."""

    vertices: np.ndarray
    faces: np.ndarray
    _cache: dict = field(default_factory=dict, repr=False, compare=False)

    def __post_init__(self) -> None:
        self.vertices = np.asarray(self.vertices, dtype=float)
        self.faces = np.asarray(self.faces, dtype=np.int64)
        if self.vertices.ndim != 2 or self.vertices.shape[1] != 3:
            raise ValueError("vertices must have shape (N, 3)")
        if self.faces.ndim != 2 or self.faces.shape[1] != 3:
            raise ValueError("faces must have shape (F, 3)")

    # ------------------------------------------------------------------ I/O
    @classmethod
    def from_trimesh(cls, mesh: trimesh.Trimesh) -> CoilMesh:
        return cls(np.asarray(mesh.vertices), np.asarray(mesh.faces))

    @classmethod
    def load(cls, path: str | Path, *, scale: float = 1.0) -> CoilMesh:
        """Read an OBJ or STL file (``scale`` converts its units to m, e.g. 1e-3 for mm).

        Duplicate vertices (STL stores each triangle separately) are merged.
        """
        mesh = trimesh.load_mesh(path, process=False)
        mesh.merge_vertices()
        return cls(np.asarray(mesh.vertices) * scale, np.asarray(mesh.faces))

    def to_trimesh(self) -> trimesh.Trimesh:
        return trimesh.Trimesh(self.vertices, self.faces, process=False)

    def save(self, path: str | Path) -> Path:
        """Write OBJ or STL (by file extension), in m."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        self.to_trimesh().export(path)
        return path

    # ------------------------------------------------------------- geometry
    @property
    def n_vertices(self) -> int:
        return self.vertices.shape[0]

    @property
    def n_faces(self) -> int:
        return self.faces.shape[0]

    @property
    def triangles(self) -> np.ndarray:
        """Corner coordinates, shape (F, 3, 3)."""
        return self.vertices[self.faces]

    @property
    def face_normals_scaled(self) -> np.ndarray:
        """``(r1 - r0) x (r2 - r0)``: normal times twice the area, shape (F, 3)."""
        t = self.triangles
        return np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])

    @property
    def areas(self) -> np.ndarray:
        return 0.5 * np.linalg.norm(self.face_normals_scaled, axis=1)

    @property
    def face_normals(self) -> np.ndarray:
        n = self.face_normals_scaled
        return n / np.linalg.norm(n, axis=1, keepdims=True)

    @property
    def centroids(self) -> np.ndarray:
        return self.triangles.mean(axis=1)

    def vertex_normals(self) -> np.ndarray:
        """Area-weighted vertex normals (unit), shape (N, 3)."""
        n = np.zeros_like(self.vertices)
        fn = self.face_normals_scaled
        for k in range(3):
            np.add.at(n, self.faces[:, k], fn)
        return n / np.linalg.norm(n, axis=1, keepdims=True)

    # ------------------------------------------------------------- topology
    def boundary_loops(self) -> list[np.ndarray]:
        """Ordered vertex loops of the mesh boundary (edges used by one face), longest first."""
        if "loops" in self._cache:
            return self._cache["loops"]
        e = np.sort(self.faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
        uniq, counts = np.unique(e, axis=0, return_counts=True)
        bnd = uniq[counts == 1]
        nbrs: dict[int, list[int]] = {}
        for a, b in bnd:
            nbrs.setdefault(int(a), []).append(int(b))
            nbrs.setdefault(int(b), []).append(int(a))
        loops, seen = [], set()
        for start in nbrs:
            if start in seen:
                continue
            loop, prev, cur = [start], None, start
            seen.add(start)
            while True:
                nxt = [v for v in nbrs[cur] if v != prev]
                nxt = [v for v in nxt if v not in seen] or [v for v in nxt if v == start]
                if not nxt or nxt[0] == start:
                    break
                prev, cur = cur, nxt[0]
                loop.append(cur)
                seen.add(cur)
            loops.append(np.array(loop))
        loops.sort(key=len, reverse=True)
        self._cache["loops"] = loops
        return loops

    @property
    def boundary_vertices(self) -> np.ndarray:
        loops = self.boundary_loops()
        return np.concatenate(loops) if loops else np.zeros(0, int)

    @property
    def is_consistently_oriented(self) -> bool:
        return bool(self.to_trimesh().is_winding_consistent)

    def facing_away_from(self, center: np.ndarray | None = None) -> CoilMesh:
        """A copy with every face's normal pointing away from ``center`` (default origin).

        This is how the CoilDesign toolbox orients its basis functions
        (``basisFunction4(node, triangle, center)``), face by face. It suits surfaces that
        are star-shaped about ``center``, such as the helmet formers.
        """
        c = np.zeros(3) if center is None else np.asarray(center, float)
        dots = np.einsum("ij,ij->i", self.face_normals_scaled, self.centroids - c)
        faces = self.faces.copy()
        faces[dots < 0] = faces[dots < 0][:, ::-1]
        return CoilMesh(self.vertices, faces)

    def remove_vertices(self, mask: np.ndarray) -> CoilMesh:
        """A copy without the vertices where ``mask`` is true, nor the faces that use them.

        As ``mesh_removenanver.m``: the kept vertices stay in their order. Vertices left
        with no face are dropped too.
        """
        drop = np.asarray(mask, bool)
        faces = self.faces[~drop[self.faces].any(axis=1)]
        used = np.zeros(self.n_vertices, bool)
        used[faces.ravel()] = True
        new = np.full(self.n_vertices, -1)
        new[used] = np.arange(used.sum())
        return CoilMesh(self.vertices[used], new[faces])

    def oriented(self, outward_from: np.ndarray | None = None) -> CoilMesh:
        """A copy with consistent face winding, normals pointing away from ``outward_from``.

        ``outward_from`` defaults to the vertex centroid. Each connected piece is made
        consistent, then flipped as a whole if most of its normals point inward.
        """
        m = self.to_trimesh()
        trimesh.repair.fix_winding(m)
        faces = np.asarray(m.faces).copy()
        c = self.vertices.mean(axis=0) if outward_from is None else np.asarray(outward_from)
        out = CoilMesh(self.vertices, faces)
        labels = trimesh.graph.connected_component_labels(m.face_adjacency, len(faces))
        dots = np.einsum("ij,ij->i", out.face_normals_scaled, out.centroids - c)
        for lab in np.unique(labels):
            sel = labels == lab
            if dots[sel].sum() < 0:
                faces[sel] = faces[sel][:, ::-1]
        return CoilMesh(self.vertices, faces)


# ---------------------------------------------------------------------- generators


def cylinder_mesh(x0: float, x1: float, radius: float, n_length: int, n_circ: int) -> CoilMesh:
    """Cylinder about the x axis from x0 to x1 (``gencylmeshz.m``, axes permuted to x).

    Each ring is rotated by half a step from the previous one. Faces follow the MATLAB
    vertex order (outward normals when x0 < x1 ... as produced by the MATLAB code).
    """
    xs = np.linspace(x0, x1, n_length + 1)
    p = np.linspace(0, 2 * np.pi, n_circ + 1)[:-1]
    dp = p[1] - p[0]
    verts = []
    for i, x in enumerate(xs):
        ph = p + i * dp / 2
        verts.append(
            np.column_stack([np.full(n_circ, x), radius * np.cos(ph), radius * np.sin(ph)])
        )
    faces = _ring_faces(n_length, n_circ)
    if x0 > x1:
        faces = faces[:, [0, 2, 1]]
    return CoilMesh(np.vstack(verts), faces)


def annulus_mesh(x: float, r_in: float, r_out: float, n_radial: int, n_circ: int) -> CoilMesh:
    """Flat annulus at constant x (``genannumeshz.m``, axes permuted to x)."""
    rs = np.linspace(r_in, r_out, n_radial + 1)
    p = np.linspace(0, 2 * np.pi, n_circ + 1)[:-1]
    dp = p[1] - p[0]
    verts = []
    for i, r in enumerate(rs):
        ph = p + i * dp / 2
        verts.append(np.column_stack([np.full(n_circ, x), r * np.cos(ph), r * np.sin(ph)]))
    faces = _ring_faces(n_radial, n_circ)
    if r_in > r_out:
        faces = faces[:, [0, 2, 1]]
    return CoilMesh(np.vstack(verts), faces)


def _ring_faces(n_rings: int, n: int) -> np.ndarray:
    k = np.arange(n)
    out = []
    for i in range(n_rings):
        a = i * n + k
        b = i * n + (k + 1) % n
        out.append(np.column_stack([a, b, a + n]))
        out.append(np.column_stack([b + n, a + n, b]))
    return np.vstack(out)


def spherical_cap_mesh(
    first_ring: np.ndarray, radius: float, edge: float, ratio: float = 0.7
) -> CoilMesh:
    """Spherical cap closing a cylinder end at x < 0 (the loop in ``genMesh_G*.m``).

    ``first_ring`` (n, 3) are the vertices of the ring where the cap starts (on the
    sphere of ``radius`` about the origin, in angular order). Rings follow at polar
    steps of about ``edge`` down to the pole on -x; the number of vertices per ring is
    halved whenever the circumferential spacing would drop below ``ratio * edge``.
    """
    # polar angle from +x: the cap runs from the first ring to the pole at -x
    t_open = float(np.arccos(np.clip(first_ring[0, 0] / radius, -1.0, 1.0)))
    arc = (np.pi - t_open) * radius
    n_lat = int(np.ceil(arc / edge))
    dl = arc / n_lat
    ts = np.linspace(t_open, np.pi, n_lat + 1)
    nc = first_ring.shape[0]
    # as in MATLAB, the angle bookkeeping starts at 0 (the first ring itself is given)
    p_cur = np.linspace(0, 2 * np.pi, nc + 1)[:-1]
    verts = [first_ring]
    faces = []
    offset = 0
    for i in range(n_lat):
        r_next = np.sin(ts[i + 1]) * radius
        halve = 2 * np.pi * r_next / nc < ratio * dl
        if halve:
            nn = nc // 2
            p_next = p_cur[::2]
        else:
            nn = nc
            p_next = p_cur + (p_cur[1] - p_cur[0]) / 2
        verts.append(
            np.column_stack([
                np.full(nn, np.cos(ts[i + 1]) * radius),
                np.sin(ts[i + 1]) * radius * np.cos(p_next),
                np.sin(ts[i + 1]) * radius * np.sin(p_next),
            ])
        )  # fmt: skip
        k = np.arange(nc)
        if not halve:
            f1 = np.column_stack([k, (k + 1) % nc, nc + k])
            f2 = np.column_stack([(k + 1) % nc + nc, nc + k, (k + 1) % nc])
            faces.append(offset + np.vstack([f1, f2]))
        else:
            j = np.arange(nn)
            f1 = np.column_stack([2 * j, 2 * j + 1, nc + j])
            f2 = np.column_stack([2 * j + 1, (2 * j + 2) % nc, nc + (j + 1) % nn])
            f3 = np.column_stack([2 * j + 1, nc + (j + 1) % nn, nc + j])
            faces.append(offset + np.vstack([f1, f2, f3]))
        offset += nc
        nc, p_cur = nn, p_next
    return CoilMesh(np.vstack(verts), np.vstack(faces))


def merge_meshes(*meshes: CoilMesh, tol: float = 1e-6) -> CoilMesh:
    """Concatenate meshes and merge vertices closer than ``tol`` (``mergemeshes.m``).

    Degenerate faces (two corners merged) are dropped.
    """
    verts = np.vstack([m.vertices for m in meshes])
    offs = np.cumsum([0] + [m.n_vertices for m in meshes[:-1]])
    faces = np.vstack([m.faces + o for m, o in zip(meshes, offs, strict=True)])
    key = np.round(verts / tol).astype(np.int64)
    _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    order = np.argsort(first)  # keep first-appearance order
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    new_v = verts[first[order]]
    new_f = rank[inv.ravel()][faces]
    ok = (new_f[:, 0] != new_f[:, 1]) & (new_f[:, 1] != new_f[:, 2]) & (new_f[:, 0] != new_f[:, 2])
    return CoilMesh(new_v, new_f[ok])


def helmet_coil_mesh(
    *,
    r_cyl: float = 0.177,
    r_sph: float = 0.192,
    x_max: float = 0.177,
    n_circ: int = 64,
    annulus_width: float | None = 0.03,
    n_annulus: int = 8,
    ratio: float = 0.7,
) -> CoilMesh:
    """Helmet-shaped coil former: cylinder (x from the sphere to ``x_max``), spherical cap, annulus.

    The defaults are the Gx/Gy/Gz meshes of the thesis (``genMesh_Gx_190613_v03.m``):
    a cylinder of radius 177 mm meeting a sphere of radius 192 mm, a 30 mm wide flat
    annulus at x = 177 mm, 64 vertices around. With ``r_cyl == r_sph`` the cylinder runs
    to x = 0 and the cap is a hemisphere (the RF coil); ``annulus_width=None`` leaves
    out the annulus.
    """
    x_bnd = np.sqrt(max(r_sph**2 - r_cyl**2, 0.0))
    length = x_max - x_bnd
    edge = 2 * np.pi * r_cyl / n_circ / 2
    n_len = int(np.ceil(length / edge))
    cyl = cylinder_mesh(x_max, x_max - length, r_cyl, n_len, n_circ)
    ring = cyl.vertices[-n_circ:]
    ring = np.roll(ring, round(n_len / 2), axis=0)  # circshift(ind_int, round(Nlcyl/2))
    cap = spherical_cap_mesh(ring, r_sph, edge, ratio)
    parts = [cyl, cap]
    if annulus_width is not None:
        parts.append(annulus_mesh(x_max, r_cyl - annulus_width, r_cyl, n_annulus, n_circ))
    return merge_meshes(*parts)


def _angular_coordinates(v: np.ndarray):
    """MATLAB's map for the helmet cap: polar angle from -x, azimuth atan2(y, z)."""
    x, y, z = v.T
    phi = np.arctan2(y, z)
    theta = np.arctan2(np.hypot(y, z), -x)
    uv = np.column_stack([theta * np.cos(phi), theta * np.sin(phi)])
    return uv, np.linalg.norm(v, axis=1), theta, phi


def project_radially(
    mesh: CoilMesh, surface: np.ndarray | trimesh.Trimesh | CoilMesh, keep=None
) -> CoilMesh:
    """Move each vertex along its ray from the origin onto another surface.

    As ``genMesh_import_RF_200119_v01.m``: the radius of ``surface`` (points, or a mesh
    whose vertices are used) is interpolated linearly over the angular map
    ``(θ cos φ, θ sin φ)``, θ the polar angle from -x and φ = atan2(y, z), and each
    vertex keeps its direction. ``keep`` is an optional function of an (n, 3) array
    that returns a mask; it is applied to the surface points and to the vertices, as in
    MATLAB. Vertices outside ``keep``, or outside the surface's angular hull, are
    removed with their faces (``remove_vertices``).
    """
    from scipy.interpolate import LinearNDInterpolator

    pts = np.asarray(getattr(surface, "vertices", surface), float)
    if keep is not None:
        pts = pts[keep(pts)]
    uv, r, _, _ = _angular_coordinates(np.unique(pts, axis=0))
    # coincident map points (as scatteredInterpolant): average their radii
    uvu, inv = np.unique(uv, axis=0, return_inverse=True)
    inv = inv.ravel()
    radius = LinearNDInterpolator(uvu, np.bincount(inv, r) / np.bincount(inv))
    v = mesh.vertices
    uvm, _, theta, phi = _angular_coordinates(v)
    rn = radius(uvm)
    if keep is not None:
        rn[~keep(v)] = np.nan
    drop = np.isnan(rn)
    rn = np.where(drop, 0.0, rn)
    st = np.sin(theta)
    new = np.column_stack([-rn * np.cos(theta), rn * st * np.sin(phi), rn * st * np.cos(phi)])
    return CoilMesh(new, mesh.faces).remove_vertices(drop)
