"""Magnet former: the 3D-printable structure that holds the blocks of a magnet array.

The construction follows thesis Section 3.6 ("Numerically-generated magnet block
models"), which did it with STL files and boolean operations in CAD:

1. **slot**: each block grown by the fit ``tolerance`` on every face;
2. **insertion volume**: the slot swept outward along the block's insertion
   direction by ``insertion_length``. It is the space the magnet occupies plus the
   space it slides through on the way in;
3. **holder**: the slot grown by ``wall`` on every face (the "coffer" walls);
4. **former** = union of all holders (and an optional former base) minus the union of
   all insertion volumes (and optional access holes).

What is left is a set of open-topped boxes ("coffers"), one per block, that each magnet
slides into. :func:`build_former` does the booleans with the manifold3d library, so the
result is a closed, printable mesh.

Insertion directions are given per block as unit vectors in global coordinates. The
usual choice is one of the block's own face normals (:func:`face_directions`), so the
coffer opening is a block face; ``auto_opening_faces`` picks the face pointing most
directly away from the array center, and ``io.reference.chapter7_opening_faces`` has
the faces chosen by hand for the thesis design.

Two checks matter for a buildable former (:func:`insertion_conflicts`):

* the insertion volume of one block must not cut into another block's slot (that magnet
  would be in the way, or its pocket would be opened up);
* it shouldn't cut much into other blocks' coffer walls either (reported as a volume).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import manifold3d as mf
import numpy as np
import trimesh
from scipy.spatial import cKDTree

from magnetostatic_design.export import _FACES, auto_opening_faces
from magnetostatic_design.geometry import BlockArray

__all__ = [
    "Former",
    "build_former",
    "choose_insertion_faces",
    "face_directions",
    "face_options",
    "insertion_conflicts",
    "insertion_order",
    "outward_directions",
    "radial_directions",
]


# ---------------------------------------------------------------------- directions


def face_directions(blocks: BlockArray, faces: np.ndarray | None = None) -> np.ndarray:
    """Global unit normals (N, 3) of each block's opening face.

    ``faces`` uses the MATLAB numbering (1 = +z, 2 = +x, 3 = -z, 4 = -x, 5 = -y,
    6 = +y, block-local axes); the default is :func:`export.auto_opening_faces`.
    """
    faces = auto_opening_faces(blocks) if faces is None else np.asarray(faces, int)
    rot = blocks.rotations.as_matrix()  # columns are the local axes in global coordinates
    out = np.zeros((len(blocks), 3))
    for face, (axis, sign) in _FACES.items():
        sel = faces == face
        out[sel] = sign * rot[sel, :, axis]
    if np.any(faces == 0):
        raise ValueError("every block needs an opening face (1..6) to be inserted")
    return out


def radial_directions(blocks: BlockArray, center: np.ndarray | None = None) -> np.ndarray:
    """Unit vectors from ``center`` (default origin) to each block center.

    Inserting along these gives slanted coffer openings; face directions are usually
    easier to print and to glue magnets into.
    """
    c = np.zeros(3) if center is None else np.asarray(center, float)
    d = blocks.positions - c
    n = np.linalg.norm(d, axis=1, keepdims=True)
    return np.divide(d, n, out=np.zeros_like(d), where=n > 0)  # 0 for a block at center


def outward_directions(
    blocks: BlockArray,
    interior: np.ndarray | None = None,
    center: np.ndarray | None = None,
) -> np.ndarray:
    """Unit vectors (N, 3) pointing from the inside of the array out through each block.

    With ``interior`` (points inside the array, e.g. the ROI voxels), the direction is
    from the nearest interior point to the block center, which follows the shape of the
    array (on the helmet's cylindrical part it is perpendicular to the axis, not radial
    from the origin). Otherwise it is :func:`radial_directions` from ``center``.
    """
    if interior is None:
        return radial_directions(blocks, center)
    pts = np.asarray(interior, float)
    _, k = cKDTree(pts).query(blocks.positions)
    d = blocks.positions - pts[k]
    n = np.linalg.norm(d, axis=1, keepdims=True)
    return np.divide(d, n, out=np.zeros_like(d), where=n > 0)


def face_options(
    blocks: BlockArray,
    *,
    tolerance: float = 0.05e-3,
    insertion_length: float = 30e-3,
    wall: float = 3e-3,
) -> tuple[np.ndarray, np.ndarray]:
    """For every block and face (1..6): how much its insertion volume cuts into others.

    Returns ``(blocked, walls)``, each (N, 6) in m^3 (column k is face k + 1):
    ``blocked`` is the volume cut out of other blocks' slots (not counting what two
    slots already share), ``walls`` the volume cut out of other coffers' walls.
    """
    rot = blocks.rotations.as_matrix()
    idx = np.flatnonzero(blocks.present)
    slot_c = _box_corners(blocks, tolerance)
    hold_c = _box_corners(blocks, tolerance + wall)
    slots = {int(i): _hull(slot_c[i]) for i in idx}
    holds = {int(i): _hull(hold_c[i]) for i in idx}
    r_hold = np.linalg.norm(blocks.dimensions / 2 + tolerance + wall, axis=1)
    tree = cKDTree(blocks.positions[idx])
    blocked = np.zeros((len(blocks), 6))
    walls = np.zeros((len(blocks), 6))
    for i in idx:
        reach = 2 * r_hold.max() + insertion_length
        near = [int(idx[n]) for n in tree.query_ball_point(blocks.positions[i], reach)]
        near = [j for j in near if j != i]
        shared = {j: (slots[i] ^ slots[j]).volume() for j in near}
        for f, (axis, sign) in _FACES.items():
            s = slot_c[i]
            ch = _hull(np.vstack([s, s + insertion_length * sign * rot[i, :, axis]]))
            blocked[i, f - 1] = sum(max((ch ^ slots[j]).volume() - shared[j], 0.0) for j in near)
            walls[i, f - 1] = sum((ch ^ holds[j]).volume() for j in near)
    return blocked, walls


def choose_insertion_faces(
    blocks: BlockArray,
    *,
    outward: np.ndarray | None = None,
    interior: np.ndarray | None = None,
    min_outward: float = 0.0,
    allowed_conflict: float = 50e-9,
    tolerance: float = 0.05e-3,
    insertion_length: float = 30e-3,
    wall: float = 3e-3,
) -> np.ndarray:
    """Pick each block's opening face (1..6): outward where possible.

    ``outward`` (N, 3) gives the outward direction at each block. By default it is
    :func:`outward_directions` with ``interior`` (points inside the array, such as the
    ROI voxels; best for a helmet) or, without it, radial from the origin. A face counts
    as outward if its normal has a dot product of at least ``min_outward`` with it.

    For each block, the most outward face whose insertion volume cuts at most
    ``allowed_conflict`` (m^3, default 50 mm^3) out of other blocks' slots is chosen.
    Small conflicts like that (a channel clipping a neighbor's corner) are handled by the
    insertion order (:func:`insertion_order`). If no outward face qualifies, the block
    gets the face with the least conflict volume, outward or not (then the least wall
    volume). If the result has no valid insertion order, the blocks in the conflict
    cycles fall back to their least-conflict faces, until an order exists.

    Inward faces keep the inner surface clear only where outward ones are possible; the
    returned faces can be checked with :func:`outward_directions` and
    :func:`face_directions`.
    """
    if outward is None:
        outward = outward_directions(blocks, interior)
    out = np.asarray(outward, float)
    rot = blocks.rotations.as_matrix()
    blocked, walls = face_options(blocks, tolerance=tolerance,
                                  insertion_length=insertion_length, wall=wall)  # fmt: skip
    # dot product of each face normal with the outward direction, (N, 6)
    dots = np.zeros((len(blocks), 6))
    for f, (axis, sign) in _FACES.items():
        dots[:, f - 1] = sign * np.einsum("ni,ni->n", rot[:, :, axis], out)
    fallback = np.array([
        min(range(6), key=lambda k, i=i: (round(blocked[i, k] * 1e9), walls[i, k], -dots[i, k]))
        for i in range(len(blocks))
    ])  # fmt: skip
    faces = fallback.copy()
    for i in range(len(blocks)):
        ok = [
            k for k in range(6) if dots[i, k] >= min_outward and blocked[i, k] <= allowed_conflict
        ]
        if ok:
            faces[i] = max(ok, key=lambda k, i=i: (dots[i, k], -blocked[i, k]))
    faces = faces + 1
    # break conflict cycles, if any
    for _ in range(len(blocks)):
        d = face_directions(blocks, faces)
        conf = insertion_conflicts(blocks, d, tolerance=tolerance,
                                   insertion_length=insertion_length, wall=wall)  # fmt: skip
        cyc = _cycle_blocks(len(blocks), conf["blocked"])
        changed = [i for i in cyc if faces[i] != fallback[i] + 1]
        if not changed:
            break
        for i in changed:
            faces[i] = fallback[i] + 1
    return faces


def _cycle_blocks(n: int, blocked: list) -> list[int]:
    """Blocks that sit on a cycle of the 'must go in before' graph."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    if not blocked:
        return []
    i, j = np.array([(a, b) for a, b, *_ in blocked]).T
    g = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    _, lab = connected_components(g, directed=True, connection="strong")
    sizes = np.bincount(lab)
    return [int(k) for k in np.flatnonzero(sizes[lab] > 1)]


# --------------------------------------------------------------------------- solids


def _box_corners(blocks: BlockArray, grow: float) -> np.ndarray:
    """Corners (N, 8, 3) in global coordinates of each block grown by ``grow``."""
    half = blocks.dimensions / 2 + grow
    signs = np.array(np.meshgrid([-1, 1], [-1, 1], [-1, 1], indexing="ij")).reshape(3, -1).T
    local = signs[None, :, :] * half[:, None, :]
    rot = blocks.rotations.as_matrix()
    return np.einsum("nij,nkj->nki", rot, local) + blocks.positions[:, None, :]


def _hull(points: np.ndarray) -> mf.Manifold:
    """Convex hull of points as a manifold.

    The hull is computed with scipy (qhull) and handed to manifold3d as a mesh.
    ``Manifold.hull_points`` was not used: on some platforms it returned a wrong hull
    for the swept boxes here, whose points include coplanar and collinear ones.
    """
    from scipy.spatial import ConvexHull

    pts = np.asarray(points, dtype=np.float64)
    h = ConvexHull(pts)
    tri = h.simplices.copy()
    p = pts[tri]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    flip = np.einsum("ij,ij->i", normal, h.equations[:, :3]) < 0
    tri[flip] = tri[flip][:, ::-1]  # outward winding
    used, tri = np.unique(tri, return_inverse=True)
    m = mf.Manifold(
        mf.Mesh(
            vert_properties=np.ascontiguousarray(pts[used], np.float32),
            tri_verts=np.ascontiguousarray(tri.reshape(-1, 3), np.uint32),
        )
    )
    if m.status() != mf.Error.NoError:
        raise RuntimeError(f"convex hull mesh rejected by manifold3d: {m.status()}")
    return m


def _union(parts: list[mf.Manifold]) -> mf.Manifold:
    if not parts:
        return mf.Manifold()
    return mf.Manifold.batch_boolean(parts, mf.OpType.Add)


def _to_trimesh(m: mf.Manifold) -> trimesh.Trimesh:
    mesh = m.to_mesh()
    return trimesh.Trimesh(
        vertices=np.asarray(mesh.vert_properties)[:, :3],
        faces=np.asarray(mesh.tri_verts),
        process=False,
    )


def _from_trimesh(mesh: trimesh.Trimesh) -> mf.Manifold:
    m = mf.Manifold(
        mf.Mesh(
            vert_properties=np.asarray(mesh.vertices, np.float32),
            tri_verts=np.asarray(mesh.faces, np.uint32),
        )
    )
    if m.status() != mf.Error.NoError:
        raise ValueError(f"the base mesh isn't a closed manifold ({m.status()})")
    return m


@dataclass
class Former:
    """A generated magnet former and its parts (all trimesh meshes, in m)."""

    former: trimesh.Trimesh
    slots: trimesh.Trimesh
    insertion: trimesh.Trimesh
    holders: trimesh.Trimesh
    directions: np.ndarray
    present: np.ndarray
    parameters: dict = field(default_factory=dict)

    def summary(self) -> dict[str, float]:
        f = self.former
        parts = f.split(only_watertight=False)
        return {
            "blocks": int(self.present.sum()),
            "former volume (cm^3)": float(f.volume) * 1e6,
            "watertight": bool(f.is_watertight),
            # separate solid pieces; shells with negative volume are closed voids inside
            "bodies": sum(b.volume > 1e-9 for b in parts),
            "internal voids": sum(b.volume < -1e-12 for b in parts),
            "triangles": len(f.faces),
        }


def _parts(blocks, directions, present, tolerance, insertion_length, wall):
    slot_c = _box_corners(blocks, tolerance)
    hold_c = _box_corners(blocks, tolerance + wall)
    slots, ins, hold = [], [], []
    for i in np.flatnonzero(present):
        s = slot_c[i]
        slots.append(_hull(s))
        ins.append(_hull(np.vstack([s, s + insertion_length * directions[i]])))
        hold.append(_hull(hold_c[i]))
    return slots, ins, hold


def build_former(
    blocks: BlockArray,
    directions: np.ndarray | None = None,
    *,
    tolerance: float = 0.05e-3,
    insertion_length: float = 30e-3,
    wall: float = 3e-3,
    base: trimesh.Trimesh | None = None,
    bridges: float | None = None,
    access_hole: float | None = None,
    access_depth: float | None = None,
) -> Former:
    """Build the magnet former for ``blocks`` (thesis Section 3.6).

    Parameters
    ----------
    blocks : BlockArray
        The magnet design. Empty blocks (zero size) are skipped.
    directions : (N, 3) array, optional
        Insertion direction of each block (unit vectors, pointing out of the coffer).
        Default: the face normals picked by :func:`choose_insertion_faces`.
    tolerance : float, m
        Fit tolerance between magnet and pocket, on every face (default 0.05 mm).
    insertion_length : float, m
        How far each slot is swept along its insertion direction (default 30 mm).
    wall : float, m
        Coffer wall thickness around each slot (default 3 mm).
    base : trimesh.Trimesh, optional
        A former base (e.g. a shell designed in CAD), joined with the holders before
        the insertion volumes are cut out.
    bridges : float, m, optional
        Without a base, the coffers of a sparse array are separate pieces. With
        ``bridges``, every pair of holders whose centers are closer than this is joined
        by the convex hull of the two, which fills the gap between them, so neighboring
        coffers print as one piece. (The insertion volumes are still cut out after.)
    access_hole : float, m, optional
        If given, a square hole of this side is cut through the bottom of each coffer
        (opposite the opening), for epoxy relief and to push magnets out. Its length is
        ``access_depth`` (default: the wall plus 1 mm).

    Returns
    -------
    Former
        ``former`` is the printable mesh; ``slots``, ``insertion`` and ``holders`` are
        the unions of the intermediate solids (as the thesis's Block, Insertion and
        Holder STLs).
    """
    present = blocks.present
    if directions is None:
        faces = choose_insertion_faces(blocks, tolerance=tolerance,
                                       insertion_length=insertion_length, wall=wall)  # fmt: skip
        directions = face_directions(blocks, faces)
    d = np.asarray(directions, float)
    if d.shape != (len(blocks), 3):
        raise ValueError(f"directions must have shape ({len(blocks)}, 3)")
    d = d / np.linalg.norm(d, axis=1, keepdims=True)
    slots, ins, hold = _parts(blocks, d, present, tolerance, insertion_length, wall)

    if bridges is not None:
        idx = np.flatnonzero(present)
        hold_c = _box_corners(blocks, tolerance + wall)
        pairs = cKDTree(blocks.positions[idx]).query_pairs(bridges, output_type="ndarray")
        hold = hold + [_hull(np.vstack([hold_c[idx[a]], hold_c[idx[b]]])) for a, b in pairs]
    solid = _union(hold)
    if base is not None:
        solid = solid + _from_trimesh(base)
    cut = _union(ins)
    if access_hole is not None:
        cut = cut + _union(_access_holes(blocks, d, present, tolerance, wall, access_hole,
                                         access_depth))  # fmt: skip
    former = solid - cut
    params = {"tolerance": tolerance, "insertion_length": insertion_length, "wall": wall,
              "bridges": bridges, "access_hole": access_hole}  # fmt: skip
    return Former(
        former=_to_trimesh(former),
        slots=_to_trimesh(_union(slots)),
        insertion=_to_trimesh(cut),
        holders=_to_trimesh(solid),
        directions=d,
        present=present,
        parameters=params,
    )


def _access_holes(blocks, d, present, tolerance, wall, side, depth):
    """Square prisms from each slot's bottom face outward, opposite the insertion."""
    depth = wall + 1e-3 if depth is None else depth
    rot = blocks.rotations.as_matrix()
    half = blocks.dimensions / 2 + tolerance
    out = []
    for i in np.flatnonzero(present):
        # local extent of the slot along the insertion direction
        reach = float(np.sum(half[i] * np.abs(rot[i].T @ d[i])))
        # two unit vectors across the insertion direction
        a = np.cross(d[i], [1.0, 0, 0])
        if np.linalg.norm(a) < 1e-6:
            a = np.cross(d[i], [0, 1.0, 0])
        a /= np.linalg.norm(a)
        b = np.cross(d[i], a)
        c0 = blocks.positions[i] - d[i] * (reach - 0.5e-3)  # just inside the bottom
        c1 = blocks.positions[i] - d[i] * (reach + depth)
        sq = np.array([[s, t] for s in (-0.5, 0.5) for t in (-0.5, 0.5)]) * side
        pts = [c + sq[:, :1] * a + sq[:, 1:] * b for c in (c0, c1)]
        out.append(_hull(np.vstack(pts)))
    return out


# -------------------------------------------------------------------------- checks


def insertion_conflicts(
    blocks: BlockArray,
    directions: np.ndarray | None = None,
    *,
    tolerance: float = 0.05e-3,
    insertion_length: float = 30e-3,
    wall: float = 3e-3,
    min_volume: float = 1e-9,
) -> dict[str, list]:
    """Pairs of blocks whose insertion volumes get in each other's way.

    Returns a dict with

    ``"blocked"``
        ``(i, j, volume)``: the insertion volume of block i overlaps the slot of block j
        by more than ``min_volume`` m^3 (default 1 mm^3), not counting any overlap of
        the two slots themselves (blocks closer than ``2 * tolerance`` share a pocket).
        Block j's magnet is in the way of block i, or block i's channel opens up block
        j's pocket. These need another insertion
        direction (or a smaller ``insertion_length``).
    ``"walls"``
        ``(i, j, volume)``: the insertion volume of block i removes material from the
        coffer wall of block j (but not its slot). Usually harmless when small.
    """
    present = blocks.present
    if directions is None:
        faces = choose_insertion_faces(blocks, tolerance=tolerance,
                                       insertion_length=insertion_length, wall=wall)  # fmt: skip
        directions = face_directions(blocks, faces)
    d = np.asarray(directions, float)
    d = d / np.linalg.norm(d, axis=1, keepdims=True)
    idx = np.flatnonzero(present)
    slots, ins, hold = _parts(blocks, d, present, tolerance, insertion_length, wall)
    k = {int(b): n for n, b in enumerate(idx)}
    # candidate pairs: insertion-volume bounding spheres vs holder bounding spheres
    half = blocks.dimensions / 2 + tolerance + wall
    r_hold = np.linalg.norm(half, axis=1)
    centers = blocks.positions + 0.5 * insertion_length * d
    r_ins = r_hold + 0.5 * insertion_length
    tree = cKDTree(blocks.positions[idx])
    blocked, walls = [], []
    for i in idx:
        near = tree.query_ball_point(centers[i], r_ins[i] + r_hold[idx].max())
        for n in near:
            j = int(idx[n])
            if j == i:
                continue
            # minus what the two slots already share (blocks closer than 2 * tolerance)
            v_slot = (ins[k[i]] ^ slots[k[j]]).volume() - (slots[k[i]] ^ slots[k[j]]).volume()
            if v_slot > min_volume:
                blocked.append((int(i), j, float(v_slot)))
                continue
            v_wall = (ins[k[i]] ^ hold[k[j]]).volume()
            if v_wall > min_volume:
                walls.append((int(i), j, float(v_wall)))
    return {"blocked": blocked, "walls": walls}


def insertion_order(n_blocks: int, blocked: list) -> list[int] | None:
    """An order to insert the magnets in, given ``insertion_conflicts(...)["blocked"]``.

    If block i's insertion volume passes through block j's slot, magnet i has to go in
    before magnet j. Returns block indices in a valid order (blocks without conflicts
    keep their index order), or ``None`` if the conflicts form a cycle and no order
    works.
    """
    from graphlib import CycleError, TopologicalSorter

    ts = TopologicalSorter({i: set() for i in range(n_blocks)})
    for i, j, *_ in blocked:
        ts.add(int(j), int(i))  # j after i
    try:
        return [int(b) for b in ts.static_order()]
    except CycleError:
        return None
