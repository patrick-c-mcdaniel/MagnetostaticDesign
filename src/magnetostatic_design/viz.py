"""Plotting helpers: slice mosaics of field maps, Python-vs-reference comparisons, 3D views.

All 2D plots use matplotlib and return the ``Figure`` so callers can save or tweak it.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from magnetostatic_design.geometry import ROI, BlockArray

__all__ = [
    "flat_coordinates",
    "plot_blocks_3d",
    "plot_coil",
    "plot_coil_flat",
    "plot_comparison",
    "plot_meshes",
    "plot_planes",
    "plot_slices",
]

_AXES = {"x": 0, "y": 1, "z": 2}


def _slice_indices(roi: ROI, axis: int, n: int) -> np.ndarray:
    occupied = np.flatnonzero(roi.mask.any(axis=tuple(a for a in range(3) if a != axis)))
    if occupied.size == 0:
        raise ValueError("ROI mask is empty")
    return np.unique(np.linspace(occupied[0], occupied[-1], n).round().astype(int))


def _take(vol: np.ndarray, axis: int, k: int) -> np.ndarray:
    sl = np.take(vol, k, axis=axis)
    return sl.T  # rows = second remaining axis, for imshow(origin="lower")


def _voxel_extent(grid: np.ndarray, axis: int) -> list[float]:
    """imshow extent (mm) along ``axis`` so that pixels are centered on the voxel centers."""
    c = np.moveaxis(grid, axis, 0)[:, 0, 0] * 1e3
    h = (c[1] - c[0]) / 2 if c.size > 1 else 0.5
    return [c.min() - h, c.max() + h]


def plot_slices(
    roi: ROI,
    values: np.ndarray,
    *,
    axis: str = "z",
    n_slices: int = 8,
    cmap: str = "viridis",
    vmin: float | None = None,
    vmax: float | None = None,
    label: str = "",
    title: str = "",
    ncols: int = 4,
):
    """Mosaic of 2D slices through per-point ``values`` (shape (M,)) on the ROI grid.

    Voxels outside the ROI are left blank.
    """
    ax_i = _AXES[axis]
    vol = roi.to_volume(values)
    ks = _slice_indices(roi, ax_i, n_slices)
    coords = (roi.grid_x, roi.grid_y, roi.grid_z)
    other = [a for a in range(3) if a != ax_i]
    ext = []
    for a in other:
        ext += _voxel_extent(coords[a], a)
    vmin = np.nanmin(vol) if vmin is None else vmin
    vmax = np.nanmax(vol) if vmax is None else vmax
    nrows = int(np.ceil(len(ks) / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(2.6 * ncols, 2.6 * nrows), squeeze=False)
    names = "xyz"
    for ax, k in zip(axs.flat, ks, strict=False):
        im = ax.imshow(
            _take(vol, ax_i, k), origin="lower", extent=ext, cmap=cmap, vmin=vmin, vmax=vmax
        )
        pos = np.take(coords[ax_i], k, axis=ax_i).flat[0] * 1e3
        ax.set_title(f"{axis} = {pos:.0f} mm", fontsize=9)
        ax.set_xlabel(f"{names[other[0]]} (mm)", fontsize=8)
        ax.set_ylabel(f"{names[other[1]]} (mm)", fontsize=8)
        ax.tick_params(labelsize=7)
    for ax in list(axs.flat)[len(ks) :]:
        ax.axis("off")
    fig.colorbar(im, ax=axs, shrink=0.8, label=label)
    if title:
        fig.suptitle(title)
    return fig


def plot_comparison(
    roi: ROI,
    B: np.ndarray,
    B_ref: np.ndarray,
    *,
    axis: str = "z",
    n_slices: int = 4,
    names: tuple[str, str] = ("Python", "COMSOL"),
):
    """Side-by-side |B| maps of ``B`` and ``B_ref``, plus the error ``|B - B_ref| / mean|B_ref|``.

    Rows: |B| (``names[0]``), |B| (``names[1]``), error (%). Columns: slices.
    """
    ax_i = _AXES[axis]
    bm, bm_ref = np.linalg.norm(B, axis=1), np.linalg.norm(B_ref, axis=1)
    err = np.linalg.norm(B - B_ref, axis=1) / bm_ref.mean() * 100
    rows = [
        (roi.to_volume(bm * 1e3), f"|B| {names[0]} (mT)", "viridis"),
        (roi.to_volume(bm_ref * 1e3), f"|B| {names[1]} (mT)", "viridis"),
        (roi.to_volume(err), "vector error (% of mean |B|)", "magma"),
    ]
    ks = _slice_indices(roi, ax_i, n_slices)
    coords = (roi.grid_x, roi.grid_y, roi.grid_z)
    other = [a for a in range(3) if a != ax_i]
    ext = []
    for a in other:
        ext += _voxel_extent(coords[a], a)
    vlim = (np.nanmin(rows[1][0]), np.nanmax(rows[1][0]))
    fig, axs = plt.subplots(3, len(ks), figsize=(2.6 * len(ks), 7.8), squeeze=False)
    for r, (vol, lab, cmap) in enumerate(rows):
        lim = vlim if r < 2 else (0, np.nanmax(rows[2][0]))
        for c, k in enumerate(ks):
            ax = axs[r, c]
            im = ax.imshow(
                _take(vol, ax_i, k), origin="lower", extent=ext, cmap=cmap, vmin=lim[0], vmax=lim[1]
            )
            pos = np.take(coords[ax_i], k, axis=ax_i).flat[0] * 1e3
            ax.set_title(f"{axis} = {pos:.0f} mm", fontsize=9)
            ax.tick_params(labelsize=7)
        fig.colorbar(im, ax=axs[r, :], shrink=0.85, label=lab)
    return fig


def plot_blocks_3d(blocks: BlockArray, *, backend: str = "plotly", **kwargs):
    """Interactive 3D view of the blocks, colored by magnetization direction (via magpylib).

    ``backend="plotly"`` gives a rotatable figure in notebooks; ``"matplotlib"`` a static one.
    Extra keyword arguments go to ``magpylib.show``.
    """
    import magpylib as magpy

    from magnetostatic_design.fields import to_magpylib

    col = to_magpylib(blocks)
    return magpy.show(*col.children, backend=backend, return_fig=True, **kwargs)


_PLANES = {"x": ("y", "z"), "y": ("x", "z"), "z": ("x", "y")}


def plot_planes(
    source,
    roi: ROI,
    *,
    blocks: BlockArray | None = None,
    half_width: float = 0.25,
    n: int = 161,
    clip: float = 0.2,
    deviation: float = 0.01,
):
    """|B| on the three coordinate planes through the origin, with the ROI outline.

    Top row: |B| over ``±half_width`` (m), color scale clipped at ``clip`` (T), with the
    centers of blocks within 15 mm of the plane (if ``blocks`` is given). Bottom row:
    zoom on the ROI, showing the deviation of |B| from its mean over the ROI, on a
    ``±deviation`` (fraction) color scale. That is the view in which the design's
    (a)symmetry is visible: the large fields near the magnets dominate the top row.

    ``source`` is anything ``magpylib.getB`` accepts, e.g. ``fields.solve(blocks)``.
    Each plane is drawn with its first remaining axis horizontal: x = 0 shows (y, z),
    y = 0 shows (x, z), z = 0 shows (x, y).
    """
    import magpylib as magpy

    coords = (roi.grid_x, roi.grid_y, roi.grid_z)
    mean = np.linalg.norm(magpy.getB(source, roi.points), axis=1).mean()
    lo = min(float(g.min()) for g in coords)
    hi = max(float(g.max()) for g in coords)
    fig, axs = plt.subplots(2, 3, figsize=(17, 10.5), squeeze=False, layout="constrained")
    for col, (normal, (hname, vname)) in enumerate(_PLANES.items()):
        cut, h, v = _AXES[normal], _AXES[hname], _AXES[vname]
        for row, (a, b) in enumerate([(-half_width, half_width), (lo, hi)]):
            u = np.linspace(a, b, n)
            U, V = np.meshgrid(u, u, indexing="ij")
            pts = np.zeros((U.size, 3))
            pts[:, h], pts[:, v] = U.ravel(), V.ravel()
            bm = np.linalg.norm(magpy.getB(source, pts), axis=1).reshape(U.shape)
            ax = axs[row, col]
            if row == 0:
                im = ax.pcolormesh(
                    U * 1e3, V * 1e3, bm * 1e3, vmin=0, vmax=clip * 1e3, shading="auto"
                )
                lab = "|B| (mT)"
            else:
                dev = (bm / mean - 1) * 100
                im = ax.pcolormesh(
                    U * 1e3,
                    V * 1e3,
                    dev,
                    cmap="RdBu_r",
                    vmin=-deviation * 100,
                    vmax=deviation * 100,
                    shading="auto",
                )
                lab = "|B| / mean - 1 (%)"
            k = int(np.argmin(np.abs(np.moveaxis(coords[cut], cut, 0)[:, 0, 0])))
            sl = [slice(None)] * 3
            sl[cut] = k
            sl = tuple(sl)
            ax.contour(
                coords[h][sl] * 1e3,
                coords[v][sl] * 1e3,
                roi.mask[sl].astype(float),
                [0.5],
                colors="k" if row else "w",
                linewidths=1.5,
            )
            if row == 0 and blocks is not None:
                near = np.abs(blocks.positions[:, cut]) < 0.015
                ax.plot(
                    blocks.positions[near, h] * 1e3,
                    blocks.positions[near, v] * 1e3,
                    "r.",
                    ms=3,
                )
            ax.set_aspect("equal")
            ax.set_xlabel(f"{hname} (mm)")
            ax.set_ylabel(f"{vname} (mm)")
            ax.set_title(f"{normal} = 0 plane" + (" (ROI zoom)" if row else ""))
            fig.colorbar(im, ax=ax, shrink=0.8, label=lab)
    fig.suptitle(
        f"Top: |B| clipped at {clip * 1e3:.0f} mT. Bottom: deviation from the ROI mean "
        f"({mean * 1e3:.2f} mT). Outline: ROI."
    )
    return fig


def plot_meshes(meshes: dict, *, units: str = "mm", height: int = 650):
    """Interactive 3D view (plotly) of triangle meshes.

    ``meshes`` maps a legend name to a ``trimesh.Trimesh`` or to a tuple
    ``(mesh, color, opacity)``. Coordinates are shown in ``units`` ("mm" or "m").
    """
    import plotly.graph_objects as go

    scale = 1e3 if units == "mm" else 1.0
    palette = ["#4c72b0", "#dd8452", "#55a868", "#c44e52", "#8172b3", "#937860"]
    traces = []
    for k, (name, item) in enumerate(meshes.items()):
        mesh, color, opacity = item if isinstance(item, tuple) else (item, None, 1.0)
        v = np.asarray(mesh.vertices) * scale
        f = np.asarray(mesh.faces)
        traces.append(go.Mesh3d(
            x=v[:, 0], y=v[:, 1], z=v[:, 2], i=f[:, 0], j=f[:, 1], k=f[:, 2],
            color=color or palette[k % len(palette)], opacity=opacity, name=name,
            showlegend=True, flatshading=True,
        ))  # fmt: skip
    fig = go.Figure(traces)
    fig.update_layout(
        height=height,
        scene={"aspectmode": "data", "xaxis_title": f"x ({units})",
               "yaxis_title": f"y ({units})", "zaxis_title": f"z ({units})"},
        margin={"l": 0, "r": 0, "t": 30, "b": 0},
    )  # fmt: skip
    return fig


def plot_coil(
    mesh,
    psi: np.ndarray | None = None,
    contours=None,
    *,
    units: str = "mm",
    height: int = 650,
    title: str | None = None,
):
    """Interactive 3D view (plotly) of a coil: surface, stream function and wire paths.

    ``mesh`` is a ``coils.CoilMesh`` (or anything with ``vertices`` and ``faces``);
    ``psi`` colors the surface by the stream function at the vertices; ``contours`` is a
    list of ``coils.Contour`` wire paths, drawn as lines (red where the current runs in
    the path direction of a positive level, blue for negative).
    """
    import plotly.graph_objects as go

    scale = 1e3 if units == "mm" else 1.0
    v = np.asarray(mesh.vertices) * scale
    f = np.asarray(mesh.faces)
    surf = {"x": v[:, 0], "y": v[:, 1], "z": v[:, 2], "i": f[:, 0], "j": f[:, 1], "k": f[:, 2]}
    if psi is None:
        traces = [go.Mesh3d(**surf, color="#c8c8c8", opacity=0.5, name="surface")]
    else:
        traces = [go.Mesh3d(**surf, intensity=np.asarray(psi), colorscale="RdBu_r",
                            opacity=0.9 if contours is None else 0.6, name="ψ",
                            colorbar={"title": "ψ (A)", "len": 0.6})]  # fmt: skip
    for c in contours or []:
        p = np.vstack([c.points, c.points[:1]]) if c.closed else c.points
        p = p * scale
        traces.append(go.Scatter3d(
            x=p[:, 0], y=p[:, 1], z=p[:, 2], mode="lines", showlegend=False,
            line={"color": "#b2182b" if c.level >= 0 else "#2166ac", "width": 4},
        ))  # fmt: skip
    fig = go.Figure(traces)
    fig.update_layout(
        height=height,
        title=title,
        scene={"aspectmode": "data", "xaxis_title": f"x ({units})",
               "yaxis_title": f"y ({units})", "zaxis_title": f"z ({units})"},
        margin={"l": 0, "r": 0, "t": 30 if title else 0, "b": 0},
    )  # fmt: skip
    return fig


def flat_coordinates(points: np.ndarray, mesh=None) -> np.ndarray:
    """2D map of points on a helmet-shaped coil around the origin.

    Polar coordinates around the -x axis: the crown at the center, the opening toward
    the neck at the rim, ``φ = atan2(y, z)`` (+z up the plot, +y to the right). The
    radius is the angle θ from -x (degrees; the map of the MATLAB helmet tools), or,
    with ``mesh``, the distance from the crown along the surface (mm, through the mesh
    edges, as a function of θ), which keeps the cylinder and the flat annulus of Gx at
    their true widths.
    """
    x, y, z = np.asarray(points, float).reshape(-1, 3).T
    phi = np.arctan2(y, z)
    theta = np.arctan2(np.hypot(y, z), -x)
    r = np.degrees(theta) if mesh is None else _arc_from_crown(mesh)(theta)
    return np.column_stack([r * np.sin(phi), r * np.cos(phi)])


def _arc_from_crown(mesh):
    """θ -> distance (mm) from the crown along the mesh edges (monotone in θ)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra

    v = np.asarray(mesh.vertices, float)
    f = np.asarray(mesh.faces)
    e = np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    w = np.linalg.norm(v[e[:, 0]] - v[e[:, 1]], axis=1)
    g = coo_matrix((w, (e[:, 0], e[:, 1])), shape=(len(v), len(v))).tocsr()
    th = np.arctan2(np.hypot(v[:, 1], v[:, 2]), -v[:, 0])
    rho = dijkstra(g, directed=False, indices=int(np.argmin(th)))
    ok = np.isfinite(rho)
    th, rho = th[ok], rho[ok]
    # a smooth monotone fit: the median distance in bins of θ (the raw per-vertex
    # values scatter with the zig-zag of the edge paths, which would show as wiggles)
    edges = np.linspace(th.min(), th.max(), 61)
    k = np.clip(np.digitize(th, edges) - 1, 0, 59)
    t_b, r_b = [th.min()], [0.0]
    for b in range(60):
        if np.any(k == b):
            t_b.append(float(np.median(th[k == b])))
            r_b.append(float(np.median(rho[k == b])))
    t_b, r_b = np.array(t_b), np.maximum.accumulate(np.array(r_b))
    slope = (r_b[-1] - r_b[-2]) / max(t_b[-1] - t_b[-2], 1e-12)
    t_b, r_b = np.append(t_b, np.pi), np.append(r_b, r_b[-1] + slope * (np.pi - t_b[-1]))
    return lambda t: np.interp(t, t_b, r_b) * 1e3


def plot_coil_flat(
    mesh,
    psi: np.ndarray | None = None,
    contours=None,
    *,
    face_values: np.ndarray | None = None,
    ax=None,
    title: str | None = None,
    label: str = "ψ (A)",
    cmap: str = "RdBu_r",
    norm=None,
    wire_color: str = "k",
    linewidth: float = 0.6,
    colorbar: bool = True,
):
    """A coil on the flat map of :func:`flat_coordinates` (matplotlib), radius in mm
    along the surface from the crown.

    ``psi`` colors by vertex values (e.g. the stream function), ``face_values`` by one
    value per triangle (e.g. ``coils.winding_spacing``); ``contours`` are drawn as
    lines. Returns the ``Figure``.
    """
    import matplotlib.tri as mtri

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5.4), layout="constrained")
    else:
        fig = ax.figure
    arc = _arc_from_crown(mesh)

    def flat(p):
        x, y, z = np.asarray(p, float).reshape(-1, 3).T
        phi = np.arctan2(y, z)
        r = arc(np.arctan2(np.hypot(y, z), -x))
        return np.column_stack([r * np.sin(phi), r * np.cos(phi)])

    uv = flat(mesh.vertices)
    tri = mtri.Triangulation(uv[:, 0], uv[:, 1], np.asarray(mesh.faces))
    im = None
    if face_values is not None:
        im = ax.tripcolor(tri, facecolors=np.asarray(face_values), cmap=cmap, norm=norm)
    elif psi is not None:
        if norm is None:
            m = np.abs(psi).max()
            norm = plt.Normalize(-m, m) if cmap == "RdBu_r" else None
        im = ax.tripcolor(tri, np.asarray(psi), shading="gouraud", cmap=cmap, norm=norm)
    else:
        ax.triplot(tri, color="#cccccc", lw=0.3)
    for c in contours or []:
        p = np.vstack([c.points, c.points[:1]]) if c.closed else c.points
        q = flat(p)
        ax.plot(q[:, 0], q[:, 1], color=wire_color, lw=linewidth)
    if im is not None and colorbar:
        fig.colorbar(im, ax=ax, label=label, shrink=0.8)
    ax.set_aspect("equal")
    ax.set(xlabel="toward +y (mm along the surface)", ylabel="toward +z (mm)", title=title)
    return fig
