"""Stream-function coil design (plan steps S5.1 to S5.4)."""

import itertools

import numpy as np
import pytest
import trimesh
from scipy import ndimage

from magnetostatic_design.coils import (
    CoilMesh,
    Contour,
    StreamFunctionDesign,
    annulus_mesh,
    contour_levels,
    current_density,
    decimate,
    field_of_stream_function,
    helmet_coil_mesh,
    isocontours,
    project_radially,
    read_biot,
    resistance_matrix,
    surface_normals,
    tikhonov,
    winding_ribbon,
    winding_solid,
    wire_field,
    write_windings,
)
from magnetostatic_design.geometry import MU0
from magnetostatic_design.io.reference import load_magnet_roi, load_mat

GRAD_DIR = "ExampleScripts/HeadOptimizedGradient"
RF_DIR = "ExampleScripts/HeadOptimizedRFCoil"
GRAD_BIOT = {
    "x": "coilGxBS_Example_200626.biot",
    "y": "coilGy_190614_v04p0.biot",
    "z": "coilGz_190614_v05p0.biot",
}


def _annulus(r_a=0.03, r_b=0.1, n_r=12, n_c=96):
    """Flat annulus at x = 0, faces toward +x, ψ falling linearly from 1 (inner) to 0 (outer)."""
    m = annulus_mesh(0.0, r_a, r_b, n_r, n_c).facing_away_from(np.array([-1.0, 0, 0]))
    r = np.linalg.norm(m.vertices[:, 1:], axis=1)
    psi = (r_b - r) / (r_b - r_a)
    return m, psi


def _on_axis_field(x, r_a, r_b):
    """B_x on the axis of a flat sheet with azimuthal current density K = 1 / (r_b - r_a)."""
    k = 1.0 / (r_b - r_a)

    def f(r):
        return np.arcsinh(r / x) - r / np.sqrt(r**2 + x**2)

    return MU0 * k / 2 * (f(r_b) - f(r_a))


# ------------------------------------------------------------------------------ S5.1


def test_annulus_boundaries_and_basis():
    m, _ = _annulus()
    loops = m.boundary_loops()
    assert [len(lp) for lp in loops] == [96, 96]
    # a constant stream function carries no current
    assert np.abs(current_density(m, np.full(m.n_vertices, 3.0))).max() < 1e-9


def test_current_is_conserved_across_edges():
    """A: the normal component of J is continuous across every interior edge."""
    m, _ = _annulus(n_r=4, n_c=24)
    psi = np.random.default_rng(0).normal(size=m.n_vertices)
    j = current_density(m, psi)
    seen = {}
    for t, f in enumerate(m.faces):
        for i in range(3):
            a, b = sorted((f[i], f[(i + 1) % 3]))
            seen.setdefault((a, b), []).append(t)
    checked = 0
    for (a, b), ts in seen.items():
        if len(ts) != 2:
            continue
        edge = m.vertices[b] - m.vertices[a]
        # in-plane edge normal (the annulus is flat, normal +x)
        nrm = np.cross([1.0, 0, 0], edge)
        flux = [np.dot(j[t], nrm) for t in ts]
        assert flux[0] == pytest.approx(flux[1], abs=1e-9 * np.abs(j).max() * np.linalg.norm(edge))
        checked += 1
    assert checked > 100


@pytest.mark.reference
def test_helmet_mesh_reproduces_gx_mesh(ref_root):
    """R: the generator rebuilds the saved Gx mesh (vertex order, faces and winding)."""
    c = load_mat(f"{GRAD_DIR}/precomp/coil_OptSetupGx_Example_200626.mat", ref_root)["coil"]
    m = helmet_coil_mesh()
    assert m.n_vertices == 3817 and m.n_faces == 7568
    np.testing.assert_allclose(m.vertices, c.listNode, atol=1e-6)  # OBJ stores 6 decimals
    np.testing.assert_array_equal(m.faces, c.listTriangle - 1)
    loops = m.boundary_loops()
    assert len(loops) == 1 and len(loops[0]) == 64
    np.testing.assert_allclose(np.linalg.norm(m.vertices[loops[0], 1:], axis=1), 0.147, atol=1e-6)


@pytest.mark.reference
@pytest.mark.parametrize(("axis", "r_cyl", "r_sph"), [("y", 0.180, 0.195), ("z", 0.183, 0.198)])
def test_helmet_mesh_reproduces_gy_gz_meshes(ref_root, axis, r_cyl, r_sph):
    """R: Gy and Gz meshes (3 and 6 mm further out, no annulus) vs the saved OBJ files."""
    o = CoilMesh.load(ref_root / GRAD_DIR / "mesh" / f"meshG{axis}_Example_200626.obj")
    m = helmet_coil_mesh(r_cyl=r_cyl, r_sph=r_sph, annulus_width=None)
    assert m.n_vertices == o.n_vertices and m.n_faces == o.n_faces
    np.testing.assert_allclose(m.vertices, o.vertices, atol=1e-6)
    np.testing.assert_array_equal(m.faces, o.faces)


def _rf_keep(v):
    return (v[:, 0] < 0.2) & ((v[:, 0] < 0.09346) | (v[:, 2] > -0.03914))


def _rf_mesh(ref_root):
    cad = trimesh.load(
        ref_root / RF_DIR / "mesh_import" / "Helmet_v6p1_RFsurfonly_200119_v02_meter_bin.stl",
        process=False,
    )
    m = helmet_coil_mesh(r_cyl=0.1025, r_sph=0.1025, x_max=0.168, annulus_width=None)
    return project_radially(m, cad, _rf_keep)


@pytest.mark.reference
def test_rf_mesh_on_cad_helmet_reproduces_saved_mesh(ref_root):
    """R: hemisphere-capped cylinder, face cut, moved onto the CAD helmet (genMesh_import_RF)."""
    m = _rf_mesh(ref_root)
    o = CoilMesh.load(ref_root / RF_DIR / "mesh" / "mesh_interp_200119_v01.obj")
    assert m.n_vertices == o.n_vertices == 3233 and m.n_faces == o.n_faces == 6374
    np.testing.assert_allclose(m.vertices, o.vertices, atol=1e-6)
    np.testing.assert_array_equal(m.faces, o.faces)


def test_project_radially_onto_a_sphere():
    """A: projecting onto points of a sphere puts every vertex on it, keeping directions."""
    m = helmet_coil_mesh(r_cyl=0.1, r_sph=0.1, x_max=0.15, n_circ=32, annulus_width=None)
    rng = np.random.default_rng(1)
    u = rng.normal(size=(20000, 3))
    sphere = 0.12 * u / np.linalg.norm(u, axis=1, keepdims=True)
    keep = lambda v: v[:, 0] < 0.05  # noqa: E731
    p = project_radially(m, sphere, keep)
    kept = m.vertices[keep(m.vertices)]
    assert p.n_vertices <= len(kept) and p.n_vertices > 0.9 * len(kept)
    np.testing.assert_allclose(np.linalg.norm(p.vertices, axis=1), 0.12, rtol=2e-3)
    d0 = kept / np.linalg.norm(kept, axis=1, keepdims=True)
    d1 = p.vertices / np.linalg.norm(p.vertices, axis=1, keepdims=True)
    assert np.abs(d1[:, None] - d0[None]).sum(axis=2).min(axis=1).max() < 1e-12


def test_read_biot(tmp_path):
    """The BiotSavart wire format written by the MATLAB scripts."""
    f = tmp_path / "w.biot"
    f.write_text(
        "Info {BiotSavart 4.1 data file}\n\nWire {\nname {Wire 1}\npath {\n"
        "start 0 0 0\ngoto 1 0 0\ngoto 1 1 0\ngoto 0 0 0\n}\n}\n"
        "Wire {\nname {Wire 2}\npath {\nstart 0 0 1\ngoto 0 0 2\n}\n}\n"
    )
    a, b = read_biot(f)
    assert a.closed and len(a.points) == 3 and a.length == pytest.approx(2 + np.sqrt(2))
    assert not b.closed and b.length == pytest.approx(1.0)


def test_mesh_io_roundtrip(tmp_path):
    m = helmet_coil_mesh(n_circ=16, annulus_width=None)
    for ext in ("obj", "stl"):
        m2 = CoilMesh.load(m.save(tmp_path / f"m.{ext}"))
        assert m2.n_faces == m.n_faces and m2.n_vertices == m.n_vertices
        assert m2.areas.sum() == pytest.approx(m.areas.sum(), rel=1e-6)


def test_remove_vertices_cuts_a_hole_in_the_rf_former():
    """The RF former: a hemisphere-capped cylinder with the face opening removed."""
    m = helmet_coil_mesh(r_cyl=0.1, r_sph=0.1, x_max=0.15, n_circ=32, annulus_width=None)
    assert [len(loop) for loop in m.boundary_loops()] == [32]
    v = m.vertices
    cut = (v[:, 0] >= 0.09) & (v[:, 2] <= -0.04)
    m2 = m.remove_vertices(cut)
    assert m2.n_vertices == m.n_vertices - cut.sum()
    assert m2.faces.max() == m2.n_vertices - 1
    assert len(m2.faces) == (~cut[m.faces].any(axis=1)).sum()
    # the cut reaches the rim, so the single boundary loop grows
    loops = m2.boundary_loops()
    assert len(loops) == 1 and len(loops[0]) > 32
    np.testing.assert_allclose(m2.vertices, v[~cut])


# ------------------------------------------------------------------------------ S5.2


def test_field_of_uniform_sheet_matches_analytic():
    """A: on-axis field of a flat annulus with uniform azimuthal current."""
    r_a, r_b = 0.03, 0.1
    m, psi = _annulus(r_a, r_b, n_r=16, n_c=128)
    x = np.array([0.04, 0.06, 0.1, 0.15])
    pts = np.column_stack([x, np.zeros(4), np.zeros(4)])
    b = field_of_stream_function(m, psi, pts)
    want = _on_axis_field(x, r_a, r_b)
    np.testing.assert_allclose(b[:, 0], want, rtol=2e-3)
    assert np.abs(b[:, 1:]).max() < 1e-3 * np.abs(want).max()


def test_resistance_of_uniform_sheet():
    """A: P = rho / t * K^2 * area for a uniform current sheet."""
    r_a, r_b = 0.03, 0.1
    m, psi = _annulus(r_a, r_b, n_r=16, n_c=128)
    rho, t = 1.68e-8, 1e-3
    p = psi @ (resistance_matrix(m, rho, t) @ psi)
    want = rho / t * (1 / (r_b - r_a)) ** 2 * np.pi * (r_b**2 - r_a**2)
    assert p == pytest.approx(want, rel=5e-3)


def test_tikhonov_forms():
    rng = np.random.default_rng(1)
    a, b = rng.normal(size=(40, 25)), rng.normal(size=40)
    lam = 0.3
    x = tikhonov(a, b, lam)
    want = np.linalg.solve(a.T @ a + lam**2 * np.eye(25), a.T @ b)
    np.testing.assert_allclose(x, want, rtol=1e-10)
    np.testing.assert_allclose(tikhonov(a, b, lam, penalty=np.eye(25)), want, rtol=1e-10)


def gradient_targets(ref_root, shift: int = 3):
    """Target points of ``OptSetupGx``: the boundary of the ROI volume swept along x."""
    r = load_magnet_roi(ref_root)
    v = r.roi_volume
    m = v | np.roll(v, shift, 0) | np.roll(v, 2 * shift, 0)
    b = m & ~ndimage.binary_erosion(m, np.ones((3, 3, 3)), border_value=1)
    return np.column_stack(
        [g.ravel(order="F")[b.ravel(order="F")] for g in (r.grid_x, r.grid_y, r.grid_z)]
    )


@pytest.fixture(scope="module")
def gx(ref_root):
    pts = gradient_targets(ref_root)
    c = load_mat(f"{GRAD_DIR}/precomp/coil_OptSetupGx_Example_200626.mat", ref_root)["coil"]
    saved = load_mat(f"{GRAD_DIR}/optresults/Gx_coil_red_Example_200626.mat", ref_root)["coil_red"]
    np.testing.assert_allclose(pts[:, 0] * 5e-4, c.btarget, atol=1e-15)
    mesh = CoilMesh(saved.listNode, saved.listTriangle - 1)  # node-sorted copy of the mesh
    d = StreamFunctionDesign(mesh, pts, c.btarget, "z")
    return d, d.solve(1e-6), saved.s


@pytest.mark.slow
@pytest.mark.reference
def test_gx_design_reproduces_saved_stream_function(gx):
    """R: designing Gx with the saved setup reproduces ``Gx_coil_red_Example_200626.mat``."""
    d, psi, saved = gx
    assert np.corrcoef(psi, saved)[0, 1] > 0.999_999
    assert np.linalg.norm(psi - saved) / np.linalg.norm(saved) < 1e-3
    bz = d.field(psi)[:, 2]
    assert np.linalg.norm(bz - d.target) / np.linalg.norm(d.target) == pytest.approx(
        0.1346, abs=1e-3
    )


# ------------------------------------------------------------------------------ S5.3


def test_contours_of_radial_stream_function_are_circles():
    r_a, r_b = 0.03, 0.1
    m, psi = _annulus(r_a, r_b, n_r=10, n_c=64)
    levels = contour_levels(psi, 5)
    np.testing.assert_allclose(np.diff(levels), 1 / 6)
    cs = isocontours(m, psi, levels)
    assert len(cs) == 5 and all(c.closed for c in cs)
    for c in cs:
        r = np.linalg.norm(c.points[:, 1:], axis=1)
        r_want = r_b - c.level * (r_b - r_a)
        np.testing.assert_allclose(r, r_want, rtol=2e-3)  # chords of the 64-gon
        assert c.length == pytest.approx(2 * np.pi * r_want, rel=2e-3)


def test_wire_field_matches_sheet_field():
    """C: wires on 20 contour levels, each carrying the level step, vs the continuous sheet."""
    r_a, r_b = 0.03, 0.1
    m, psi = _annulus(r_a, r_b, n_r=20, n_c=128)
    pts = np.column_stack([np.linspace(0.05, 0.15, 5), np.full(5, 0.01), np.zeros(5)])
    bs = field_of_stream_function(m, psi, pts)
    err = {}
    for mode in ("centered", "matlab"):
        levels = contour_levels(psi, 20, mode)
        bw = wire_field(isocontours(m, psi, levels), levels[1] - levels[0], pts)
        err[mode] = np.linalg.norm(bw - bs) / np.linalg.norm(bs)
    assert err["centered"] < 2e-3
    # MATLAB's levels leave out the current of the outermost half steps (1/21 of it)
    assert 0.02 < err["matlab"] < 1 / 21
    # a single point still gives a (1, 3) array
    one = wire_field(isocontours(m, psi, levels), 1.0, pts[0])
    assert one.shape == (1, 3)


def test_decimate():
    t = np.linspace(0, 2 * np.pi, 400, endpoint=False)
    c = Contour(np.column_stack([np.zeros_like(t), 0.1 * np.cos(t), 0.1 * np.sin(t)]), 1.0, True)
    d = decimate(c, dist_tol=7e-3)
    seg = np.linalg.norm(np.diff(d.points, axis=0), axis=1)
    assert seg.min() >= 7e-3 - 1e-12 and len(d.points) < 100
    assert d.length == pytest.approx(c.length, rel=5e-3)
    tiny = Contour(c.points * 0.01, 1.0, True)
    assert len(decimate(tiny).points) == 4


@pytest.mark.slow
@pytest.mark.reference
def test_gx_contours_and_wires(gx, ref_root):
    """R/C: Gx wire length vs the saved contours; wire field vs stream-function field."""
    d, psi, _ = gx
    saved = load_mat(f"{GRAD_DIR}/optresults/cont_Gx_all_Example_200626.mat", ref_root)
    saved_len = sum(
        np.linalg.norm(np.diff(c.T, axis=0), axis=1).sum() for c in saved["cont_Gx_all"]
    )
    levels = contour_levels(psi, 30)
    cs = isocontours(d.mesh, psi, levels)
    total = sum(c.length for c in cs)
    assert total == pytest.approx(saved_len, rel=5e-3)  # 41.67 m
    wires = [decimate(c) for c in cs]
    bw = wire_field(wires, levels[1] - levels[0], d.points)[:, 2]
    bs = d.field(psi)[:, 2]
    assert np.linalg.norm(bw - bs) / np.linalg.norm(bs) < 1e-2


@pytest.mark.slow
@pytest.mark.reference
def test_gx_wires_match_saved_matlab_wires(gx, ref_root):
    """R: Gx wires vs the saved MATLAB wires (BSfiles): efficiency and centerlines."""
    from scipy.spatial import cKDTree

    d, psi, _ = gx
    wires = [decimate(c) for c in isocontours(d.mesh, psi, contour_levels(psi, 30))]
    saved = read_biot(ref_root / GRAD_DIR / "BSfiles" / GRAD_BIOT["x"])
    assert len(saved) == 87

    def eff(paths):
        b = wire_field(paths, 1.0, np.array([[-5e-3, 0, 0], [5e-3, 0, 0]]))[:, 2]
        return (b[1] - b[0]) / 1e-2

    # the saved file runs the current the other way round
    assert abs(eff(wires)) == pytest.approx(abs(eff(saved)), rel=5e-3)  # 0.292 mT/m/A
    dense = []
    for c in wires:
        p = np.vstack([c.points, c.points[:1]])
        for a, b in itertools.pairwise(p):
            n = max(2, int(np.linalg.norm(b - a) / 2e-4))
            dense.append(a + np.linspace(0, 1, n)[:, None] * (b - a))
    dist = cKDTree(np.vstack(dense)).query(np.vstack([w.points for w in saved]))[0]
    assert np.median(dist) < 0.5e-3 and np.percentile(dist, 95) < 2e-3  # 0.16 / 1.2 mm


@pytest.mark.slow
@pytest.mark.reference
@pytest.mark.parametrize(("axis", "r_cyl", "r_sph"), [("y", 0.180, 0.195), ("z", 0.183, 0.198)])
def test_gy_gz_designs_reproduce_saved_stream_functions(ref_root, axis, r_cyl, r_sph):
    """R: Gy and Gz (targets swept by 2 voxels) vs the saved MATLAB stream functions."""
    saved = load_mat(f"{GRAD_DIR}/optresults/G{axis}_coil_red_Example_200626.mat", ref_root)
    saved = saved["coil_red"]
    pts = gradient_targets(ref_root, shift=2)
    mesh = CoilMesh(saved.listNode, saved.listTriangle - 1)
    d = StreamFunctionDesign(mesh, pts, 5e-4 * pts[:, "xyz".index(axis)], "z")
    psi = d.solve(1e-6)
    assert np.linalg.norm(psi - saved.s) / np.linalg.norm(saved.s) < 5e-4  # about 1e-4


@pytest.mark.slow
@pytest.mark.reference
def test_rf_design_matches_saved_stream_function(ref_root):
    """R: the RF coil (B_y target, λ = 6e-6) vs the saved MATLAB stream function.

    Agreement is 3.4% (correlation 0.9995), not the 1e-4 of the gradient coils; the
    target points, mesh and boundary match exactly (docs/mismatches.md, M7).
    """
    saved = load_mat(f"{RF_DIR}/optresults/coil_red_RFLR_Example_200626.mat", ref_root)
    saved = saved["coil_red"]
    setup = load_mat(f"{RF_DIR}/precomp/OptSetupRFLR_Example_200626.mat", ref_root)
    mesh = CoilMesh(saved.listNode, saved.listTriangle - 1)
    d = StreamFunctionDesign(mesh, setup["rk"], setup["Btarg"], "y")
    psi = d.solve(setup["reg"])
    assert np.linalg.norm(psi - saved.s) / np.linalg.norm(saved.s) < 0.05
    assert np.corrcoef(psi, saved.s)[0, 1] > 0.999


# ------------------------------------------------------------------------------ S5.4


def test_winding_solids_are_watertight():
    t = np.linspace(0, 2 * np.pi, 60, endpoint=False)
    r = 0.1
    pts = np.column_stack([np.zeros_like(t), r * np.cos(t), r * np.sin(t)])
    c = Contour(pts, 1.0, True)
    normals = np.column_stack([np.zeros_like(t), np.cos(t), np.sin(t)])  # radial: a cylinder
    w, depth = 2e-3, 5e-3
    s = winding_solid(c, normals, w, depth)
    assert s.is_watertight and s.volume > 0
    # a rectangular ring of cross-section w x depth, mean radius r + depth / 2
    assert s.volume == pytest.approx(2 * np.pi * (r + depth / 2) * w * depth, rel=5e-3)
    rib = winding_ribbon(c, normals, w)
    assert rib.area == pytest.approx(c.length * w, rel=5e-3)
    # open path: capped ends
    o = winding_solid(Contour(pts[:20], 1.0, False), normals[:20], w, depth)
    assert o.is_watertight and o.volume > 0


def test_write_windings_on_a_mesh(tmp_path, monkeypatch):
    """The full export on a real coil mesh, without the optional rtree package."""
    import sys

    monkeypatch.setitem(sys.modules, "rtree", None)  # import rtree now raises ImportError
    m, psi = _annulus(n_r=10, n_c=64)
    cs = isocontours(m, psi, contour_levels(psi, 4))
    # nearest-face normals on the flat annulus all point along +x
    n = surface_normals(m, np.vstack([c.points for c in cs]))
    np.testing.assert_allclose(n, np.tile([1.0, 0, 0], (len(n), 1)), atol=1e-12)
    out = write_windings(m, cs, tmp_path, "A", width=2e-3, depth=5e-3)
    assert out["summary"]["windings"] == 4 and out["summary"]["all_watertight"]
    assert out["paths"]["solids"].exists() and out["paths"]["ribbons"].exists()
    assert len(list(out["paths"]["per_winding"].glob("A_*.stl"))) == 4
