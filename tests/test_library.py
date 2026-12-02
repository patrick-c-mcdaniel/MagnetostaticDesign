"""Single-block multipole library (plan step S2.3)."""

import magpylib as magpy
import numpy as np
import pytest

from magnetostatic_design import multipole as mp
from magnetostatic_design.geometry import MU0, Material
from magnetostatic_design.library import BlockLibrary, solve_block_moments

INCH = 0.0254


def test_analytic_library_matches_uniform_cuboid():
    lib = BlockLibrary.analytic()
    ys = np.array([0.0, 0.005, 0.0127, INCH])
    q = lib.moments(ys)
    assert all(np.all(qq[0] == 0) for qq in q)  # zero-size block has no moments
    for k, y in enumerate(ys[1:], start=1):
        ref = mp.uniform_cuboid_moments([[INCH, y, INCH]], [[0, 0, 1.42 / MU0]], 5)
        for l in range(6):
            np.testing.assert_allclose(q[l][k], ref[l], atol=1e-14)


def test_matlab_library_reproduces_bcomp135_terms(ref_root):
    """analytic + pf_1p05 polynomials, as Bcomp135_Mred.m assembles them."""
    from magnetostatic_design.io.reference import load_block_correction_coefficients

    pf = load_block_correction_coefficients(root=ref_root)
    lib = BlockLibrary.from_matlab(pf)
    ys = np.array([0.003, 0.0127, 0.02])
    q, a = lib.moments(ys), BlockLibrary.analytic().moments(ys)
    corr = pf.evaluate(ys)
    for i, (l, m) in enumerate(pf.terms):
        np.testing.assert_allclose(q[l][:, m + l] - a[l][:, m + l], corr[i], rtol=1e-12)
    # M1: MATLAB scales the dipole magnitude: Mm + M1off
    np.testing.assert_allclose(q[1][:, 1], 1.42 / MU0 * INCH**2 * ys + corr[0], rtol=1e-12)


def test_no_susceptibility_gives_analytic_moments():
    mat = Material(remanence=1.42, mu_r=1.0)
    q = solve_block_moments((INCH, 0.01, INCH), mat, cells=64)
    ref = mp.uniform_cuboid_moments([[INCH, 0.01, INCH]], [[0, 0, 1.42 / MU0]], 5)
    for l in (1, 3, 5):
        np.testing.assert_allclose(q[l], ref[l], atol=1e-10 * np.abs(ref[l]).max())


def test_solved_block_multipoles_match_its_field():
    """C: the multipole field of a solved block equals magpylib's field of the solved cells."""
    import magpylib_material_response as mmr
    from magpylib_material_response.meshing import mesh_Cuboid

    mmr.disable_logging()
    mat = Material()
    dims = (INCH, 0.0127, INCH)
    block = magpy.magnet.Cuboid(polarization=(0, 0, mat.remanence), dimension=dims)
    block.susceptibility = mat.susceptibility
    col = mmr.solve_cells(magpy.Collection(mesh_Cuboid(block, target_elems=216)))
    q = solve_block_moments(dims, mat, cells=216)
    rng = np.random.default_rng(3)
    d = rng.normal(size=(200, 3))
    pts = d / np.linalg.norm(d, axis=1)[:, None] * 0.08
    b = mp.multipole_field(pts, np.zeros((1, 3)), {l: q[l][None] for l in (1, 3, 5)})
    ref = col.getB(pts)
    assert np.linalg.norm(b - ref) / np.linalg.norm(ref) < 2e-5


def test_save_load_roundtrip(tmp_path):
    lib = BlockLibrary.build(y_sizes=np.linspace(0.005, INCH, 6), cells=27, degree=3)
    lib.save(tmp_path / "lib.npz")
    back = BlockLibrary.load(tmp_path / "lib.npz")
    ys = np.linspace(0, INCH, 7)
    for a, b in zip(lib.moments(ys), back.moments(ys), strict=True):
        np.testing.assert_array_equal(a, b)
    assert back.source == lib.source and back.material == lib.material


def test_comsol_post_processing_explains_pf_corrections(ref_root):
    """R: keeping only the axial charge -dMz/dz (as procComsol_all_190311_Mz.m does)
    reproduces every pf_1p05_* correction; the full moments differ (mismatches M3)."""
    from magnetostatic_design.io.reference import load_block_correction_coefficients

    pf = load_block_correction_coefficients(root=ref_root)
    ana = BlockLibrary.analytic()
    ys = np.linspace(0.001, INCH, 30)
    scale = {(l, m): np.abs(ana.moments(ys)[l][:, m + l]).max() for l, m in pf.terms}
    for y in (0.00635, 0.019):
        a = ana.moments([y])
        axial = solve_block_moments((INCH, y, INCH), Material(), cells=1000, axial_charge_only=True)
        full = solve_block_moments((INCH, y, INCH), Material(), cells=1000)
        corr = pf.evaluate(y)
        for i, (l, m) in enumerate(pf.terms):
            k, s = m + l, scale[(l, m)]
            assert abs(axial[l][k] - a[l][0, k] - corr[i]) < 2e-3 * s
        assert abs(full[3][3] - axial[3][3]) > 3e-3 * scale[(3, 0)]  # the transverse part matters


def test_full_moments_describe_the_field_better_than_axial_only():
    """C: exact moments of a solved block predict its field 10x better than axial-only ones."""
    import magpylib_material_response as mmr
    from magpylib_material_response.meshing import mesh_Cuboid

    mmr.disable_logging()
    mat, dims = Material(), (INCH, 0.0127, INCH)
    block = magpy.magnet.Cuboid(polarization=(0, 0, mat.remanence), dimension=dims)
    block.susceptibility = mat.susceptibility
    col = mmr.solve_cells(magpy.Collection(mesh_Cuboid(block, target_elems=1000)))
    d = np.random.default_rng(5).normal(size=(200, 3))
    pts = d / np.linalg.norm(d, axis=1)[:, None] * 0.08
    ref = col.getB(pts)

    def err(q):
        b = mp.multipole_field(pts, np.zeros((1, 3)), {l: q[l][None] for l in (1, 3, 5)})
        return np.linalg.norm(b - ref) / np.linalg.norm(ref)

    full = err(solve_block_moments(dims, mat, cells=1000))
    axial = err(solve_block_moments(dims, mat, cells=1000, axial_charge_only=True))
    assert full < 3e-5 and axial > 5 * full


@pytest.mark.slow
def test_python_library_vs_comsol_corrections(ref_root):
    """R: self-demagnetization corrections vs the COMSOL-fitted pf_1p05_* (see mismatches M3).

    The dipole correction agrees to < 0.1% of itself. The degree-3/5 corrections differ by
    up to 4.4% of the analytic term (L3M0), because the COMSOL post-processing kept only
    the axial charge (see the test above).
    """
    from magnetostatic_design.io.reference import load_block_correction_coefficients

    pf = load_block_correction_coefficients(root=ref_root)
    py = BlockLibrary.build(cells=1000)
    mat = BlockLibrary.from_matlab(pf)
    ana = BlockLibrary.analytic()
    ys = np.linspace(INCH / 20, INCH, 20)
    qp, qm, qa = py.moments(ys), mat.moments(ys), ana.moments(ys)
    c_py = qp[1][:, 1] - qa[1][:, 1]
    c_ms = qm[1][:, 1] - qa[1][:, 1]
    np.testing.assert_allclose(c_py, c_ms, rtol=2e-3, atol=1e-3 * np.abs(c_ms).max())
    for l, m in pf.terms[1:]:
        scale = np.abs(qa[l][:, m + l]).max()
        assert np.abs(qp[l][:, m + l] - qm[l][:, m + l]).max() < 0.05 * scale
