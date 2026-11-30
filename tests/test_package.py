"""Smoke tests for the package scaffold."""

import importlib.metadata

import magnetostatic_design


def test_version_matches_metadata() -> None:
    assert magnetostatic_design.__version__ == importlib.metadata.version("magnetostatic-design")


def test_core_dependencies_import() -> None:
    import magpylib
    import magpylib_material_response
    import numpy
    import scipy

    assert magpylib.__version__.startswith("6.")
    assert magpylib_material_response.__version__.startswith("0.16")
    assert numpy and scipy
