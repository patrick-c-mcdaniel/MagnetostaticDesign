"""Shared pytest fixtures."""

from pathlib import Path

import pytest

from magnetostatic_design.io.reference import ReferenceDataNotFoundError, reference_root


@pytest.fixture(scope="session")
def ref_root() -> Path:
    """Path of the MATLAB reference folder; skips the test if it isn't available."""
    try:
        return reference_root()
    except ReferenceDataNotFoundError as exc:
        pytest.skip(str(exc))
