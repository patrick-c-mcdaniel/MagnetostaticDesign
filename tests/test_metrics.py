"""Tests for field-quality metrics (plan step S1.4)."""

import numpy as np
import pytest

from magnetostatic_design import metrics


def test_uniform_field():
    B = np.tile([0.0, 0.0, 0.07], (10, 1))
    assert metrics.mean_field(B) == pytest.approx(0.07)
    assert metrics.inhomogeneity_range(B) == pytest.approx(0, abs=1e-12)
    assert metrics.inhomogeneity_std(B) == pytest.approx(0, abs=1e-12)
    assert metrics.relative_rmse(B, B) == 0


def test_known_values():
    B = np.array([[0, 0, 0.9], [0, 0, 1.1], [0, 1.0, 0]])
    assert metrics.mean_field(B) == pytest.approx(1.0)
    assert metrics.inhomogeneity_range(B) == pytest.approx(0.2)
    ref = np.array([[0, 0, 1.0], [0, 0, 1.0], [0, 1.0, 0]])
    assert metrics.relative_rmse(B, ref) == pytest.approx(np.sqrt(0.02 / 3))
    s = metrics.summarize(B, ref)
    assert s["range_over_mean_ppm"] == pytest.approx(2e5)
    assert "relative_rmse_percent" in s


def test_shape_mismatch():
    with pytest.raises(ValueError):
        metrics.relative_rmse(np.zeros((2, 3)), np.zeros((3, 3)))
