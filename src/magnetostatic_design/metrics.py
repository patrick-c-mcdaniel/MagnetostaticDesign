"""Field-quality metrics over a set of ROI points.

``B`` is always an (M, 3) array of flux-density vectors (T) at the ROI points.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "field_magnitude",
    "inhomogeneity_range",
    "inhomogeneity_std",
    "mean_field",
    "relative_rmse",
    "summarize",
]


def field_magnitude(B: np.ndarray) -> np.ndarray:
    """|B| at each point, T."""
    return np.linalg.norm(np.asarray(B), axis=-1)


def mean_field(B: np.ndarray) -> float:
    """Mean |B| over the points, T."""
    return float(field_magnitude(B).mean())


def inhomogeneity_range(B: np.ndarray) -> float:
    """``(max|B| - min|B|) / mean|B|`` (dimensionless; multiply by 1e6 for ppm).

    This is the cost function used for the thesis magnet designs.
    """
    bm = field_magnitude(B)
    return float(np.ptp(bm) / bm.mean())


def inhomogeneity_std(B: np.ndarray) -> float:
    """``std|B| / mean|B|`` (dimensionless)."""
    bm = field_magnitude(B)
    return float(bm.std() / bm.mean())


def relative_rmse(B: np.ndarray, B_ref: np.ndarray) -> float:
    """Relative vector RMSE ``sqrt(sum|B - B_ref|^2 / sum|B_ref|^2)``.

    This is the project's accuracy metric (``docs/02_requirements.md``, D9).
    """
    B, B_ref = np.asarray(B), np.asarray(B_ref)
    if B.shape != B_ref.shape:
        raise ValueError(f"shape mismatch: {B.shape} vs {B_ref.shape}")
    return float(np.sqrt(np.sum((B - B_ref) ** 2) / np.sum(B_ref**2)))


def summarize(B: np.ndarray, B_ref: np.ndarray | None = None) -> dict[str, float]:
    """Common metrics as a dict (fields in mT, inhomogeneity in ppm, RMSE in %)."""
    out = {
        "mean_B_mT": mean_field(B) * 1e3,
        "min_B_mT": float(field_magnitude(B).min()) * 1e3,
        "max_B_mT": float(field_magnitude(B).max()) * 1e3,
        "range_over_mean_ppm": inhomogeneity_range(B) * 1e6,
        "std_over_mean_ppm": inhomogeneity_std(B) * 1e6,
    }
    if B_ref is not None:
        out["relative_rmse_percent"] = relative_rmse(B, B_ref) * 100
    return out
