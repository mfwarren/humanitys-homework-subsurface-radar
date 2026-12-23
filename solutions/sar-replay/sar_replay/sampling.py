"""Interpolation tests restricted to independently computed midpoint profiles."""

import numpy as np
from scipy.interpolate import RegularGridInterpolator


def layout():
    axis = np.arange(-6, 6.01, 0.25)
    i, j = np.indices((len(axis), len(axis)))
    direct = (i % 2 == 0) & (j % 2 == 0)
    centre = (abs(axis[i]) <= 2) & (abs(axis[j]) <= 2)
    check = centre & ~direct
    return axis, direct, check


def interpolate(a):
    axis, direct, _ = layout()
    f = RegularGridInterpolator((axis[::2], axis[::2]), a)
    return f(np.stack(np.meshgrid(axis, axis, indexing="ij"), axis=-1))


def compare(direct, estimated, mask):
    # Presets match the browser's floor-index order statistic on the direct field.
    # Use one absolute threshold for both volumes, including in the coarse check.
    values = np.sort(direct.ravel())
    actual, predicted = direct[mask], estimated[mask]
    scores = {}
    for pct in [95, 99]:
        cutoff = max(0.0, float(values[int((len(values) - 1) * pct / 100)]))
        d = (actual >= cutoff) & (actual > 0)
        e = (predicted >= cutoff) & (predicted > 0)
        both, either = int((d & e).sum()), int((d | e).sum())
        scores[f"top_{100 - pct}pct"] = dict(
            cutoff_pct=100 * cutoff,
            direct=int(d.sum()),
            estimated=int(e.sum()),
            intersection=both,
            union=either,
            iou=both / either if either else None,
        )
    return dict(
        positions=len(actual),
        bins=actual.shape[1],
        correlation=float(np.corrcoef(actual.ravel(), predicted.ravel())[0, 1]),
        mae_pp=100 * float(np.mean(np.abs(actual.astype(float) - predicted))),
        **scores,
    )
