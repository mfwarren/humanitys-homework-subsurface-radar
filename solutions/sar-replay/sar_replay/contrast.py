"""Test both tails within each model plane, retaining ties at the boundary."""

import numpy as np
from scipy.stats import rankdata


def contrasted(field, mask):
    """Inside and outside mean on matched planes, in percentage points."""
    count = mask.sum((0, 1))
    total = field.shape[0] * field.shape[1]
    u = (field * mask).sum((0, 1), dtype=float)
    v = field.sum((0, 1), dtype=float) - u
    a = u.sum() * 100 / count.sum()
    b = (v * count / (total - count)).sum() * 100 / count.sum()
    return dict(inside=float(a), outside=float(b), delta=float(a - b))


def tails(field, pct):
    v = field.reshape(-1, field.shape[-1])
    ordered = np.sort(v, axis=0)
    k = int(np.ceil(len(v) * pct / 100))
    return dict(high=field >= ordered[-k], low=field <= ordered[k - 1])


def shift(mask, columns, down=0):
    r, c, k = np.where(mask)
    if (c + columns).min() < 0 or (c + columns).max() >= mask.shape[1]:
        raise ValueError("Horizontal shift would wrap around the grid")
    if (k + down).min() < 0 or (k + down).max() >= mask.shape[2]:
        raise ValueError("Vertical shift would wrap around the grid")
    return np.roll(mask, (columns, down), axis=(1, 2))


def assess(fit, mask, site):
    v = fit.reshape(-1, fit.shape[-1])
    ranks = ((rankdata(v, axis=0) - 0.5) / len(v)).reshape(fit.shape)
    out = dict(cells=int(mask.sum()), percentile=contrasted(ranks, mask), tails={})
    for share in (5, 10, 20):
        row = {}
        for mode, m in tails(fit, share).items():
            res = contrasted(m, mask)
            checks = [contrasted(m, shift(mask, j))["delta"] for j in range(-3, 4)]
            res.update(
                visible=int(m.sum()),
                hits=int(m[mask].sum()),
                column_shifts_pp=checks,
                rank=1 + sum(s > res["delta"] for s in checks),
            )
            row[mode] = res
        out["tails"][str(share)] = row
    if site != "shaft":
        footprint = np.broadcast_to(mask.any(2, keepdims=True), mask.shape)
        out["footprint"] = contrasted(ranks, footprint)
        out["vertical"] = {
            str(d): contrasted(ranks, shift(mask, 0, 2 * d))["delta"]
            for d in (range(-4, 5) if site == "cave" else range(-3, 11))
        }
    return out
