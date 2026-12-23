"""Full-aperture two-axis harmonic regression for measured Doppler shifts.

The independent variable is the Doppler pair index. Neither the regression
nor the reducers below use the survey geometry, target slot or target depth.
"""

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view


def _basis(t, linear):
    cols = [np.ones_like(t)]
    if linear:
        cols.append(t)
    return np.column_stack(cols)


def _parts(t, phase, tracks, linear):
    """Return normal equations, removing nuisance columns on this subset."""
    nuisance = _basis(t, linear)
    inverse = np.linalg.pinv(nuisance)
    x = np.stack((np.cos(phase), np.sin(phase)), axis=2)
    y = tracks.reshape(len(t), -1)
    # Fit nuisance terms jointly with the wave by orthogonal projection.
    proj = inverse @ x.transpose(1, 0, 2).reshape(len(t), -1)
    xr = x - (nuisance @ proj).reshape(len(t), -1, 2).transpose(1, 0, 2)
    yr = y - nuisance @ (inverse @ y)
    gram = xr.transpose(0, 2, 1) @ xr
    rhs = (xr.transpose(0, 2, 1) @ yr).reshape(len(x), 2, -1, 2)
    energy = np.square(yr).reshape(len(t), -1, 2).sum(axis=(0, 2))
    # Ignore only numerical noise after removing exact offsets and trends.
    floor = 1e-24 * np.square(tracks).sum(axis=(0, 2))
    energy = np.where(energy > floor, energy, 0.0)
    return gram, rhs, energy


def _solve(gram, rhs):
    return (np.linalg.pinv(gram, hermitian=True) @ rhs.reshape(len(gram), 2, -1)).reshape(rhs.shape)


def _fraction(gain, energy):
    # A constant trace has no estimable wave energy.
    return np.divide(gain, energy, out=np.zeros_like(gain), where=energy > 0)


def harmonic(tracks, steps, z, linear=False):
    """Return full and cross-block scores for [position,pair,variant,axis].

    Block transfer tests phase/amplitude stability at fixed frequency.
    Nuisance offsets are projected out separately within each test split.
    Adjacent pair spectra overlap, so the splits are not independent samples.
    """
    tracks = np.asarray(tracks, dtype=float)
    if tracks.ndim != 4 or tracks.shape[-1] != 2 or len(steps) != len(tracks):
        raise ValueError("Expected positions × pairs × variants × 2")
    n = tracks.shape[1]
    if n % 9 or n < 36 or not np.isfinite(tracks).all():
        raise ValueError("Need nine equal finite blocks")
    t = np.arange(n) - (n - 1) / 2
    odd = np.arange(n) // (n // 9) % 2 == 1
    full, transfer = [], []
    for step, y in zip(steps, tracks, strict=True):
        phase = np.outer(z * step, t)
        g, r, e = _parts(t, phase, y, linear)
        beta = _solve(g, r)
        full.append(_fraction((r * beta).sum(axis=(1, 3)), e))
        parts = [_parts(t[sel], phase[:, sel], y[sel], linear) for sel in (odd, ~odd)]
        gain = np.zeros_like(full[-1])
        for train, test in ((0, 1), (1, 0)):
            b = _solve(*parts[train][:2])
            gram, rhs = parts[test][:2]
            projected = (gram @ b.reshape(len(z), 2, -1)).reshape(b.shape)
            gain += ((2 * rhs - projected) * b).sum(axis=(1, 3))
        transfer.append(_fraction(gain, parts[0][2] + parts[1][2]))
    return np.moveaxis(np.asarray([full, transfer]), -1, 1)


def aggregate(section, centers):
    windows = np.stack([section[c - 10 : c + 11] for c in centers])
    if windows.shape[1] != 21 or not np.isfinite(windows).all():
        raise ValueError("Invalid or truncated candidate")
    return {
        "mean": windows.mean(axis=(1, 2)),
        "peak": windows.mean(axis=1).max(axis=1),
        "local": sliding_window_view(windows, 11, axis=1).mean(axis=-1).max(axis=(1, 2)),
    }


def candidate_scores(legacy, maps, centers):
    """Use each 21-position window identically regardless of its index."""
    scores = {
        k: np.array([v[c - 10 : c + 11].sum(dtype=float) for c in centers]) for k, v in legacy.items()
    }
    for key, section in maps.items():
        for reduction, values in aggregate(section, centers).items():
            scores[key + "/" + reduction] = values
    return scores


def performance(values, answer):
    v = np.asarray(values)
    other = np.delete(v, answer)
    if v.ndim != 1 or len(v) < 2 or not np.isfinite(v).all():
        raise ValueError("Scores must be finite")
    beaten = int((v[answer] > other).sum())
    tied = int((v[answer] == other).sum())
    return dict(
        rank=len(v) - beaten - tied,
        ties=tied,
        first=beaten == len(other),
        fraction=(beaten + 0.5 * tied) / len(other),
    )


def select(rows):
    """Each site contributes the same weight irrespective of section count."""
    groups = sorted({r["group"] for r in rows})
    results = {}
    for method in rows[0]["scores"]:
        grouped = []
        wins = 0
        for group in groups:
            vals = [performance(r["scores"][method], r["answer"]) for r in rows if r["group"] == group]
            grouped.append(np.mean([v["fraction"] for v in vals]))
            wins += sum(v["first"] for v in vals)
        results[method] = [round(float(np.mean(grouped)), 12), wins]
    return max(results, key=results.get), results
