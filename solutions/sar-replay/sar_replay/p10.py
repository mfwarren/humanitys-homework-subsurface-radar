"""NumPy adaptation of Canini's moving-window fit and spatial rule.

See CANINI-LICENSE.txt. The unfiltered signed maximum, the positive
ellipse-qualified maximum and the spatially filtered result are distinct.
"""

import numpy as np
from scipy.ndimage import binary_opening, label

Z = np.arange(1.25, 50, 0.5)


def support(scores, width=10):
    """Open positive runs along the station axis, never between profiles."""
    if scores.ndim < 2 or width < 1:
        raise ValueError("Expected [..., station, model Z] and a positive run length")
    footprint = np.ones((1,) * (scores.ndim - 2) + (width, 1), dtype=bool)
    return np.where(binary_opening(scores > 0, structure=footprint), scores, 0.0)


def decision(section, centre=138):
    """Apply all mass, peak and connectivity conditions to a single placement."""
    if centre < 37 or centre + 10 >= len(section):
        raise ValueError("Placement exceeds transect")
    area = section[centre - 37 : centre + 11]
    target = area[-21:]
    mass = target.sum()
    if mass <= 0 or mass < 2 * area[:21].sum():
        return False
    r, k = np.unravel_index(area.argmax(), area.shape)
    if not 34 <= r <= 44:
        return False
    labels, _ = label(target > 0, np.ones((3, 3)))
    cluster = labels == labels[r - 27, k]
    return bool(target[cluster].sum() >= 0.5 * mass and cluster.any(axis=0).sum() >= 4)


def corrected(ticks, spacing):
    """Subtract the average of the two flank geometric medians in pixel units."""
    v = ticks.astype(float) / 10000
    ref = v[:, -20:].reshape(-1, 2, 10, 2)
    median = ref.mean(2)
    for _ in range(100):
        dist = np.linalg.norm(ref - median[:, :, None], axis=3)
        w = 1 / np.maximum(dist, 1e-12)
        median = (w[..., None] * ref).sum(2) / w.sum(2)[..., None]
    return (v[:, :-20] - median.mean(1)[:, None]) * spacing


def profile(track, step, z=Z, width=1300):
    """Adjusted fit for two axes, with 402 overlapping windows per model bin."""
    if not 3 <= width <= len(track) or not np.isfinite(track).all() or not np.any(track):
        raise ValueError("Expected nonzero finite tracking data and a valid window")
    x, y = track.T / np.max(np.abs(track))
    phase = step * np.outer(z, np.arange(len(x)) - (len(x) - 1) / 2)
    co, si = np.cos(phase), np.sin(phase)

    def running(v):
        p = np.cumsum(v, axis=-1)
        return p[..., width - 1 :] - np.pad(p[..., :-width], [(0, 0)] * (v.ndim - 1) + [(1, 0)])

    a, b, c = running(co * co), running(si * si), running(co * si)
    det = a * b - c * c
    dx, dy = x - x[0], y - y[0]
    sst = running(dx * dx + dy * dy) - (running(dx) ** 2 + running(dy) ** 2) / width
    energy = running(x * x + y * y)
    valid = (sst > 0) & (energy > 0) & (det > 1e-9 * a * b)
    inv = np.divide(1.0, det, out=np.zeros_like(det), where=valid)

    def solve(v):
        u, w = running(co * v), running(si * v)
        i, j = (b * u - c * w) * inv, (a * w - c * u) * inv
        return i, j, i * u + j * w

    i, j, fx = solve(x)
    k, h, fy = solve(y)
    residual = np.maximum(0.0, energy - (fx + fy))
    score = 1 - np.divide(residual, sst, out=np.zeros_like(residual), where=valid) * (2 * width - 1) / (
        2 * width - 5
    )
    norm = i * i + j * j + k * k + h * h
    # Area / squared norm = r/(1+r²), with r the minor/major axis ratio.
    m = np.minimum(0.5, np.abs(i * h - j * k) / np.where(norm > 0, norm, 1.0))
    ratio = 2 * m / (1 + np.sqrt(1 - 4 * m * m))
    return np.max(score.astype("f"), axis=1, where=valid & (ratio.astype("f") > 0.30), initial=0)


def focus(ticks, spacing, step):
    tracks = corrected(ticks, spacing)
    return np.stack([profile(q, h) for q, h in zip(tracks.transpose(1, 0, 2), step, strict=True)])
