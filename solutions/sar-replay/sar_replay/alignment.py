"""Joint registration and transfer to the unused third level on pre-rasterized masks."""

import itertools

import numpy as np

GROUPS = ("Shafts", "Level 1", "Level 2", "Level 3", "Upper", "All")
SHIFTS = np.arange(-3, 3.01, 0.5)
MOVES = np.array(list(itertools.product(SHIFTS, repeat=3)))


def contrasts(fields, totals, mask):
    """For a fixed XY placement, evaluate every half-unit vertical shift together."""
    row, col, k = np.nonzero(mask)
    if not len(k):
        raise ValueError("Empty component mask")
    zindex = k[:, None] + np.rint(SHIFTS * 2).astype(int)[None, :]
    if zindex.min() < 0 or zindex.max() >= mask.shape[2]:
        raise ValueError("Vertical shift beyond field")
    count = np.bincount(k, minlength=mask.shape[2])
    slices = np.flatnonzero(count)
    n = count[slices, None]
    nout = mask.shape[0] * mask.shape[1] - n
    shifted = slices[:, None] + np.rint(SHIFTS * 2).astype(int)[None, :]
    result = []
    for v, total in zip(fields, totals):
        samples = v[row[:, None], col[:, None], zindex]
        sums = np.stack(
            [np.bincount(k, weights=values, minlength=len(count))[slices] for values in samples.T],
            axis=1,
        )
        inside = sums.sum(0) / len(k)
        outside = ((total[shifted] - sums) * n / nout).sum(0) / len(k)
        result.append(
            np.column_stack(
                [inside - outside, inside, outside, (samples > 0).mean(0), np.full(len(SHIFTS), len(k))]
            )
        )
    return np.array(result)


def summarize(data):
    nominal = np.flatnonzero((MOVES == 0).all(1))[0]
    fixed = MOVES[:, 2] == 0

    def best(group):
        scores = data[GROUPS.index(group), :, 0]
        return int(np.lexsort((np.arange(len(scores)), (MOVES**2).sum(1), -scores))[0])

    def report(i):
        results = {}
        for group, rows in zip(GROUPS, data):
            v, a, b, fraction, n = rows[i]
            row = dict(
                contrast_pp=float(v),
                inside_pct=float(a),
                outside_pct=float(b),
                cells=int(n),
                positive_fraction=float(fraction),
                rank=int(1 + (rows[:, 0] > v).sum()),
                ties=int((rows[:, 0] == v).sum()),
            )
            if fixed[i]:
                row["fixed_z_rank"] = int(1 + (rows[fixed, 0] > v).sum())
            results[group] = row
        return dict(shift=MOVES[i].tolist(), groups=results)

    return dict(nominal=report(nominal), upper_fit=report(best("Upper")), whole_fit=report(best("All")))


def scan(raw, packed):
    """Use packed group membership at 169 horizontal shifts, then sweep 13 Z shifts."""
    from .p10 import support

    original = support(raw[:, :33])[:, 9:]
    extended = support(raw)[:, 9:33]
    fields = np.stack([original, extended]).astype(float) * 100
    totals = fields.sum(axis=(1, 2))
    rows = []
    for block in packed:
        groups = list(np.unpackbits(block, count=98, axis=-1).astype(bool))
        masks = [*groups, groups[1] | groups[2], np.logical_or.reduce(groups)]
        rows.append(np.stack([contrasts(fields, totals, m) for m in masks], axis=1))
    return np.concatenate(rows, axis=2)


def plan_scan(gain, mask):
    """Rank mean prediction gain over 81 whole-cell translations on the separate 1 m grid."""
    r, c, k = np.where(mask)
    if r.min() < 4 or r.max() + 4 >= gain.shape[0] or c.min() < 4 or c.max() + 4 >= gain.shape[1]:
        raise ValueError("Mask outside the plan search margin")
    values = np.array(
        [[gain[r - y, c + x, k].mean(dtype=float) * 100 for x in range(-4, 5)] for y in range(-4, 5)]
    )
    return dict(
        cells=len(k),
        mean_pct=float(values[4, 4]),
        rank=1 + int((values > values[4, 4]).sum()),
        translations_pct=values.tolist(),
    )
