"""Date-balanced repeat tests and scoring of single-box injection trials."""

from itertools import product

import numpy as np
from scipy.stats import rankdata

Z = np.arange(1.25, 50, 0.5)


LEVELS = np.array([0, 0.02, 0.05, 0.10, 0.20, 0.40])
TRUTH = np.resize([8.4, 16.1, 23.3, 32.6], 25)


def ranks(x):
    return rankdata(-np.asarray(x), axis=-1, method="average")


def group_days(days, values):
    """Average without letting three October passes count as three dates."""
    days = np.asarray(days)
    if days.ndim != 1 or len(days) != len(values) or not np.isfinite(values).all():
        raise ValueError("Each image needs one date and finite scores")
    return np.stack([np.mean(values[days == d], axis=0) for d in np.unique(days)])


def by_rank(days, peaks):
    # Rounding guards against binary roundoff resolving rational rank ties.
    return ranks(-np.round(group_days(days, ranks(peaks)).mean(0), 10))


def shared(days, profiles):
    return group_days(days, profiles).mean(0)


def top_weights(rank, k):
    cutoff = np.sort(rank)[k - 1]
    ties = rank == cutoff
    return (rank < cutoff).astype(float) + ties * (k - np.sum(rank < cutoff)) / ties.sum()


def rho(a, b):
    x, y = (x - x.mean(-1, keepdims=True) for x in (a, b))
    scale = np.linalg.norm(x, axis=-1) * np.linalg.norm(y, axis=-1)
    if np.any(scale == 0):
        raise ValueError("No variation for rank test")
    return (x * y).sum(-1) / scale


def overlap(a, b):
    return float(top_weights(a, 3) @ top_weights(b, 3))


def check_dates(day_scores):
    """Rows contain per-day mean rank, with no information from other days."""
    n = len(day_scores)
    if n < 2:
        raise ValueError("Need two dates")
    out = []
    for i in range(n):
        rest = np.delete(day_scores, i, 0)
        train = ranks(-np.round(rest.mean(0), 10))
        actual = ranks(-day_scores[i])
        single = rho(ranks(-rest), actual)
        out.append(
            dict(
                predicted=train.tolist(),
                held=actual.tolist(),
                rho=float(rho(train, actual)),
                single=float(single.mean()),
                winner_rank=float(top_weights(train, 1) @ actual),
                overlap=overlap(train, actual),
                same_first=bool(np.any((actual == 1) & (train == 1))),
            )
        )
    return out


def shifts(scores):
    """Hold day one fixed and shift other 5 x 5 maps as units, wrapping edges."""
    n = len(scores)
    if n not in (2, 3) or scores.shape[1] != 25:
        raise ValueError("Need two or three 25-box maps")
    rolls = np.stack(
        [
            np.roll(np.arange(25).reshape(5, 5), (i, j), axis=(0, 1)).ravel()
            for i, j in product(range(5), repeat=2)
        ]
    )
    variants = np.array([(0, *ij) for ij in product(range(25), repeat=n - 1)])
    moved = np.stack([s[rolls[variants[:, i]]] for i, s in enumerate(scores)], axis=1)
    avg = np.mean(
        [
            rho(ranks(-moved[:, i]), ranks(-np.round(np.delete(moved, i, 1).mean(1), 10)))
            for i in range(n)
        ],
        axis=0,
    )
    return dict(
        total=len(avg),
        as_good=int((avg >= avg[0] - 1e-12).sum()),
        observed=float(avg[0]),
        median=float(np.median(avg)),
        q95=float(np.percentile(avg, 95)),
    )


def evaluate(days, orbits, peaks, known):
    daily = group_days(days, ranks(peaks))
    combined = by_rank(days, peaks)
    held = check_dates(daily)
    shift = shifts(daily)
    mean_rho = float(np.mean([x["rho"] for x in held]))
    np.testing.assert_allclose(shift["observed"], mean_rho, atol=1e-12)
    single = float(np.mean([x["single"] for x in held]))
    asc, desc = [by_rank(days[orbits == k], peaks[orbits == k]) for k in ["ascending", "descending"]]
    result = dict(
        ranks=ranks(peaks).tolist(),
        days=sorted(set(days.tolist())),
        daily=ranks(-daily).tolist(),
        combined=combined.tolist(),
        mean_rank=daily.mean(0).tolist(),
        equal_pass=ranks(-ranks(peaks).mean(0)).tolist(),
        orbit_rho=float(rho(asc, desc)),
        orbit_overlap=overlap(asc, desc),
        asc=asc.tolist(),
        desc=desc.tolist(),
        folds=held,
        mean_rho=mean_rho,
        single_rho=single,
        change=mean_rho - single if len(daily) > 2 else None,
        shift=shift,
    )
    if known:
        result["centre"] = float(combined[12])
        result["day_ranks"] = ranks(-daily)[:, 12].tolist()
    return result


def transfer(days, profiles):
    daily = group_days(days, profiles)
    folds = []
    for i, day in enumerate(daily):
        training = np.delete(daily, i, 0).mean(0)
        box, z = np.unravel_index(training.argmax(), training.shape)
        gain = float(day[box, z])
        rank = float(ranks(day[:, z])[box])
        folds.append(
            dict(
                box=int(box),
                bin=float(Z[z]),
                gain=gain,
                rank=rank,
                success=bool(rank == 1 and gain > 0 and np.sum(training == training.max()) == 1),
            )
        )
    return folds


def counts(data, days):
    # Only the specified box is replaced on each trial.
    out = []
    for j, level in enumerate(LEVELS):
        trials = []
        for box, z in enumerate(TRUTH):
            f = data[:, 0].copy()
            f[:, box] = data[:, j, box]
            peaks = f.max(-1)
            single = np.all(peaks[:, box, None] > np.delete(peaks, box, 1), axis=1)
            stack = by_rank(days, peaks)
            joint = shared(days, f)
            v = joint.max(1)
            win = bool(np.all(v[box] > np.delete(v, box)))
            trials.append(
                dict(
                    box=box,
                    single=int(single.sum()),
                    rank=bool(stack[box] == 1),
                    common=win,
                    single_bin=int(
                        (single & (peaks[:, box] > 0) & (abs(Z[f[:, box].argmax(1)] - z) <= 2)).sum()
                    ),
                    common_bin=bool(win and v[box] > 0 and abs(Z[joint[box].argmax()] - z) <= 2),
                )
            )
        out.append(
            dict(
                level=float(level),
                trials=trials,
                **{
                    k: sum(r[k] for r in trials) / (len(days) if k.startswith("single") else 1)
                    for k in trials[0]
                    if k != "box"
                },
            )
        )
    return out


def signal(steps, n, depth, phase, angle):
    v = np.outer(steps, np.arange(n) - (n - 1) / 2) * depth + phase
    pair = np.stack([np.cos(v), 0.7 * np.sin(v)], axis=-1)
    rot = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
    return (pair @ rot) / np.sqrt((pair**2).sum(axis=-1).mean(axis=1))[:, None, None]
