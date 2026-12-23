"""Score windows without using the answer index as a feature."""

import numpy as np

from .doppler import performance

OFFSETS = np.arange(-60, 61, 30)
CENTERS = OFFSETS + 74
PILOT = (138, 104, 70, 37)


def features(section, center):
    block = section[center - 10 : center + 11]
    if block.shape != (21, 98) or not np.isfinite(block).all():
        raise ValueError("Invalid window")
    return [float(block.mean()), float(block.max()), float((block > 0).mean())]


def fit(x, y):
    """One sigmoid unit. Backpropagate weighted cross entropy through its logits."""
    mean, std = x.mean(axis=0), x.std(axis=0)
    std = np.where(std > 0, std, 1.0)
    train = (x - mean) / std
    weights = np.zeros(x.shape[1])
    bias = 0.0
    balance = np.where(y == 1, 0.5 / y.sum(), 0.5 / (1 - y).sum())
    for _ in range(500):
        prediction = 1 / (1 + np.exp(-(train @ weights + bias)))
        derivative = (prediction - y) * balance
        weights -= 0.2 * (train.T @ derivative + 0.1 * weights)
        bias -= 0.2 * derivative.sum()
    return mean, std, weights, bias


def rank(scores):
    values = np.asarray(scores)
    if values.shape != (5,) or not np.all(np.isfinite(values)):
        raise ValueError("Expected five finite measurements")
    best = np.flatnonzero(values == values.max())
    return dict(
        scores=values.tolist(),
        best_offsets_m=OFFSETS[best].tolist(),
        target_rank=1 + int((values > values[2]).sum()),
        target_ties=int((values == values[2]).sum()) - 1,
        strict_win=bool(np.array_equal(best, [2])),
    )


def shares(values):
    total = sum(values)
    return np.asarray(values) / total if total else np.full(5, 0.2)


def score_windows(raw, filtered, amplitude, model):
    x = np.array([features(raw, c) for c in CENTERS])
    logit = ((x - model["train_mean"]) / model["train_std"]) @ model["weights"] + model["bias"]
    return dict(
        p10=[float(filtered[c - 10 : c + 11].sum()) for c in CENTERS],
        pilot=logit,
        amplitude=[float(amplitude[c - 10 : c + 11].mean()) for c in CENTERS],
    )


def mask_scores(section, z, contact):
    return [float(section[c - 8 : c + 9, z <= contact].sum()) for c in CENTERS]


def score(values, index):
    result = performance(values, index)
    best = np.flatnonzero(values == max(values))
    result.update(
        scores=values.tolist(),
        winners=best.tolist(),
        positive_win=bool(result["first"] and values[index] > 0),
        nearest_best_m=int(30 * min(abs(best - index))),
    )
    return result


def summarize(lines):
    ans = {}
    for group in dict.fromkeys(row["group"] for row in lines):
        rows = [r for r in lines if r["group"] == group]
        metrics = {}
        for key in ["selected", "P10", "amplitude"]:
            trial = [r[key] for r in rows]
            report = dict(
                first=sum(v["first"] for v in trial),
                positive=sum(v["positive_win"] for v in trial),
                mean_fraction=float(np.mean([v["fraction"] for v in trial])),
            )
            if group.startswith("holdout"):
                p = []
                for shift in [-1, 0, 1]:
                    p.append(
                        float(
                            np.mean(
                                [
                                    performance(
                                        np.array(r[key]["scores"])[r["answer"] - 1 : r["answer"] + 2],
                                        1 + shift,
                                    )["fraction"]
                                    for r in rows
                                ]
                            )
                        )
                    )
                report.update(parallel=p, route=p[1] > max(p[0], p[2]))
            metrics[key] = report
        ans[group] = metrics
    return ans
