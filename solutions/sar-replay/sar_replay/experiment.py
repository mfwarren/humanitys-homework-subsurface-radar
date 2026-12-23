"""Rebuild the numerical evidence from the public, local-index arrays."""

import csv
import hashlib
import json
from contextlib import contextmanager

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from . import DATA, alignment, contrast, doppler, p10, repeat, sampling, windows

SITES = ("shaft", "cave", "tunnel")


@contextmanager
def arrays(name):
    with np.load(DATA / (name + ".npz"), allow_pickle=False) as bank:
        yield bank


def verify_manifest():
    with (DATA.parent / "manifest.csv").open(newline="") as f:
        listed = {row["file"]: row["sha256"] for row in csv.DictReader(f)}
    for path in [
        *DATA.glob("*.npz"),
        DATA / "development.json",
        DATA.parent / "pilot.csv",
        DATA.parent / "sensitivity.csv",
    ]:
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if listed.get(path.relative_to(DATA.parent).as_posix()) != digest:
            raise ValueError(f"Manifest mismatch for {path.name}")


def flags(m):
    return [int(p10.decision(m, i)) for i in windows.PILOT]


def classifier(raw):
    matrix = np.array([[windows.features(s, i) for i in windows.PILOT] for s in raw])
    # The first four transects are the two training sites. The last two are held out.
    a, b, w, bias = windows.fit(matrix[:4].reshape(-1, 3), np.tile([1.0, 0, 0, 0], 4))
    return dict(train_mean=a, train_std=b, weights=w, bias=bias)


def pilot():
    """Rebuild the existing binary CSVs and transfer a classifier trained on the first four lines."""
    with arrays("pilot") as f:
        raw = f["raw"]
        model = classifier(raw)
        filtered = p10.support(raw)
        np.testing.assert_array_equal(filtered, f["P10"])
        np.testing.assert_array_equal(p10.support(raw, 5), f["P5"])
        main = np.array([flags(m) for m in filtered])
        changed = f["sensitivity"]
        heights = np.array(
            [
                flags(v)
                for v in [changed[0], filtered[4], changed[1], changed[2], filtered[5], changed[3]]
            ]
        )
        for name, start, result in [("pilot", 2, main), ("sensitivity", 2, heights)]:
            with (DATA.parent / (name + ".csv")).open() as handle:
                records = list(csv.reader(handle))[1:]
            expected = np.array([r[start:] for r in records], int).reshape(result.shape)
            np.testing.assert_array_equal(result, expected)
        ranks = []
        for m in raw:
            x = np.array([windows.features(m, c) for c in windows.PILOT])
            scores = ((x - model["train_mean"]) / model["train_std"]) @ model["weights"] + model["bias"]
            ranks.append(doppler.performance(scores, 0)["rank"])
        checks = [
            windows.score_windows(*case, model)
            for case in zip(f["verify_raw"], f["verify_P10"], f["verify_amplitude"], strict=True)
        ]
        result = {k: [windows.rank(row[k])["strict_win"] for row in checks] for k in checks[0]}
        return dict(
            mapped=int(main[:, 0].sum()),
            nearby=int(main[:, 1:].sum()),
            height_flags=heights.tolist(),
            cave_ranks=ranks[-2:],
            p5=[flags(v) for v in f["P5"]],
            permuted=[flags(v) for v in f["permuted"]],
            verification=result,
            verification_scores=[{k: windows.rank(v) for k, v in row.items()} for row in checks],
            # Fixed 17-station masks on the two lines with drilled chalk contacts.
            shallow=[
                dict(
                    contact=contact,
                    **{
                        key: windows.rank(windows.mask_scores(f["verify_" + key][i], p10.Z, contact))
                        for key in ("raw", "P10")
                    },
                )
                for i, contact in [(5, 4.85), (6, 4.90)]
            ],
        )


def controls(refit):
    """Verify all archived starts, with optional refitting of the unshifted reference only."""
    with arrays("controls") as f, arrays("reference") as r:
        scores = f["raw"]
        baseline = p10.support(scores[0])
        np.testing.assert_array_equal(baseline, r["score"])
        if refit:
            raw = p10.focus(r["ticks"], r["spacing"], r["step"])
            np.testing.assert_allclose(raw, scores[0], atol=1e-7, rtol=0)
            np.testing.assert_array_equal(raw > 0, scores[0] > 0)
            np.testing.assert_allclose(p10.support(raw), baseline, atol=1e-7, rtol=0)
        flags_by_rule = []
        for width in (10, 5):
            maps = p10.support(scores, width)
            flags_by_rule.append([[p10.decision(m, j) for j in range(37, 139)] for m in maps])
        outcomes = np.array(flags_by_rule).transpose(1, 0, 2)
        np.testing.assert_array_equal(outcomes, f["expected"])
        return dict(
            reference_cells=baseline.size,
            decisions=outcomes.size,
            p10_fixed=outcomes[:, 0, -1].tolist(),
            p10_passing_starts=outcomes[:, 0].sum(1).tolist(),
            p5_passing_starts=outcomes[:, 1].sum(1).tolist(),
        )


def selection():
    """Choose on development scores only. Compare the frozen method to two baselines."""
    dev = json.loads((DATA / "development.json").read_text())
    winner, metrics = doppler.select(dev)
    if winner != "transfer/direct/linear/peak":
        raise ValueError("Stored holdout fields correspond to a different method")
    folds = {
        g: doppler.select([r for r in dev if r["group"] != g])[0]
        for g in sorted({r["group"] for r in dev})
    }
    result = dict(method=winner, candidates=len(metrics), development=metrics, leave_one_site_out=folds)
    with arrays("challenge") as f:
        for batch in ("holdout", "open"):
            groups = f[batch + "_group"]
            lines = []
            for i, (gain, base, amp, answer) in enumerate(
                zip(*(f[batch + "_" + k] for k in ("gain", "P10", "amp", "answer")), strict=True)
            ):
                idx = windows.CENTERS[:, None] + np.arange(-10, 11)
                values = dict(
                    selected=gain[idx].mean(1).max(1),
                    P10=base[idx].sum((1, 2), dtype=float),
                    amplitude=amp[idx].mean(1),
                )
                lines.append(
                    dict(
                        group=batch + str(groups[i]),
                        answer=int(answer),
                        **{k: windows.score(v, answer) for k, v in values.items()},
                    )
                )
            stats = windows.summarize(lines)
            wins = {key: sum(g[key]["first"] for g in stats.values()) for key in values}
            result[batch] = dict(wins=wins, groups=stats, lines=lines)
            if batch == "holdout":
                result["passed"] = all(
                    g["selected"]["first"] >= 2 and g["selected"]["route"] for g in stats.values()
                ) and wins["selected"] > max(wins["P10"], wins["amplitude"])
        result["clear_ranks"] = [doppler.performance(v, 12)["rank"] for v in f["clear_grid"]]
    return result


def repetition():
    """Score held-out dates and one injected box per trial across four plots."""
    groups = {}
    trials = []
    with arrays("repeat") as f:
        for i, site in enumerate(("control1", "control2", "cave", "tunnel")):
            day = f[f"day{i}"].astype(str)
            orbit = np.where(f[f"orbit{i}"], "ascending", "descending")
            profiles = f[f"profiles{i}"]
            injected = f[f"injected{i}"]
            np.testing.assert_allclose(injected[:, 0], profiles, atol=1e-12, rtol=1e-9)
            trials.append(repeat.counts(injected, day))
            held = repeat.transfer(day, profiles)

            def compare(values):
                r = repeat.evaluate(day, orbit, values, i >= 2)
                return {
                    k: r[k] for k in ("centre", "day_ranks", "mean_rho", "single_rho", "shift") if k in r
                }

            groups[site] = dict(
                gain=compare(profiles.max(-1)), surface=compare(f[f"surface{i}"]), transfer=held
            )
    totals = []
    for j, level in enumerate(repeat.LEVELS):
        totals.append(
            dict(
                level=float(level),
                **{
                    k: sum(group[j][k] for group in trials)
                    for k in ("single", "rank", "common", "single_bin", "common_bin")
                },
            )
        )
    return dict(sites=groups, injections=totals)


def sampling_check():
    """Interpolate horizontally, excluding all half-metre anchors from scoring."""
    with arrays("sampling") as f:
        axis, _, held = sampling.layout()
        crop = slice(16, 33)
        xy = axis[crop]
        coarse = RegularGridInterpolator((np.arange(-32, 33, 4),) * 2, f["coarse"])(
            np.stack(np.meshgrid(xy, xy, indexing="ij"), axis=-1)
        )
        fine = sampling.interpolate(f["half"])[crop, crop].astype("f")
        direct = f["quarter"]
        check = held[crop, crop]
        return dict(
            coarse=sampling.compare(direct[:, :, ::2], coarse, check),
            half=sampling.compare(direct[:, :, ::2], fine[:, :, ::2], check),
            fine=sampling.compare(direct, fine, check),
        )


def placement():
    """Score the same 24 stations with two choices of right boundary for the run filter."""
    with arrays("placement") as f, arrays("reference") as ref:
        raw = f["raw"]
        stack = p10.support(raw[:, :33])[:, 9:]
        np.testing.assert_array_equal(stack[32], ref["score"][125:])
        packed = f["packed"]
        summaries = [alignment.summarize(v) for v in alignment.scan(raw, packed)]
        mask = np.unpackbits(packed[84], count=98, axis=-1).any(0)
        strongest = np.sort(stack.ravel())[-int(np.ceil(np.count_nonzero(stack) / 10))]
        visible = stack >= strongest
        return dict(
            original=summaries[0],
            extended=summaries[1],
            shown=int(visible.sum()),
            hits=int((visible & mask).sum()),
            before_filters=contrast.assess(f["before"], mask, "shaft"),
        )


def fields(site, refit=False):
    """Check optional refits against archived float32 values. Weight UTC dates equally."""
    with arrays(site) as f:
        days = f["day"]
        mask = f["mask"]
        fits = []
        for i in range(len(days)):
            v = f[f"fit{i}"]
            if refit:
                q = f[f"track{i}"].astype(float) / 10000 * f[f"spacing{i}"]
                actual = doppler.harmonic(q[:, :, None, :], f[f"step{i}"], p10.Z, True)[0, 0].reshape(
                    v.shape
                )
                np.testing.assert_allclose(actual, v, atol=1e-7, rtol=0)
            fits.append(v.astype(float))
        daily = repeat.group_days(days, np.stack(fits)).astype("f")
        combined = daily.mean(0, dtype=float).astype("f")
        return mask, combined, daily


def comparison(refit):
    results = {}
    for site in SITES:
        mask, combined, dates = fields(site, refit)
        results[site] = dict(
            combined=contrast.assess(combined, mask, site),
            daily=[contrast.assess(v, mask, site) for v in dates],
        )
    return results


def registration():
    """Compare estimation methods on one line and two height assumptions on a separate grid."""
    with arrays("reference") as f:
        q = f["ticks"][:, :149].transpose(1, 0, 2).astype(float) * f["spacing"] / 10000
        full, gain = doppler.harmonic(q[:, :, None, :], f["step"], p10.Z, True)[:, 0]
        peaks = {}
        for name, v in (("P10", f["score"]), ("full", full), ("gain", gain)):
            i, k = np.unravel_index(v[128:].argmax(), v[128:].shape)
            peaks[name] = [int(i + 128), float(p10.Z[k])]
    with arrays("registration") as f:
        grid = f["gain"]
        result = dict(peaks=peaks)
        for key, packed in zip(("nominal", "alternate"), f["packed"], strict=True):
            groups = list(np.unpackbits(packed, count=195, axis=-1).astype(bool))
            groups.append(np.logical_or.reduce(groups))
            names = (*alignment.GROUPS[:4], "All")
            result[key] = {k: alignment.plan_scan(grid, m) for k, m in zip(names, groups, strict=True)}
    return result


def run(refit=False):
    return dict(
        refit_checked=refit,
        pilot=pilot(),
        controls=controls(refit),
        selection=selection(),
        repeat=repetition(),
        sampling=sampling_check(),
        registration=registration(),
        placement=placement(),
        comparison=comparison(refit),
    )
