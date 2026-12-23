"""Cross-check the published comparisons against the saved numerical evidence."""

import base64
import unittest

import numpy as np

from sar_replay import contrast, experiment, p10, sampling, viewer


class ReplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        experiment.verify_manifest()
        cls.report = experiment.run()

    def test_pilot_and_height_sensitivity(self):
        pilot = self.report["pilot"]
        self.assertEqual((pilot["mapped"], pilot["nearby"]), (1, 2))
        self.assertEqual([row[0] for row in pilot["height_flags"]], [0, 1, 0, 0, 0, 0])
        self.assertFalse(np.any(pilot["permuted"]))
        self.assertEqual(pilot["cave_ranks"], [1, 4])
        self.assertEqual(
            {k: sum(v) for k, v in pilot["verification"].items()}, dict(p10=0, pilot=0, amplitude=3)
        )

    def test_holdout_changes_cannot_affect_weights(self):
        with experiment.arrays("pilot") as f:
            raw = f["raw"]
        before = experiment.classifier(raw)
        raw[4:] = 0
        after = experiment.classifier(raw)
        for k in before:
            np.testing.assert_array_equal(before[k], after[k])

    def test_controls(self):
        checks = self.report["controls"]
        self.assertEqual(checks["reference_cells"], 14602)
        self.assertEqual(checks["decisions"], 4284)
        self.assertEqual(np.flatnonzero(checks["p10_fixed"]).tolist(), [0, 6])
        self.assertEqual(checks["p10_passing_starts"][-10:], [0] * 10)
        self.assertEqual(checks["p10_passing_starts"][10], 15)

    def test_scale_ambiguity(self):
        with experiment.arrays("reference") as f:
            track = p10.corrected(f["ticks"], f["spacing"])[:, 135]
            step = f["step"][135]
            target = f["score"][128:149]
        best = np.unravel_index(target.argmax(), target.shape)
        self.assertEqual(best[0] + 128, 135)
        original = p10.profile(track, step)
        for factor, peak in ((0.5, 6.625), (1, 13.25), (2, 26.50)):
            z = p10.Z * factor
            np.testing.assert_array_equal(original, p10.profile(track, step / factor, z))
            self.assertEqual(z[best[1]], peak)

    def test_frozen_selection_and_batches(self):
        choice = self.report["selection"]
        self.assertEqual(choice["candidates"], 39)
        self.assertFalse(choice["passed"])
        self.assertEqual(choice["holdout"]["wins"], dict(selected=3, P10=2, amplitude=0))
        self.assertEqual(choice["open"]["wins"], dict(selected=1, P10=2, amplitude=1))
        self.assertEqual(choice["clear_ranks"], [18, 20, 4, 4, 19])

    def test_repeat_observations(self):
        groups = self.report["repeat"]["sites"]
        trials = [row for group in groups.values() for row in group["transfer"]]
        self.assertEqual(len(trials), 11)
        self.assertEqual(sum(r["success"] for r in trials), 0)
        self.assertEqual(sum(r["gain"] > 0 for r in trials), 1)
        for key in ("cave", "tunnel"):
            self.assertEqual(groups[key]["gain"]["centre"], 17)

    def test_synthetic_recovery(self):
        trials = self.report["repeat"]["injections"]
        for key in ("single", "rank", "common"):
            self.assertAlmostEqual(trials[0][key], 4)
        self.assertAlmostEqual(trials[3]["single"], 46.96666667)
        self.assertEqual(trials[3]["rank"], 71)
        self.assertEqual(trials[3]["common"], 65)

    def test_bilinear(self):
        axis, direct, check = sampling.layout()
        self.assertEqual(direct.sum(), 625)
        self.assertEqual(check.sum(), 208)
        self.assertFalse((check & direct).any())
        y, x = np.meshgrid(axis, axis, indexing="ij")
        v = np.stack([x, y, 2 * x - 3 * y + 5, x * y], axis=-1)
        np.testing.assert_allclose(sampling.interpolate(v[::2, ::2]), v)

    def test_sampling_overlap(self):
        with experiment.arrays("sampling") as f:
            np.testing.assert_array_equal(f["quarter"][::2, ::2], f["half"][8:17, 8:17])
            np.testing.assert_allclose(
                f["half"][4:21:8, 4:21:8, ::2], f["coarse"][7:10, 7:10], atol=1e-7
            )
        report = self.report["sampling"]
        for key, hits, total in [("coarse", 0, 220), ("half", 143, 242), ("fine", 284, 482)]:
            row = report[key]["top_1pct"]
            self.assertEqual((row["intersection"], row["union"]), (hits, total))

    def test_registration_and_boundary(self):
        result = self.report["placement"]
        self.assertEqual((result["hits"], result["shown"]), (112, 1362))
        for key, expected in [("original", 489), ("extended", 487)]:
            self.assertEqual(result[key]["nominal"]["groups"]["All"]["rank"], expected)
        self.assertEqual(result["original"]["upper_fit"]["shift"], [0, -2.5, -0.5])
        for key, expected in [("nominal", 1099), ("upper_fit", 1124)]:
            self.assertEqual(result["original"][key]["groups"]["Level 3"]["rank"], expected)

    def test_negative_space_is_not_filter_rejection(self):
        with experiment.arrays("placement") as f:
            fit = f["before"]
            self.assertTrue(np.any(fit < 0))
            rejected = p10.support(f["raw"][:, :33])[:, 9:] == 0
            self.assertTrue(np.any(rejected & ~contrast.tails(fit, 10)["low"]))
        row = self.report["placement"]["before_filters"]["tails"]["10"]
        self.assertEqual((row["high"]["hits"], row["low"]["hits"]), (965, 480))

    def test_matched_planes_remove_banding(self):
        field = np.ones((2, 3, 4)) * np.arange(4)
        self.assertTrue(contrast.tails(field, 10)["low"].all())
        mask = np.zeros_like(field, bool)
        mask[0, 0, 3] = True
        self.assertAlmostEqual(contrast.contrasted(field, mask)["delta"], 0)

    def test_viewer_averages_and_tail_counts(self):
        packed = viewer.pack()
        for site, expected in [
            ("shaft", (1308, 206, 101)),
            ("cave", (85, 0, 6)),
            ("tunnel", (770, 33, 62)),
        ]:
            with experiment.arrays(site) as f:
                mask = f["mask"]
                days = f["day"]
                daily = [
                    np.mean(
                        [f[f"fit{i}"] for i in np.flatnonzero(days == d)], axis=0, dtype=float
                    ).astype("f")
                    for d in np.unique(days)
                ]
            combined = np.mean(daily, axis=0, dtype=float).astype("f")
            frames = packed[site]["frames"]
            np.testing.assert_array_equal(np.flatnonzero(mask), packed[site]["indices"])
            for encoded, field in zip(
                frames, [combined, *daily] if len(daily) > 1 else [combined], strict=True
            ):
                decoded = np.frombuffer(base64.b64decode(encoded), dtype="<f4")
                np.testing.assert_array_equal(decoded, field.ravel())
            row = self.report["comparison"][site]["combined"]["tails"]["10"]
            self.assertEqual((mask.sum(), row["high"]["hits"], row["low"]["hits"]), expected)
            for mode, values in [("low", combined), ("high", -combined)]:
                outside = 0
                for plane, m in zip(values.T, mask.T, strict=True):
                    k = int(np.ceil(0.1 * plane.size)) - 1
                    selected = plane <= np.partition(plane.ravel(), k)[k]
                    outside += selected[~m].mean() * m.sum()
                self.assertAlmostEqual(row[mode]["outside"], 100 * outside / mask.sum())

    def test_line_and_plan(self):
        r = self.report["registration"]
        self.assertEqual(r["peaks"], dict(P10=[135, 13.25], full=[136, 29.75], gain=[136, 30.25]))
        self.assertEqual(r["nominal"]["All"]["rank"], 37)

    def test_two_shallow_contacts(self):
        shallow = self.report["pilot"]["shallow"]
        self.assertEqual(len(shallow), 2)
        for row in shallow:
            self.assertEqual(row["P10"]["scores"][2], 0)
            self.assertFalse(row["P10"]["strict_win"])
            self.assertGreater(row["raw"]["scores"][4], row["raw"]["scores"][2])
