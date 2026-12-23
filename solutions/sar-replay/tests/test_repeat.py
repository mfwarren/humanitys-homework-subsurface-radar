import unittest

import numpy as np
from scipy.stats import spearmanr

from sar_replay.repeat import (
    LEVELS,
    by_rank,
    check_dates,
    counts,
    group_days,
    ranks,
    shifts,
    top_weights,
    transfer,
)


class RepeatTests(unittest.TestCase):
    def test_date_weighting(self):
        # A repeat on an already represented day cannot outvote both other days.
        a = np.arange(25.0)
        expected = by_rank(["a", "b", "c"], np.stack([a, a, -a]))
        actual = by_rank(["a", "b", "c", "c", "c"], np.stack([a, a, -a, -a, -a]))
        np.testing.assert_array_equal(expected, actual)
        self.assertEqual(actual[24], 1)
        np.testing.assert_array_equal(by_rank(["a", "b"], np.stack([a, -a])), np.full(25, 13.0))
        with self.assertRaises(ValueError):
            group_days(["x"], np.stack([a, a]))

    def test_top_credit(self):
        r = ranks([4, 3, 2, 2, 2, 0])
        np.testing.assert_allclose(top_weights(r, 3), [1, 1, 1 / 3, 1 / 3, 1 / 3, 0])
        np.testing.assert_allclose(top_weights(ranks([3, 3, 2]), 1), [0.5, 0.5, 0])

    def test_held_out_excluded(self):
        x = np.random.default_rng(312).normal(size=(3, 25))
        old = check_dates(x)
        x[0] *= -1
        new = check_dates(x)
        self.assertEqual(old[0]["predicted"], new[0]["predicted"])
        self.assertAlmostEqual(old[0]["rho"], -new[0]["rho"])
        self.assertAlmostEqual(new[0]["rho"], spearmanr(x[1:].mean(0), x[0]).statistic)
        self.assertAlmostEqual(shifts(x)["observed"], np.mean([d["rho"] for d in new]))

    def test_aligned_and_offset(self):
        v = np.random.default_rng(3).permutation(25)
        a = shifts(np.array([v, v, v]))
        self.assertAlmostEqual(a["observed"], 1)
        self.assertEqual(a["total"], 625)
        self.assertEqual(a["as_good"], 1)
        b = shifts(np.array([v, np.roll(v, 5)]))
        self.assertEqual(b["total"], 25)
        self.assertLess(b["observed"], 1)

    def test_fixed_bin_not_reselected(self):
        p = np.zeros((3, 25, 98))
        p[:2, 7, 6] = 1
        p[2, 7, 18] = 1
        p[2, 8, 6] = 0.3
        fold = transfer(["a", "b", "c"], p)[2]
        self.assertEqual(fold["box"], 7)
        self.assertEqual(fold["gain"], 0)
        self.assertFalse(fold["success"])

    def test_one_injected_box_per_trial(self):
        x = np.zeros((3, len(LEVELS), 25, 98))
        x[:, 1:, :] = 1
        data = counts(x, ["a", "b", "c"])
        self.assertEqual(data[0]["rank"], 0)
        for k in ["rank", "single", "common"]:
            self.assertEqual(data[1][k], 25)
