import unittest

import numpy as np

from sar_replay import windows as v
from sar_replay.windows import PILOT as CENTERS
from sar_replay.windows import features, fit


class LearningTests(unittest.TestCase):
    def test_excludes_location(self):
        section = np.zeros((149, 98))
        for c in CENTERS:
            section[c, 4] = 1
        for c in CENTERS:
            self.assertEqual(features(section, c), [1 / 2058, 1, 1 / 2058])

    def test_gradient_and_constant_features(self):
        x = np.array([[0.0, 0], [1, 0], [2, 0], [3, 0]])
        _, _, weights, _ = fit(x, np.array([0, 0, 1, 1]))
        self.assertGreater(weights[0], 0)
        self.assertEqual(weights[1], 0)


class Verification(unittest.TestCase):
    def test_all_zero_is_not_a_win(self):
        row = v.rank(np.zeros(5))
        self.assertFalse(row["strict_win"])
        self.assertEqual(row["target_ties"], 4)
        np.testing.assert_allclose(v.shares(row["scores"]), 0.2)
        self.assertFalse(v.rank([1, 0, 1, 0, 0])["strict_win"])
        self.assertTrue(v.rank([0, 0, 1, 0, 0])["strict_win"])

    def test_no_center_preference(self):
        model = dict(train_mean=np.zeros(3), train_std=np.ones(3), weights=np.ones(3), bias=0)
        for j, c in enumerate(v.CENTERS):
            section = np.zeros((149, 98))
            section[c - 10 : c + 11, :4] = 1
            for values in v.score_windows(section, section, section[:, 0], model).values():
                self.assertEqual(np.argmax(values), j)

    def test_mask_excludes_sides_and_deeper_bins(self):
        section = np.ones((149, 98))
        z = np.arange(1.25, 50, 0.5)
        scores = v.mask_scores(section, z, 4.85)
        self.assertEqual(scores, [17 * 8] * 5)
        section[74 + 9, 0] = 100
        section[74, 8] = 100
        self.assertEqual(v.mask_scores(section, z, 4.85), scores)
        section[74 + 8, 7] = 2
        self.assertEqual(v.mask_scores(section, z, 4.85)[2], scores[2] + 1)
