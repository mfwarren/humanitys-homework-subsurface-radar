import unittest

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from sar_replay.alignment import GROUPS, MOVES, contrasts, summarize


def ten_consecutive(values):
    """Independent implementation: dilate starts of all fully positive ten-station windows."""
    good = sliding_window_view(values > 0, 10, axis=1).all(axis=-1)
    keep = np.zeros_like(values, dtype=bool)
    for i in range(10):
        keep[:, i : i + good.shape[1], :] |= good
    return np.where(keep, values, 0.0)


class TestParallelStack(unittest.TestCase):
    def test_runs_never_cross_transects(self):
        v = np.zeros((2, 22, 2))
        v[0, -6:, 0] = 1
        v[1, :6, 0] = 1
        v[1, :10, 1] = 1
        retained = ten_consecutive(v)
        self.assertEqual(retained[:, :, 0].sum(), 0)
        self.assertEqual(retained[1, :, 1].sum(), 10)

    def test_transfer_choice_excludes_level_three(self):
        v = np.zeros((len(GROUPS), len(MOVES), 5))
        first = np.flatnonzero(np.all(MOVES == [0.5, -1, 2], axis=1))[0]
        second = np.flatnonzero(np.all(MOVES == [-2, 1, 0], axis=1))[0]
        v[GROUPS.index("Upper"), first, 0] = 1
        v[GROUPS.index("Level 3"), second, 0] = 10
        v[GROUPS.index("All"), second, 0] = 9
        report = summarize(v)
        self.assertEqual(report["upper_fit"]["shift"], [0.5, -1, 2])
        self.assertEqual(report["whole_fit"]["shift"], [-2, 1, 0])
        self.assertEqual(report["upper_fit"]["groups"]["Level 3"]["rank"], 2)

    def test_uniform_depth_bands(self):
        field = np.broadcast_to(np.arange(30, dtype=float), (1, 7, 8, 30))
        mask = np.zeros(field.shape[1:], bool)
        mask[2:5, 1:4, 9:15] = True
        mask[5:6, 3:4, 12:18] = True
        result = contrasts(field, field.sum((1, 2)), mask)
        np.testing.assert_allclose(result[0, :, 0], 0, atol=1e-12)

    def test_both_endpoints_against_independent_filter(self):
        from sar_replay import experiment, p10

        with experiment.arrays("placement") as f:
            raw = f["raw"]
        for n in (33, 44):
            np.testing.assert_array_equal(p10.support(raw[:, :n]), ten_consecutive(raw[:, :n]))
        np.testing.assert_array_equal(p10.support(raw[:, :33])[:, :24], p10.support(raw)[:, :24])
