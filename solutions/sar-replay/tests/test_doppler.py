import unittest

import numpy as np

from sar_replay.doppler import candidate_scores, harmonic, performance, select


class DopplerTests(unittest.TestCase):
    def test_exact_depth_and_trend(self):
        t = np.arange(1701) - 850
        phase = t * 0.00073 * 18.25
        x = np.stack([np.cos(phase) + 57 + 0.032 * t, 0.6 * np.sin(phase) - 34 - 0.005 * t], axis=1)
        z = np.arange(1.25, 50, 0.5)
        fits = harmonic(x[None, :, None, :], [0.00073], z, linear=True)[:, 0, 0]
        np.testing.assert_array_equal(z[fits.argmax(axis=1)], [18.25, 18.25])
        np.testing.assert_allclose(fits.max(axis=1), 1, atol=1e-10)

    def test_block_transfer_rejects_phase_reversal(self):
        t = np.arange(1701)
        phase = t * 0.0007 * 23
        x = np.stack([np.cos(phase), np.sin(phase)], axis=1)
        x[(t // 189) % 2 == 0] *= -1
        fit = harmonic(x[None, :, None, :], [0.0007], np.array([23]))[:, 0, 0, 0]
        self.assertLess(fit[1], -2.99)

    def test_constant_and_tied(self):
        fits = harmonic(np.ones((1, 1701, 1, 2)), [0.0008], np.array([10.0]), True)
        np.testing.assert_allclose(fits, 0)
        tie = performance([1, 1, 1, 1, 1], 2)
        self.assertEqual(tie["fraction"], 0.5)
        self.assertFalse(tie["first"])

    def test_site_weighting(self):
        a = dict(group="one", answer=0, scores={"x": [0, 1, 0], "y": [1, 0, 0]})
        b = dict(group="two", answer=0, scores={"x": [1, 0, 0], "y": [0, 1, 1]})
        self.assertEqual(select([a] * 20 + [b])[0], "x")

    def test_permutation_equivariance(self):
        centers = [14, 44, 74, 104, 134]
        x = np.random.default_rng(5).random((149, 98))
        f = candidate_scores({"P10": x}, {"test": x}, centers)
        b = candidate_scores({"P10": x}, {"test": x}, centers[::-1])
        for k in f:
            np.testing.assert_array_equal(f[k], b[k][::-1])
