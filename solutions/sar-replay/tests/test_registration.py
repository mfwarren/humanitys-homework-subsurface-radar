import unittest

import numpy as np

from sar_replay import doppler, experiment


def least_squares(q, step, z):
    """Independent residual-based reference for two-way transfer."""
    t = np.arange(len(q)) - len(q) // 2
    odd = (np.arange(len(q)) // 189) % 2 == 1
    y = np.column_stack([np.ones(len(q)), t])
    x = np.column_stack([np.cos(step * z * t), np.sin(step * z * t)])
    error = base = 0

    def residual(a, b):
        return b - a @ np.linalg.lstsq(a, b, rcond=None)[0]

    for test in (odd, ~odd):
        design = np.column_stack([y, x])
        beta = np.linalg.lstsq(design[~test], q[~test], rcond=None)[0][2:]
        base += np.sum(residual(y[test], q[test]) ** 2)
        error += np.sum(residual(y[test], q[test] - x[test] @ beta) ** 2)
    return 1 - error / base


class RegistrationTests(unittest.TestCase):
    def test_independent_fit(self):
        q = np.random.default_rng(20).normal(size=(1701, 2))
        step = 0.0005
        z = np.array([1.25, 13.25, 30.25, 49.75])
        actual = doppler.harmonic(q[None, :, None, :], np.array([step]), z, True)[1, 0, 0]
        np.testing.assert_allclose(actual, [least_squares(q, step, v) for v in z], atol=1e-11)

    def test_matching_profiles(self):
        with experiment.arrays("registration") as f, experiment.arrays("sampling") as s:
            np.testing.assert_allclose(f["gain"][14:27, 4:17], s["half"][::2, ::2], atol=1e-7)
