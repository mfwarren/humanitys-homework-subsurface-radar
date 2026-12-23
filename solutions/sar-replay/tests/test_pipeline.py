import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from sar_replay.bursts import (
    C,
    apply_tops_deramp_2d,
    build_geometry,
    estimate_target_line_sample,
    interpolate_target,
    parse_utc,
    tops_parameters,
)
from sar_replay.tracking import (
    PixelTrackConfig,
    SubApertureConfig,
    build_displacement_series,
    build_doppler_subapertures,
    compute_subaperture_centers,
    track_complex_shift,
)


class TrackingTests(unittest.TestCase):
    def series(self, samples, stride, mode="cumulative"):
        def measure(x, y, *args):
            return {"azimuth": y - x}, {}

        with patch("sar_replay.tracking.track_complex_shift", side_effect=measure):
            return build_displacement_series(
                samples, (0, 0), PixelTrackConfig(), "azimuth", stride, mode, "none"
            )

    def test_overlapping_pairs(self):
        for truth in (0.001 * np.arange(96), np.sin(np.arange(96) * np.pi / 2)):
            for stride in (1, 4, 95):
                y, debug, indices = self.series(truth, stride)
                np.testing.assert_allclose(y, truth, atol=1e-12)
                self.assertEqual(indices, list(range(96)))
                self.assertEqual(debug[-1]["pair"], [95 - stride, 95])

    def test_incremental_and_errors(self):
        y, _, indices = self.series(np.arange(6), 4, "incremental")
        np.testing.assert_equal(y, [0, 4, 4])
        self.assertEqual(indices, [0, 4, 5])
        for stride in (-1, 0, 6):
            with self.assertRaises(ValueError):
                self.series(np.arange(6), stride)

    def test_subpixel_with_global_phase(self):
        rng = np.random.default_rng(15)
        master = rng.normal(size=(128, 128)) + 1j * rng.normal(size=(128, 128))
        f = np.fft.fftfreq(128)
        ramp = 0.0432 * f[:, None] - 0.0187 * f[None, :]
        slave = np.fft.ifft2(np.fft.fft2(master) * np.exp(0.7j - 2j * np.pi * ramp))
        cfg = PixelTrackConfig(registration="two_stage")
        _, dbg = track_complex_shift(master, slave, (64, 64), cfg)
        self.assertAlmostEqual(dbg["shift_range_px"], 0.0432, places=5)
        self.assertAlmostEqual(dbg["shift_azimuth_px"], -0.0187, places=5)
        self.assertAlmostEqual(dbg["phase_rad"], 0.7, places=5)
        self.assertAlmostEqual(dbg["coherence"], 1, places=6)
        with self.assertRaises(ValueError):
            track_complex_shift(master, slave, (63, 64), cfg)

    def test_complete_fft_coverage(self):
        data = np.arange(24).reshape(3, 8) + 1j
        cfg = SubApertureConfig(4, 4, 2, "rect")
        self.assertEqual(compute_subaperture_centers(8, cfg), [2, 6])
        np.testing.assert_allclose(sum(build_doppler_subapertures(data, cfg)), data)


def synthetic_meta():
    bursts = [
        dict(azimuth_time_seconds=t, first_valid_sample=[0] * 10, last_valid_sample=[10] * 10)
        for t in (0.0, 8.0)
    ]
    points = [
        dict(
            line=line,
            pixel=x,
            lat=20 + t + 0.01 * t * x,
            lon=30 + x,
            height=50,
            incidence=35,
            slant_range_time=0.005 + x / 1000,
            azimuth_time_seconds=t,
        )
        for line, t in [(0, 0.0), (10, 8.0), (20, 16.0)]
        for x in (0, 10)
    ]
    orbits = [
        dict(
            time_seconds=t, position=np.array([7e6, 100 * t, 0.0]), velocity=np.array([0.0, 100.0, 0.0])
        )
        for t in (-10.0, 25.0)
    ]
    return dict(
        burst_list=bursts,
        grid_points=points,
        orbits=orbits,
        azimuth_time_interval=1.0,
        number_of_samples=11,
        slant_range_time=0.005,
        range_sampling_rate=1000,
        radar_frequency=C,
        azimuth_steering_rate=np.degrees(0.05),
        azimuth_fm_rate_list=[dict(azimuth_time_seconds=5.0, t0=0.005, coeffs=[-20.0, 0.0, 0.0])],
        dc_estimate_list=[
            dict(
                azimuth_time_seconds=5.0, t0=0.005, data_coeffs=[1.0, 100.0, 0.0], geometry_coeffs=[0.0]
            )
        ],
    )


class GeometryTests(unittest.TestCase):
    def test_overlap_and_inverse(self):
        meta = synthetic_meta()
        self.assertEqual(parse_utc("1970-01-01T00:00:00").timestamp(), 0)
        a = interpolate_target(meta, 9, 3)
        b = interpolate_target(meta, 11, 3)
        self.assertEqual(a["lat"], b["lat"])
        self.assertEqual(a["azimuth_time_seconds"], b["azimuth_time_seconds"])
        self.assertAlmostEqual(a["lat"], 29.27)
        y, x = estimate_target_line_sample(meta, a["lat"], a["lon"])
        np.testing.assert_allclose([y, x], [11, 3])
        with self.assertRaises(ValueError):
            estimate_target_line_sample(meta, 0, 0)

    def test_deramp_is_crop_invariant(self):
        meta = synthetic_meta()
        tau = 0.005 + np.arange(11) / 1000
        p = tops_parameters(meta, 5, tau)
        np.testing.assert_allclose(p["effective_doppler_rate_hz_per_s"], 20 / 3)
        ref = (np.arange(11) - 5.5) * 0.1 / 20
        np.testing.assert_allclose(p["reference_time_s"], ref)
        phase = np.pi * (20 / 3) * (np.arange(10)[None, :] - 5 - ref[:, None]) ** 2
        ds = SimpleNamespace(
            chip=np.exp(1j * phase)[2:6, 1:4], meta=meta, line_bounds=(1, 4), pixel_bounds=(2, 6)
        )
        np.testing.assert_allclose(apply_tops_deramp_2d(ds), 1, atol=1e-11)
        ds.line_bounds = (8, 11)
        with self.assertRaises(ValueError):
            apply_tops_deramp_2d(ds)

    def test_frequency_centroids(self):
        meta = synthetic_meta()
        target = interpolate_target(meta, 5, 3)
        _, dbg = build_geometry(meta, target, 8, SubApertureConfig(4, 4, 2))
        freq = np.array([-2.5, 1.5]) / 8
        np.testing.assert_allclose(dbg["subaperture_relative_doppler_hz"], freq)
        np.testing.assert_allclose(dbg["subaperture_times_seconds"], 5 + freq / (20 / 3))
