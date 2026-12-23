"""Complex patch tracking and overlapping aperture synthesis."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.fft import fft, fftshift, ifft, ifftshift


@dataclass
class Geometry:
    wavelength: float  # radar wavelength (m)
    slant_ranges: np.ndarray  # shape [K]
    baselines_perp: np.ndarray  # shape [K]
    incidence_angles: np.ndarray  # shape [K], radians


@dataclass
class SubApertureConfig:
    width_bins: int  # Doppler window width
    step_bins: int  # Doppler shift step
    n_apertures: int  # number of sub-aperture positions
    taper: str = "hann"  # taper for Doppler windows


def _make_1d_window(n: int, kind: str) -> np.ndarray:
    if kind == "hann":
        return np.hanning(n)
    if kind == "rect":
        return np.ones(n)
    raise ValueError(f"Unsupported taper: {kind}")


def compute_subaperture_centers(n_azimuth: int, cfg: SubApertureConfig) -> list[int]:
    if not 1 <= cfg.width_bins <= n_azimuth or min(cfg.step_bins, cfg.n_apertures) < 1:
        raise ValueError("Invalid Doppler window, step or count")
    starts = range(0, n_azimuth - cfg.width_bins + 1, cfg.step_bins)
    return [left + cfg.width_bins // 2 for left in starts[: cfg.n_apertures]]


def build_doppler_subapertures(
    slc: np.ndarray,
    cfg: SubApertureConfig,
) -> list[np.ndarray]:
    """
    Create K low-resolution SLC images by sliding a Doppler window
    along the azimuth-frequency axis of the focused SLC spectrum.
    """
    if slc.ndim != 2:
        raise ValueError("slc must be a 2D complex array [range, azimuth]")

    # Only azimuth is filtered. The range FFT and inverse would cancel.
    centers = compute_subaperture_centers(slc.shape[1], cfg)
    spec = fftshift(fft(slc, axis=1), axes=1)
    window = _make_1d_window(cfg.width_bins, cfg.taper)
    filtered = np.zeros_like(spec)
    sub_slcs = []
    for center in centers:
        left = center - cfg.width_bins // 2
        band = slice(left, left + cfg.width_bins)
        filtered[:, band] = spec[:, band] * window
        sub_slcs.append(ifft(ifftshift(filtered, axes=1), axis=1))
        filtered[:, band] = 0
    return sub_slcs


@dataclass
class PixelTrackConfig:
    patch_radius: int = 6
    search_radius: int = 4
    registration: str = "magnitude"


def estimate_subpixel_peak(values: np.ndarray, peak_idx: int) -> float:
    if peak_idx <= 0 or peak_idx >= len(values) - 1:
        return float(peak_idx)
    left = float(values[peak_idx - 1])
    center = float(values[peak_idx])
    right = float(values[peak_idx + 1])
    denom = left - 2.0 * center + right
    if abs(denom) < 1e-12:
        return float(peak_idx)
    return float(peak_idx + 0.5 * (left - right) / denom)


def track_complex_shift(
    master: np.ndarray, slave: np.ndarray, pixel: tuple[int, int], cfg: PixelTrackConfig
) -> tuple[dict, dict]:
    if cfg.registration == "two_stage":
        return track_two_stage(master, slave, pixel)
    if cfg.registration != "magnitude":
        raise ValueError(f"Unknown registration method: {cfg.registration}")
    r, a = pixel
    pr = cfg.patch_radius
    sr = cfg.search_radius
    nr, na = master.shape
    r0 = max(pr + sr, min(nr - pr - sr - 1, r))
    a0 = max(pr + sr, min(na - pr - sr - 1, a))

    master_patch = master[r0 - pr : r0 + pr + 1, a0 - pr : a0 + pr + 1]
    template = np.abs(master_patch)
    template = template - template.mean()
    template_norm = float(np.linalg.norm(template) + 1e-12)

    score_map = np.full((2 * sr + 1, 2 * sr + 1), -np.inf, dtype=np.float64)
    phase_map = np.zeros_like(score_map, dtype=np.float64)
    coherence_map = np.zeros_like(score_map, dtype=np.float64)

    for ir, dr in enumerate(range(-sr, sr + 1)):
        for ia, da in enumerate(range(-sr, sr + 1)):
            patch = slave[r0 + dr - pr : r0 + dr + pr + 1, a0 + da - pr : a0 + da + pr + 1]
            mag = np.abs(patch)
            mag = mag - mag.mean()
            norm = float(np.linalg.norm(mag) + 1e-12)
            score_map[ir, ia] = float(np.sum(template * mag) / (template_norm * norm))
            coherence = np.vdot(master_patch, patch) / np.sqrt(
                (np.vdot(master_patch, master_patch).real + 1e-12) * (np.vdot(patch, patch).real + 1e-12)
            )
            phase_map[ir, ia] = float(np.angle(coherence))
            coherence_map[ir, ia] = float(np.abs(coherence))

    peak_r, peak_a = np.unravel_index(np.argmax(score_map), score_map.shape)
    sub_r = estimate_subpixel_peak(score_map[:, peak_a], peak_r) - sr
    sub_a = estimate_subpixel_peak(score_map[peak_r, :], peak_a) - sr
    corr = float(score_map[peak_r, peak_a])
    phase = float(phase_map[peak_r, peak_a])
    coherence = float(coherence_map[peak_r, peak_a])

    return _observables(sub_a, sub_r, corr, phase, coherence)


def _dft_peak(reference, moving):
    """Refine a circular complex correlation peak on successive decimal grids."""
    cross = np.fft.fft2(moving) * np.conj(np.fft.fft2(reference))
    shape = np.array(cross.shape)
    integer = np.array(np.unravel_index(np.abs(np.fft.ifft2(cross)).argmax(), shape))
    shift = (integer + shape // 2) % shape - shape // 2
    fy, fx = [2j * np.pi * np.fft.fftfreq(n) for n in shape]
    for step in (0.1, 0.01, 0.001, 0.0001):
        offsets = step * np.arange(-10, 11)
        y = np.exp(np.outer(shift[0] + offsets, fy))
        x = np.exp(np.outer(shift[1] + offsets, fx))
        response = y @ cross @ x.T
        peak = np.unravel_index(np.abs(response).argmax(), response.shape)
        shift = shift + offsets[list(peak)]
    norm = reference.size * np.linalg.norm(reference) * np.linalg.norm(moving)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("Complex registration needs finite, nonzero patches")
    return shift, response[peak] / norm


def track_two_stage(master, slave, pixel):
    """Canini-style 128² alignment and 24 azimuth × 32 range residual.

    The native arrays here are range × azimuth, the transpose of the ICEYE replay.
    A 0.0001 px grid interval is not an accuracy guarantee.
    """
    r, a = pixel
    if master.shape != slave.shape or not (
        64 <= r <= master.shape[0] - 64 and 64 <= a <= master.shape[1] - 64
    ):
        raise ValueError("Need a complete 128 × 128 patch in each look")
    patch = np.s_[r - 64 : r + 64, a - 64 : a + 64]
    ref, mov = master[patch], slave[patch]
    initial, _ = _dft_peak(ref, mov)
    f = np.fft.fftfreq(128)
    phase = initial[0] * f[:, None] + initial[1] * f[None, :]
    aligned = np.fft.ifft2(np.fft.fft2(mov) * np.exp(2j * np.pi * phase))
    core = np.s_[48:80, 52:76]
    residual, response = _dft_peak(ref[core], aligned[core])
    dr, da = initial + residual
    return _observables(da, dr, abs(response), np.angle(response), abs(response))


def _observables(sub_a, sub_r, corr, phase, coherence):
    obs = {
        "complex": complex(sub_a, sub_r) * np.exp(1j * phase),
        "azimuth": complex(sub_a, 0.0),
        "range": complex(sub_r, 0.0),
        "phase": np.exp(1j * phase),
        "coherence": complex(coherence, 0.0),
        "azimuth_phase": complex(sub_a, 0.0) * np.exp(1j * phase),
    }
    debug = {
        "shift_azimuth_px": float(sub_a),
        "shift_range_px": float(sub_r),
        "correlation": corr,
        "phase_rad": phase,
        "coherence": coherence,
    }
    return obs, debug


def detrend_series(y: np.ndarray, mode: str) -> np.ndarray:
    if mode == "none":
        return y
    if mode == "mean":
        return y - np.mean(y)
    if mode == "linear":
        t = np.arange(len(y), dtype=np.float64)
        design = np.c_[t, np.ones_like(t)]
        coef_real, *_ = np.linalg.lstsq(design, y.real, rcond=None)
        coef_imag, *_ = np.linalg.lstsq(design, y.imag, rcond=None)
        trend = (design @ coef_real) + 1j * (design @ coef_imag)
        return y - trend
    if mode == "first_difference":
        return np.diff(y, prepend=y[:1])
    raise ValueError(f"Unsupported detrend mode: {mode}")


def build_displacement_series(
    sub_slcs: list[np.ndarray],
    pixel: tuple[int, int],
    cfg: PixelTrackConfig,
    observable: str = "complex",
    pair_stride: int = 1,
    series_mode: str = "cumulative",
    detrend_mode: str = "mean",
) -> tuple[np.ndarray, list[dict], list[int]]:
    if not 1 <= pair_stride < len(sub_slcs):
        raise ValueError("pair_stride must be positive and smaller than the stack")
    if series_mode not in ("cumulative", "incremental"):
        raise ValueError(f"Unsupported series mode: {series_mode}")
    series = [0.0j]
    observation_indices = [0]
    debug = []
    # A stride-s measurement is x[j] - x[j-s]. Anchor the s chains
    # using adjacent pairs, then add each lag to its own starting value.
    cumulative = series_mode == "cumulative"
    for end in range(1 if cumulative else pair_stride, len(sub_slcs)):
        start = end - pair_stride if end >= pair_stride else end - 1
        obs, dbg = track_complex_shift(sub_slcs[start], sub_slcs[end], pixel, cfg)
        value = obs[observable]
        series.append(series[start] + value if cumulative else value)
        observation_indices.append(end)
        debug.append({"pair": [start, end], **dbg})
    y = np.asarray(series, dtype=np.complex128)
    y = detrend_series(y, detrend_mode)
    return y, debug, observation_indices
