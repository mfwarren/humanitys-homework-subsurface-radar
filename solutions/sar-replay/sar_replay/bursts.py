"""Sentinel-1 burst geometry and TOPS deramp, tested on synthetic metadata."""

from __future__ import annotations

import math
from datetime import datetime, timezone

import numpy as np

from .tracking import Geometry, SubApertureConfig, compute_subaperture_centers

C = 299792458.0


def parse_utc(text: str) -> datetime:
    dt = datetime.fromisoformat(text)
    return dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)


def dt_seconds(dt: datetime) -> float:
    return dt.timestamp()


def geodetic_to_ecef(lat_deg: float, lon_deg: float, h_m: float) -> np.ndarray:
    a = 6378137.0
    e2 = 6.69437999014e-3
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sin_lat = math.sin(lat)
    cos_lat = math.cos(lat)
    sin_lon = math.sin(lon)
    cos_lon = math.cos(lon)
    n = a / math.sqrt(1.0 - e2 * sin_lat * sin_lat)
    x = (n + h_m) * cos_lat * cos_lon
    y = (n + h_m) * cos_lat * sin_lon
    z = (n * (1.0 - e2) + h_m) * sin_lat
    return np.array([x, y, z], dtype=np.float64)


def _grid(meta):
    """Use continuous azimuth time across overlapping SAFE burst rows."""
    points = meta["grid_points"]
    pixels = np.unique([p["pixel"] for p in points])
    lines = np.unique([p["line"] for p in points])
    bursts = meta["burst_list"]
    n = len(bursts[0]["first_valid_sample"])
    dt = meta["azimuth_time_interval"]
    starts = np.array([b["azimuth_time_seconds"] for b in bursts])
    # Grid rows mark burst starts, including a virtual next burst at EOF.
    # Anchor to the SLC clock (the tie-point timestamps include range delays).
    by_index = {(p["line"], p["pixel"]): p for p in points}
    times = []
    for line in lines:
        i, offset = divmod(line, n)
        if i < len(starts):
            times.append(starts[i] + offset * dt)
        else:
            times.append(
                starts[-1]
                + (
                    by_index[line, pixels[0]]["azimuth_time_seconds"]
                    - by_index[(i - 1) * n, pixels[0]]["azimuth_time_seconds"]
                )
            )
    keys = ("lat", "lon", "height", "incidence", "slant_range_time")
    values = np.array([[[by_index[line, x][k] for k in keys] for x in pixels] for line in lines])
    return np.asarray(times), pixels, values


def _bilinear(grid, t, x):
    times, pixels, values = grid
    i = np.clip(np.searchsorted(times, t) - 1, 0, len(times) - 2)
    j = np.clip(np.searchsorted(pixels, x) - 1, 0, len(pixels) - 2)
    dt, dx = times[i + 1] - times[i], pixels[j + 1] - pixels[j]
    a, b = (t - times[i]) / dt, (x - pixels[j]) / dx
    v00, v01 = values[i, j : j + 2]
    v10, v11 = values[i + 1, j : j + 2]
    u = v00 + b * (v01 - v00)
    v = v10 + b * (v11 - v10)
    deriv = np.column_stack(((v - u) / dt, ((1 - a) * (v01 - v00) + a * (v11 - v10)) / dx))
    return u + a * (v - u), deriv


def estimate_target_line_sample(meta: dict, target_lat: float, target_lon: float) -> tuple[float, float]:
    grid = _grid(meta)
    times, pixels, values = grid
    target = np.array([target_lat, target_lon])
    dist = np.linalg.norm(values[:, :, :2] - target, axis=2)
    i, j = np.unravel_index(dist.argmin(), dist.shape)
    t, x = times[i], float(pixels[j])
    for _ in range(8):
        v, jac = _bilinear(grid, t, x)
        if np.max(np.abs(v[:2] - target)) < 1e-7:
            break
        dt, dx = np.linalg.solve(jac[:2], target - v[:2])
        t, x = t + dt, x + dx
    else:
        raise ValueError("Geolocation inversion did not converge")

    candidates = []
    for i, burst in enumerate(meta["burst_list"]):
        n = len(burst["first_valid_sample"])
        row = (t - burst["azimuth_time_seconds"]) / meta["azimuth_time_interval"]
        r = round(row)
        if (
            0 <= r < n
            and 0 <= burst["first_valid_sample"][r] <= round(x) <= burst["last_valid_sample"][r]
        ):
            candidates.append((abs(row - (n - 1) / 2), i * n + row))
    if not candidates:
        raise ValueError("Target outside valid burst samples")
    return float(min(candidates)[1]), float(x)


def clip_target_to_valid_burst(meta: dict, line: float, pixel: float) -> tuple[int, int, dict]:
    n = len(meta["burst_list"][0]["first_valid_sample"])
    i, r = divmod(round(line), n)
    if not 0 <= i < len(meta["burst_list"]):
        raise ValueError("Line outside scene")
    burst = meta["burst_list"][i]
    first, last = burst["first_valid_sample"][r], burst["last_valid_sample"][r]
    if not 0 <= first <= round(pixel) <= last:
        raise ValueError("Invalid burst sample")
    return (
        round(line),
        round(pixel),
        {
            "burst_index": i,
            "line_within_burst": r,
            "first_valid_sample": first,
            "last_valid_sample": last,
        },
    )


def interpolate_orbit(orbits: list[dict], t_seconds: float) -> tuple[np.ndarray, np.ndarray]:
    # Cubic Hermite interpolation preserves curvature between 10 s state vectors.
    times = [o["time_seconds"] for o in orbits]
    if not times[0] <= t_seconds <= times[-1]:
        raise ValueError("Time outside orbit coverage")
    i = max(0, np.searchsorted(times, t_seconds) - 1)
    a, b = orbits[i : i + 2]
    dt = times[i + 1] - times[i]
    u = (t_seconds - times[i]) / dt
    delta = b["position"] - a["position"]
    v0, v1 = a["velocity"], b["velocity"]
    c2 = 3 * delta - dt * (2 * v0 + v1)
    c3 = dt * (v0 + v1) - 2 * delta
    return (a["position"] + u * (dt * v0 + u * (c2 + u * c3)), v0 + u * (2 * c2 + 3 * u * c3) / dt)


def interpolate_target(meta: dict, line: float, pixel: float) -> dict:
    n = len(meta["burst_list"][0]["first_valid_sample"])
    i = int(line // n)
    if not 0 <= i < len(meta["burst_list"]) or not 0 <= pixel < meta["number_of_samples"]:
        raise ValueError("Point outside scene")
    start = meta["burst_list"][i]["azimuth_time_seconds"]
    dt = meta["azimuth_time_interval"]
    t = start + (line - i * n) * dt
    v, _ = _bilinear(_grid(meta), t, pixel)
    return dict(
        zip(("lat", "lon", "height", "incidence_deg", "slant_range_time"), map(float, v)),
        azimuth_time_seconds=t,
        burst_mid_seconds=start + n * dt / 2,
    )


def interpolate_azimuth_fm_rate(
    meta: dict, t_seconds: float, slant_range_time: float | np.ndarray
) -> float | np.ndarray:
    nearest = min(
        meta["azimuth_fm_rate_list"], key=lambda item: abs(item["azimuth_time_seconds"] - t_seconds)
    )
    delta_tau = slant_range_time - nearest["t0"]
    c0, c1, c2 = nearest["coeffs"]
    return c0 + c1 * delta_tau + c2 * delta_tau * delta_tau


def evaluate_polynomial(coeffs: list[float], x):
    return sum(coeff * (x**power) for power, coeff in enumerate(coeffs))


def interpolate_dc_estimate(meta: dict, t_seconds: float, slant_range_time: float | np.ndarray) -> dict:
    nearest = min(
        meta["dc_estimate_list"], key=lambda item: abs(item["azimuth_time_seconds"] - t_seconds)
    )
    delta_tau = slant_range_time - nearest["t0"]
    return {
        "azimuth_time_seconds": nearest["azimuth_time_seconds"],
        "data_dc_hz": evaluate_polynomial(nearest["data_coeffs"], delta_tau),
        "geometry_dc_hz": evaluate_polynomial(nearest["geometry_coeffs"], delta_tau),
    }


def tops_parameters(meta: dict, mid_time: float, tau):
    """ESA COPE-GSEG-EOPG-TN-14-0025 rev 3, equations 2–7. tau in seconds."""
    _, velocity = interpolate_orbit(meta["orbits"], mid_time)
    speed = float(np.linalg.norm(velocity))
    steering = math.radians(meta["azimuth_steering_rate"])
    ks = 2 * speed * steering * meta["radar_frequency"] / C
    ref_tau = meta["slant_range_time"] + meta["number_of_samples"] / (2 * meta["range_sampling_rate"])
    ka = interpolate_azimuth_fm_rate(meta, mid_time, tau)
    dc = interpolate_dc_estimate(meta, mid_time, tau)
    ka_ref = interpolate_azimuth_fm_rate(meta, mid_time, ref_tau)
    dc_ref = interpolate_dc_estimate(meta, mid_time, ref_tau)["data_dc_hz"]
    if ks == 0 or ka_ref == 0 or np.any(ka == 0) or np.any(np.abs(ka - ks) < 1e-9):
        raise ValueError("Undefined TOPS Doppler rate")
    return {
        "azimuth_speed_mps": speed,
        "steering_rate_rad_per_s": steering,
        "steering_doppler_rate_hz_per_s": ks,
        "effective_doppler_rate_hz_per_s": ka * ks / (ka - ks),
        "reference_time_s": -dc["data_dc_hz"] / ka + dc_ref / ka_ref,
        "azimuth_fm_rate_hz_per_s": ka,
        "dc_estimate": dc,
    }


def build_geometry(
    meta: dict, target: dict, n_azimuth: int, cfg: SubApertureConfig
) -> tuple[Geometry, dict]:
    wavelength = C / meta["radar_frequency"]
    incidence = math.radians(target["incidence_deg"])
    slant_range_m = 0.5 * C * target["slant_range_time"]
    target_ecef = geodetic_to_ecef(target["lat"], target["lon"], target["height"])
    sub_centers = compute_subaperture_centers(n_azimuth, cfg)
    doppler_rates = tops_parameters(meta, target["burst_mid_seconds"], target["slant_range_time"])
    dc = doppler_rates["dc_estimate"]
    ref_pos, ref_vel = interpolate_orbit(meta["orbits"], target["azimuth_time_seconds"])
    los_ref = target_ecef - ref_pos
    los_ref /= np.linalg.norm(los_ref)
    az_dir = ref_vel - np.dot(ref_vel, los_ref) * los_ref
    az_dir /= np.linalg.norm(az_dir)
    cross_track_dir = np.cross(los_ref, az_dir)
    cross_track_dir /= np.linalg.norm(cross_track_dir)
    kt = doppler_rates["effective_doppler_rate_hz_per_s"]

    baselines = []
    sub_times = []
    sub_freqs = []
    absolute_freqs = []
    # Mask centroid in shifted SLC FFT bins. Even windows straddle two bins.
    df = 1.0 / (n_azimuth * meta["azimuth_time_interval"])
    for center in sub_centers:
        bin_center = center - cfg.width_bins // 2 + (cfg.width_bins - 1) / 2
        f_rel = (bin_center - n_azimuth // 2) * df
        f_abs = dc["data_dc_hz"] + f_rel
        t_offset = f_rel / kt
        t_sub = target["azimuth_time_seconds"] + t_offset
        pos_k, _ = interpolate_orbit(meta["orbits"], t_sub)
        baseline = pos_k - ref_pos
        baseline_proj = baseline - np.dot(baseline, los_ref) * los_ref
        baselines.append(float(np.dot(baseline_proj, cross_track_dir)))
        sub_times.append(t_sub)
        sub_freqs.append(f_rel)
        absolute_freqs.append(f_abs)

    geom = Geometry(
        wavelength=wavelength,
        slant_ranges=np.full(len(sub_centers), slant_range_m, dtype=np.float64),
        baselines_perp=np.asarray(baselines, dtype=np.float64),
        incidence_angles=np.full(len(sub_centers), incidence, dtype=np.float64),
    )
    debug = {
        "subaperture_centers": sub_centers,
        "subaperture_relative_doppler_hz": sub_freqs,
        "subaperture_absolute_doppler_hz": absolute_freqs,
        "subaperture_times_seconds": sub_times,
        "baselines_perp_m": baselines,
        "slant_range_m": slant_range_m,
        "incidence_deg": target["incidence_deg"],
        "slc_bin_spacing_hz": df,
        "time_model": "Relative SLC frequency / focused TOPS rate (proxy only)",
        **doppler_rates,
    }
    return geom, debug


def apply_tops_deramp_2d(dataset, *, constant_range=False) -> np.ndarray:
    """Remove the focused burst chirp (ESA eq. 14), without DC demodulation."""
    meta = dataset.meta
    lines = np.arange(*dataset.line_bounds)
    pixels = np.arange(*dataset.pixel_bounds)
    n = len(meta["burst_list"][0]["first_valid_sample"])
    burst = int(lines[0] // n)
    if lines[-1] // n != burst:
        raise ValueError("Deramp each burst separately")
    dt = meta["azimuth_time_interval"]
    mid = meta["burst_list"][burst]["azimuth_time_seconds"] + n * dt / 2
    eta = (lines - burst * n - n / 2) * dt
    if constant_range:
        pixels = pixels[[dataset.default_local_point[1]]]
    tau = meta["slant_range_time"] + pixels / meta["range_sampling_rate"]
    params = tops_parameters(meta, mid, tau)
    kt = params["effective_doppler_rate_hz_per_s"]
    ref = params["reference_time_s"]
    phase = np.pi * kt[:, None] * (eta[None, :] - ref[:, None]) ** 2
    return dataset.chip * np.exp(-1j * phase)
