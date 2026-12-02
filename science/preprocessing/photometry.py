"""Conservative normalization and gap-aware median detrending."""

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import median_filter

from science.preprocessing.local_trends import biweight_trend, truncated_median


@dataclass
class Prepared:
    time: np.ndarray
    normalized: np.ndarray
    trend: np.ndarray
    flux: np.ndarray
    error: np.ndarray
    segments: list
    summary: dict


def prepare(observation, config):
    flux = observation.photometry[config["flux"]]
    error = observation.photometry[f'{config["flux"]}_ERR']
    valid = np.isfinite(observation.time) & np.isfinite(flux) & np.isfinite(error) & (error > 0)
    mask = valid & (observation.quality == 0)
    if np.count_nonzero(mask) < 10:
        raise ValueError("Fewer than 10 valid quality-zero cadences")
    time, flux, error = observation.time[mask], flux[mask], error[mask]
    order = np.argsort(time)
    time, flux, error = time[order], flux[order], error[order]
    steps = np.diff(time)
    if np.any(steps <= 0):
        raise ValueError("Duplicate or unordered timestamps")
    cadence_days = observation.headers["nominal_cadence_seconds"] / 86400
    breaks = np.flatnonzero(steps > config["gap_factor"] * cadence_days) + 1
    edges = [0, *breaks.tolist(), len(time)]
    segments = [slice(start, end) for start, end in zip(edges[:-1], edges[1:])]
    median = np.median(flux)
    if median <= 0:
        raise ValueError("Nonpositive sector median flux")
    normalized = flux / median
    window_points = 2 * round(config["trend_window_days"] / cadence_days / 2) + 1
    # The first pilot configuration predates explicit edge-mode selection.
    edge_mode = config.get("trend_edge_mode", "nearest")
    if edge_mode not in {"reflect", "nearest", "truncated", "biweight"}:
        raise ValueError("Unsupported trend method")
    half_window = config["trend_window_days"] / 2
    trend = np.ones_like(normalized)
    short_segments = 0
    for segment in segments:
        local = normalized[segment]
        # Do not estimate trends on fragments shorter than the configured filter.
        if len(local) < window_points:
            short_segments += 1
        elif edge_mode == "truncated":
            trend[segment] = truncated_median(time[segment], local, half_window)
        elif edge_mode == "biweight":
            trend[segment] = biweight_trend(time[segment], local, half_window,
                                            config["biweight_anchor_minutes"] / 1440,
                                            config["biweight_tuning"])
        else:
            trend[segment] = median_filter(local, size=window_points, mode=edge_mode)
    if np.any(~np.isfinite(trend) | (trend <= 0)):
        raise ValueError("Median trend contains invalid or nonpositive values")
    summary = {
        "original_rows": len(observation.time), "retained_rows": len(time),
        "invalid_rows": int((~valid).sum()), "flagged_otherwise_valid_rows": int((valid & ~mask).sum()),
        "normalization_electrons_per_second": float(median),
        "trend_window_cadences": window_points, "segments": len(segments),
        "segments_too_short_for_trend": short_segments,
        "gaps": [{"left_btjd": float(time[i - 1]), "right_btjd": float(time[i]),
                  "duration_days": float(time[i] - time[i - 1])} for i in breaks],
        "baseline_days": float(time[-1] - time[0]),
        "retained_cadences_over_nominal_grid": float(len(time) / (1 + (time[-1] - time[0]) / cadence_days)),
    }
    return Prepared(time, normalized, trend, normalized / trend,
                    (error / median) / trend, segments, summary)
