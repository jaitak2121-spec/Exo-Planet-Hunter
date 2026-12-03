"""Weighted Astropy BLS with a fixed blind search grid and coverage diagnostics."""

import numpy as np
from astropy.timeseries import BoxLeastSquares


def phase_days(time, period, epoch):
    return (time - epoch + period / 2) % period - period / 2


def search(prepared, config, *, period_grid=None):
    time, flux, error = prepared.time, prepared.flux, prepared.error
    baseline = time[-1] - time[0]
    duration = np.asarray(config["durations_hours"]) / 24
    minimum = config["period_min_days"]
    maximum = min(config["period_max_days"], baseline / (config["minimum_transits"] - 1))
    if not 0 < min(duration) <= max(duration) < minimum < maximum:
        raise ValueError("Search durations and period bounds are incompatible with the data")
    model = BoxLeastSquares(time, flux, dy=error)
    if period_grid is None:
        grid = model.autoperiod(duration, minimum_period=minimum, maximum_period=maximum,
                                frequency_factor=config["frequency_factor"])
    else:
        grid = np.asarray(period_grid, dtype=float)
        if grid.ndim != 1 or not np.all(np.isfinite(grid)) or np.any(np.diff(grid) <= 0):
            raise ValueError("Explicit period grid must be finite and strictly increasing")
    # Astropy rounds a grid endpoint to the nearest frequency step.
    grid = grid[(grid >= minimum) & (grid <= maximum)]
    if grid.size == 0:
        raise ValueError("No trial periods inside the configured bounds")
    scan = model.power(grid, duration, objective="likelihood")
    i = int(np.nanargmax(scan.power))
    period, epoch, width = float(scan.period[i]), float(scan.transit_time[i]), float(scan.duration[i])
    phase = phase_days(time, period, epoch)
    in_transit = np.abs(phase) < width / 2
    cycles = np.rint((time - epoch) / period).astype(int)
    centers = np.arange(
        np.ceil((time[0] - epoch - width / 2) / period),
        np.floor((time[-1] - epoch + width / 2) / period) + 1,
        dtype=int,
    )
    unique, counts = np.unique(cycles[in_transit], return_counts=True)
    counts_by_cycle = dict(zip(unique.tolist(), counts.tolist()))
    events = [
        {"cycle": int(cycle), "center_btjd": float(epoch + cycle * period),
         "in_transit_cadences": counts_by_cycle.get(int(cycle), 0)}
        for cycle in centers
    ]
    observed = sum(event["in_transit_cadences"] >= config["minimum_cadences_per_event"] for event in events)
    result = {
        "period_days": period, "epoch_btjd": epoch, "duration_hours": width * 24,
        "depth_fraction": float(scan.depth[i]), "depth_formal_error_fraction": float(scan.depth_err[i]),
        "power_log_likelihood_improvement": float(scan.power[i]), "depth_snr": float(scan.depth_snr[i]),
        "minimum_tested_period_days": float(grid.min()), "maximum_tested_period_days": float(grid.max()),
        "trial_period_count": len(grid), "expected_events_overlapping_baseline": len(events),
        "observed_events": observed, "passes_event_coverage": observed >= config["minimum_transits"],
        "events": events, "signal_type": "transit-like signal",
    }
    arrays = {
        "period_days": scan.period, "power": scan.power, "duration_days": scan.duration,
        "epoch_btjd": scan.transit_time, "depth_fraction": scan.depth,
        "phase_days": phase, "model_flux": model.model(time, period, width, epoch),
    }
    return result, arrays
