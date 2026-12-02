"""Coverage-aware recovery metrics used only after a blind search."""

import numpy as np

from science.detection.bls import phase_days


def mad_sigma(values):
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def peak_score(prepared, candidate, arrays, cadence_days):
    width = candidate["duration_hours"] / 24
    blocks = []
    for segment in prepared.segments:
        time = prepared.time[segment]
        phase = arrays["phase_days"][segment]
        flux = prepared.flux[segment]
        index = np.floor((time - time[0]) / width).astype(int)
        number = np.bincount(index)
        transits = np.bincount(index, weights=(np.abs(phase) < width / 2).astype(int))
        means = np.bincount(index, weights=flux)
        good = (number >= max(2, width / cadence_days / 2)) & (transits == 0)
        blocks.extend((means[good] / number[good]).tolist())
    formal = candidate["depth_formal_error_fraction"]
    scatter = mad_sigma(blocks) if len(blocks) >= 10 else None
    error = formal if scatter is None else max(formal, scatter / np.sqrt(max(1, candidate["observed_events"])))
    return float(candidate["depth_fraction"] / error), scatter, len(blocks)


def truth_coverage(time, period, epoch, width, count, candidate=None):
    phase = phase_days(time, period, epoch)
    cycle = np.rint((time - epoch) / period).astype(int)
    in_truth = np.abs(phase) < width / 2
    if candidate is not None:
        folded = phase_days(time, candidate["period_days"], candidate["epoch_btjd"])
        in_truth &= np.abs(folded) < candidate["duration_hours"] / 48
    cycles, counts = np.unique(cycle[in_truth], return_counts=True)
    return cycles[counts >= count]


def match_peak(time, candidate, period, epoch, width, search, evaluation):
    fitted = candidate["period_days"]
    tolerance = evaluation["period_relative_tolerance"]
    ratio = fitted / period
    direct = abs(ratio - 1) <= tolerance
    harmonic = next((factor for factor in evaluation["harmonics"]
                     if abs(ratio / factor - 1) <= tolerance), None)
    coverage = len(truth_coverage(time, period, epoch, width, search["minimum_cadences_per_event"]))
    overlap = len(truth_coverage(time, period, epoch, width, search["minimum_cadences_per_event"], candidate))
    center = time[len(time) // 2]
    ref_center = epoch + np.rint((center - epoch) / period) * period
    offset = -float(phase_days(ref_center, fitted, candidate["epoch_btjd"]))
    threshold = candidate["score"] >= evaluation["score_threshold"]
    bounded = candidate["minimum_tested_period_days"] <= period <= candidate["maximum_tested_period_days"]
    epoch_match = abs(offset) <= width * evaluation["epoch_tolerance_durations"]
    min_events = search["minimum_transits"]
    if not bounded:
        status = "outside_grid"
    elif coverage < min_events:
        status = "insufficient_truth_coverage"
    elif not direct:
        status = "harmonic" if harmonic is not None else "incorrect_period"
    elif not epoch_match:
        status = "epoch_mismatch"
    elif overlap < min_events or not candidate["passes_event_coverage"]:
        status = "insufficient_matching_events"
    elif not threshold:
        status = "below_score_threshold"
    else:
        status = "recovered"
    return {
        "outcome": status, "direct_period_match": direct, "harmonic_factor": harmonic,
        "epoch_match": bool(epoch_match), "epoch_error_minutes": offset * 1440,
        "period_relative_error": abs(ratio - 1), "truth_events": coverage, "matching_events": overlap,
        "aligns": bool(bounded and direct and epoch_match and coverage >= min_events
                       and overlap >= min_events and candidate["passes_event_coverage"]),
    }
