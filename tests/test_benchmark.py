"""Focused checks for the Phase 3 scientific assumptions."""

import numpy as np
import pytest

from science.benchmark.injections import Transit, inject, transit_drop
from science.benchmark.metrics import match_peak, truth_coverage
from science.benchmark.summarize import host_interval
from science.data_access.tess import Observation
from science.preprocessing.local_trends import biweight_trend, truncated_median


def test_transit_injection_keeps_sampling_noise_errors_and_quality():
    cadence = 120 / 86400
    transit = Transit(2.35, 100, 1800, 1.4, 0.3)
    time = np.array([99.99, 100.0, 100.01, 100.32, 101.175, 102.35])
    native = 1000 + np.random.default_rng(7).normal(size=len(time))
    uncertainty = np.ones(len(time))
    quality = np.array([0, 0, 1, 0, 0, 0])
    obs = Observation(time, quality, np.arange(len(time)),
                      {"PDCSAP_FLUX": native, "PDCSAP_FLUX_ERR": uncertainty}, {})
    model = transit_drop(time, transit, cadence, 5)
    assert model[1] == pytest.approx(0.0018)
    assert model[1] == pytest.approx(model[-1])
    assert model[0] == pytest.approx(model[2])
    assert model[3] == model[4] == 0
    synthetic = inject(obs, "PDCSAP_FLUX", transit, 1000, cadence, 5)
    np.testing.assert_array_equal(synthetic.time, time)
    np.testing.assert_array_equal(synthetic.quality, quality)
    np.testing.assert_array_equal(synthetic.photometry["PDCSAP_FLUX_ERR"], uncertainty)
    np.testing.assert_allclose(synthetic.photometry["PDCSAP_FLUX"] + 1000 * model, native)


def test_truncated_median_uses_exact_observed_timestamps():
    timestamps = np.array([0, 0.03, 0.07, 0.09, 0.19, 0.21, 0.27, 0.31])
    signal = np.array([0.9, 0.9, 1.0, 1.0, 1.02, 1.02, 1.05, 0.92])
    truth = np.array([np.median(signal[np.abs(timestamps - t) <= 0.11]) for t in timestamps])
    np.testing.assert_allclose(truncated_median(timestamps, signal, 0.11), truth)


def test_biweight_rejects_isolated_outlier():
    time = np.linspace(0, 2, 241)
    values = 1 + time / 1000
    contaminated = values.copy()
    contaminated[120] += 100
    trend = biweight_trend(time, contaminated, 0.375, 0.02, 5.0)
    assert trend[120] == pytest.approx(values[120], abs=1e-4)


def test_match_distinguishes_harmonic_and_truth_coverage():
    time = np.linspace(0.001, 12, 12000)
    config = {"minimum_transits": 3, "minimum_cadences_per_event": 5}
    evaluation = {"period_relative_tolerance": 0.005, "harmonics": [0.5, 2.0],
                  "score_threshold": 7, "epoch_tolerance_durations": 0.5}
    peak = {"period_days": 2.0, "epoch_btjd": 2.002, "duration_hours": 1.2, "score": 8,
            "minimum_tested_period_days": 0.4, "maximum_tested_period_days": 8,
            "passes_event_coverage": True}
    assert match_peak(time, peak, 2.0, 2.0, 0.05, config, evaluation)["outcome"] == "recovered"
    match = match_peak(time, {**peak, "period_days": 4.0}, 2.0, 2.0, 0.05, config, evaluation)
    assert match["outcome"] == "harmonic"
    assert match["harmonic_factor"] == 2
    gated = match_peak(time, {**peak, "score": 6.0}, 2.0, 2.0, 0.05, config, evaluation)
    assert gated["outcome"] == "below_score_threshold"
    assert gated["aligns"]
    assert truth_coverage(time[time < 3], 2, 2, 0.05, 5).size == 2
    assert match_peak(time[time < 3], peak, 2.0, 2.0, 0.05, config, evaluation)["outcome"] == "insufficient_truth_coverage"


def test_bootstrap_resamples_entire_hosts():
    data = [(1, 0)] * 20 + [(2, 1)] * 20
    interval = host_interval(data, 37139, 3000)
    assert interval == dict(estimate=0.5, lower=0.0, upper=1.0, n=40, hosts=2)
    assert host_interval(data[:10], 37139, 3000)["lower"] is None
