"""Synthetic tests exercise the same code as the archival run."""

import json

from astropy.io import fits
import numpy as np
import pytest

from science.catalogues.nasa import compare
from science.data_access import tess
from science.detection.bls import phase_days, search
from science.preprocessing.photometry import prepare


SPEC = {"tic": 100100827, "sector": 2, "cadence_seconds": 120,
        "product": "tess2018234235059-s0002-0000000100100827-0121-s_lc.fits"}
PREPROCESS = {"flux": "PDCSAP_FLUX", "trend_window_days": 0.75, "trend_edge_mode": "reflect", "gap_factor": 5}
SEARCH = {
    "durations_hours": [1.0, 1.75, 2.5], "period_min_days": 0.5, "period_max_days": 3.0,
    "frequency_factor": 2.0, "minimum_cadences_per_event": 5, "minimum_transits": 3,
}
TOLERANCE = {"period_relative_tolerance": 0.005, "epoch_tolerance_durations": 0.5}


@pytest.fixture
def fixture_fits(tmp_path):
    timestamp = np.arange(1354.0, 1367.0, 120 / 86400)
    timestamp = timestamp[(timestamp < 1358.0) | (timestamp > 1360.0)]
    cadence = np.arange(len(timestamp))
    quality = np.zeros_like(cadence)
    quality[3] = 1
    flux = 1000 * (1 + 0.004 * np.sin(2 * np.pi * timestamp / 3))
    flux[np.abs(phase_days(timestamp, 1.23, 1354.3)) < 1.75 / 48] *= 0.99
    flux[5] = np.nan
    uncertainty = np.full_like(flux, 0.8)
    columns = [fits.Column(name="TIME", format="D", array=timestamp),
               fits.Column(name="CADENCENO", format="J", array=cadence),
               fits.Column(name="QUALITY", format="J", array=quality)]
    for name in tess.PHOTOMETRY:
        data = uncertainty if name.endswith("_ERR") else flux
        columns.append(fits.Column(name=name, format="D", array=data))
    hdu = fits.BinTableHDU.from_columns(columns, name="LIGHTCURVE")
    hdu.header.update(dict(TIMESYS="TDB", TIMEREF="SOLARSYSTEM", BJDREFI=2457000,
                           BJDREFF=0.0, TIMEUNIT="d", TIMEDEL=120 / 86400))
    primary = fits.PrimaryHDU()
    primary.header.update(dict(TELESCOP="TESS", TICID=SPEC["tic"], SECTOR=SPEC["sector"]))
    path = tmp_path / "synthetic.fits"
    fits.HDUList([primary, hdu]).writeto(path)
    return path


def test_fits_filter_and_preserve_gaps(fixture_fits):
    obs = tess.read_fits(fixture_fits, SPEC)
    result = prepare(obs, PREPROCESS)
    assert obs.quality[3] == 1
    assert np.isnan(obs.photometry["PDCSAP_FLUX"][5])
    assert len(result.time) == len(obs.time) - 2
    assert result.summary["invalid_rows"] == 1
    assert result.summary["flagged_otherwise_valid_rows"] == 1
    assert max(gap["duration_days"] for gap in result.summary["gaps"]) == pytest.approx(2, abs=0.01)
    assert not np.any((result.time >= 1358) & (result.time <= 1360))
    assert np.median(result.normalized) == 1


def test_fits_rejects_wrong_time_system(fixture_fits):
    with fits.open(fixture_fits, mode="update") as hdus:
        hdus["LIGHTCURVE"].header["TIMESYS"] = "UTC"
    with pytest.raises(ValueError, match="time convention"):
        tess.read_fits(fixture_fits, SPEC)


def test_fetch_reuses_verified_cache(fixture_fits, tmp_path, monkeypatch):
    cache = tmp_path / "raw"
    mock_url = "https://example.org/public"
    monkeypatch.setattr(tess, "get_public", lambda *args, **kwargs: (fixture_fits.read_bytes(), mock_url))
    _, meta = tess.fetch(SPEC, cache)
    _, cached = tess.fetch(SPEC, cache, offline=True)
    assert meta == cached
    assert json.loads((cache / f"{SPEC['product']}.json").read_text()) == meta
    (cache / SPEC["product"]).write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="checksum"):
        tess.fetch(SPEC, cache, offline=True)


def test_product_must_match_target():
    with pytest.raises(ValueError, match="matching"):
        tess.product_url(10, SPEC["sector"], SPEC["product"])


def test_blind_search_preserves_and_recovers_transit(fixture_fits):
    prepared = prepare(tess.read_fits(fixture_fits, SPEC), PREPROCESS)
    candidate, arrays = search(prepared, SEARCH)
    assert candidate["period_days"] == pytest.approx(1.23, rel=0.003)
    assert float(phase_days(candidate["epoch_btjd"], 1.23, 1354.3)) == pytest.approx(0, abs=0.02)
    assert candidate["depth_fraction"] == pytest.approx(0.01, abs=0.003)
    assert candidate["passes_event_coverage"]
    assert candidate["expected_events_overlapping_baseline"] > candidate["observed_events"]
    assert arrays["phase_days"].shape == prepared.time.shape


@pytest.mark.parametrize(("standard", "expected"), [("BJD-TDB", True), ("HJD", None), ("", None)])
def test_catalogue_epoch_uses_declared_standard(standard, expected):
    ref = {"pl_name": "Synthetic reference", "pl_orbper": "2.0",
           "pl_tranmid": "2458000.5", "pl_tsystemref": standard}
    candidate = {"period_days": 2.00001, "epoch_btjd": 1020.501, "duration_hours": 2}
    result = compare(candidate, ref, TOLERANCE)
    assert result["period_match"]
    assert result["epoch_match"] is expected
    if expected:
        assert result["epoch_residual_minutes"] == pytest.approx(1.44)


def test_reflected_trend_preserves_transit_at_segment_edge():
    time = 1354 + np.arange(1500) * 120 / 86400
    flux = np.full_like(time, 1000)
    flux[:40] *= 0.99
    quality = np.zeros(time.shape, dtype=int)
    obs = tess.Observation(
        time, quality, np.arange(len(time)),
        {"PDCSAP_FLUX": flux, "PDCSAP_FLUX_ERR": np.ones_like(time)},
        {"nominal_cadence_seconds": 120},
    )
    reflected = prepare(obs, PREPROCESS)
    nearest = prepare(obs, {**PREPROCESS, "trend_edge_mode": "nearest"})
    assert reflected.flux[:40] == pytest.approx(np.full(40, 0.99))
    assert nearest.flux[:40] == pytest.approx(np.ones(40))


def test_explicit_period_grid_reproduces_native_solution(fixture_fits):
    lc = prepare(tess.read_fits(fixture_fits, SPEC), PREPROCESS)
    expected, arrays = search(lc, SEARCH)
    actual, _ = search(lc, SEARCH, period_grid=arrays["period_days"])
    assert actual == expected
    with pytest.raises(ValueError, match="strictly increasing"):
        search(lc, SEARCH, period_grid=[1., .9])
