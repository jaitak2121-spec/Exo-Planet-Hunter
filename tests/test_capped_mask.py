import numpy as np

from science.detection.bls import phase_days
from science.multiplanet.capped_mask import cap_mask


def test_cap_restores_observations_across_an_entirely_masked_orbit():
    times = np.arange(1200) / 1000
    keep, audit = cap_mask(times, dict(period_days=0.4, epoch_btjd=0.05, duration_hours=6))
    assert audit["original_retained"] == 0
    assert 0.77 < keep.mean() < 0.83
    assert not keep[50]


def test_narrow_mask_matches_original_exactly():
    times = np.arange(2000) / 1000
    peak = dict(period_days=1.7, epoch_btjd=.7, duration_hours=1.2)
    keep, audit = cap_mask(times, peak)
    np.testing.assert_array_equal(keep, abs(phase_days(times,1.7,.7)) > 1.2/24)
    assert audit["original_retained"] == audit["capped_retained"]
