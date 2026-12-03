import numpy as np

from science.preprocessing.photometry import Prepared
from science.vetting.mask_toi270 import C_EPOCH, select_samples


def test_mask_keeps_flux_and_splits_at_removed_rows_and_sector_boundary():
    curves = []
    for start in (C_EPOCH, C_EPOCH+1):
        time = start + np.arange(-4, 5)/24
        flux = np.arange(9)
        curves.append(Prepared(time, flux, flux, flux, flux, [slice(0,9)], {}))
    result = select_samples(curves, True)
    expected = np.abs(curves[0].time-C_EPOCH) > 2/24
    np.testing.assert_array_equal(result.flux, np.r_[np.arange(9)[expected],np.arange(9)])
    assert len(result.segments) == 3
    assert result.time[result.segments[-1]].tolist() == curves[1].time.tolist()
