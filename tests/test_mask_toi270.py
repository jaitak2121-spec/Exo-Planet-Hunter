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


def test_second_mask_removes_d_center_and_preserves_other_samples():
    from science.vetting.mask_toi270 import D_EPOCH

    time = np.array([C_EPOCH, C_EPOCH+.3, D_EPOCH, D_EPOCH+.3])
    flux = np.arange(4)
    curve = Prepared(time, flux, flux, flux, flux, [slice(0,2),slice(2,4)], {})
    result = select_samples([curve], True, mask_d=True)
    np.testing.assert_array_equal(result.flux, [1,3])
    assert result.segments == [slice(0,1),slice(1,2)]
