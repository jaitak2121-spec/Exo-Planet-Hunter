from types import SimpleNamespace

import numpy as np

from science.multiplanet.cross_system import score, select


def test_three_sector_cycle_order_and_alias_recovery():
    sectors = []
    for origin in (0, 6, 54):
        events = [dict(status="accepted", cycle=i, center=1900. + 2*(origin+i)) for i in (0, 1, 3)]
        sectors.append(dict(strong=dict(period_days=4.3), residual=dict(period_days=2., duration_hours=2),
                            events=events))
    result = select(sectors)
    assert result["status"] == "fit"
    for model in result["winners"].values():
        assert model["gaps"] == [6, 48]
        assert model["rms_minutes"] < 1e-6
    assert all(row["gaps"][0] > 3 for row in result["scores"])


def test_scoring_a_frozen_clock_preserves_signed_offsets():
    time = np.arange(100, 112, 2/1440)
    lc = SimpleNamespace(time=time, flux=np.ones(len(time)))
    centers = [102 + 5/1440, 108 - 17/1440]
    result = score(lc, centers, dict(coefficients=[100., 2., 0., 0.], frequency=0.), .1)
    np.testing.assert_allclose(result["signed_minutes"], [5., -17.])
    np.testing.assert_allclose(result["mae_minutes"], 11.)
    assert result["passes"] is False
