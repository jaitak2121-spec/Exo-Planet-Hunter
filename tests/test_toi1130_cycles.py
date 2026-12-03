import numpy as np

from science.multiplanet.toi1130_cycles import fit_counts


def test_recovers_integer_between_first_observed_events_with_gaps():
    local=np.array([0,2,4,0,1,3])
    sector=np.array([0,0,0,1,1,1])
    times=2040+(local+137*sector)*4.02
    best=fit_counts(local,sector,times,range(135,140))[0]
    assert best["count"]==137
    assert best["rms_minutes"]<1e-7
    np.testing.assert_allclose(best["period_days"],4.02)
