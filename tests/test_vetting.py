import numpy as np
from science.vetting.phase4 import events, contrast

def test_local_depth_and_missing_baseline():
    t = np.arange(0, 8, .001)
    phase = (t + .5) % 1 - .5
    flux = 1 - .01 * (abs(phase) < .05)
    depths = events(t, flux, 1, 0, .1)
    assert len(depths) == 7
    np.testing.assert_allclose([v for _,v in depths], .01)
    assert events(t[abs(phase)<.04],flux[abs(phase)<.04],1,0,.1) == []
    assert contrast([.01,.02]) is None
