import pytest
from science.vetting.drift import compare_clock


def test_period_correction_anchored_to_discovery_sector():
    anchor, cycles, shift = compare_clock(2, 10, 2.001, 20.1, 220.1)
    assert (anchor, cycles) == (20, 100)
    assert shift == pytest.approx(.1)
    assert compare_clock(2, 10, 1.999, 20.1, 220.1)[2] == pytest.approx(-.1)
