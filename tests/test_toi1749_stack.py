from science.multiplanet.toi1749_stack import CLOCKS, GRID, analyze


def test_equal_sector_weights_and_paired_phase_controls():
    sectors = [17, 18, 19, 20]
    rows = [dict(clock=name, sector=s, phase_index=i, windows=s,
                 median_ppm=s if name=="linear" and i==0 else 0)
            for name in CLOCKS for s in sectors for i in range(GRID)]
    stats = analyze(rows, sectors)
    assert stats["linear"]["stack_ppm"] == 18.5
    assert stats["linear"]["common_rank"] == 1
    assert stats["linear"]["leave_one_out_ppm"]["20"] == 18
    assert stats["linear"]["paired_max_p"] < .05
    assert stats["modulated"]["paired_max_p"] == 1
    assert stats["modulated"]["common_rank"] == GRID
