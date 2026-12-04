# Does TOI-1749's weak signal add up across 34 sectors?

Neither frozen clock passed the predeclared stacking test. The linear clock gave slight average brightening. The modulated clock gave 29 ppm of dimming, but phase-shifted controls produced comparable depths often enough that the result does not establish a recurring transit at that clock.

| Clock | Measurable windows | Stacked dimming (ppm) | 95% sector bootstrap interval (ppm) | Rank among 64 common phases | One-clock random-phase p | Two-clock adjusted p |
|---|---:|---:|---:|---:|---:|---:|
| Linear | 1,551 | −12.3 | −43.6 to +19.4 | 52 | 0.784 | 0.958 |
| Modulated | 1,527 | +29.2 | −5.7 to +65.9 | 6 | 0.099 | 0.181 |

The two window counts describe the same photometry under different timing predictions. All 34 sectors contributed to both. Leaving out one sector at a time gave −18.1 to −6.5 ppm for the linear clock and +20.6 to +34.6 ppm for the modulated clock. The positive modulated depth therefore survives every single-sector omission, while its uncertainty and phase controls still allow chance alignment.

![Common-phase depth curves with frozen phases marked at zero](phase-controls.png)

## What was stacked and what the controls test

We kept the periods, epochs, modulation, 5.35-hour duration and local sidebands from the prior experiment. For each measurable predicted event we compared in-window flux with nearby flux. Within each sector we took the median depth and then averaged the 34 sector medians. This gives every sector equal weight. We checked every on-clock window depth against the saved measurements before interpreting the result. [Frozen protocol](../../../experiments/phase6/toi1749-stack/PROTOCOL.md) · [Earlier sector tests](../toi1749-repeat/README.md)

For the first control we slid each clock through a full orbit in 64 equally spaced steps, using the same offset in all sectors. Five shifted modulated schedules achieved at least the frozen phase's depth. Adjacent shifts overlap because of the broad window, so the rank is descriptive.

For the second control we chose a phase independently for each sector and used its index for both clocks, preserving their pairing on the same photometry. In 1,806 of 9,999 randomized stacks, at least one clock reached the observed modulated depth. With the predeclared plus-one correction this gives p = 0.1807, above the 0.05 criterion. Randomization assumes exchangeable sector phases, and the bootstrap treats sectors as exchangeable observing blocks. All observations are of one star. The bootstrap intervals describe the depth estimator under those assumptions; they do not give a planet-size limit. A fainter or differently timed signal remains possible.

## Data and replay

The [sector-by-phase table](sector-phases.csv) contains measurable window counts and median depths for every clock and phase. The [summary](summary.json) contains the phase curves, sector omissions, intervals and randomization results. Replay from the repository root with the previous TOI-1749 FITS cache and sector 86 control available:

~~~sh
python -m science.multiplanet.toi1749_stack
shasum -a 256 -c reports/phase6/toi1749-stack/replay.sha256
python -m pytest -q
~~~

All 4,352 sector/clock/phase combinations had at least 31 measurable windows. Offline replay reproduced both numeric result files byte for byte. The two earlier TOI-1749 repeat checksums and all ten capped-mask checksums verified. The repository suite recorded 29 passed and one deselected.
