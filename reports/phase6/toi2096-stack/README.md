# Does the TOI-2096 residual add up across five sectors?

Both frozen clocks produced positive average dimming. The stronger result, 256 ppm at the modulated clock, ranked fourth among 64 common phases. In 1,223 of 9,999 sector-wise phase randomizations, at least one clock produced that much dimming. Its adjusted one-sided p-value of 0.1224 exceeds the frozen 0.05 threshold. The 0.354-day residual remains unclassified.

| Clock | Measurable windows | Stacked depth (ppm) | Descriptive 95% interval (ppm) | Common phase rank (of 64) | Single-clock p | Two-clock adjusted p |
|---|---:|---:|---:|---:|---:|---:|
| Linear | 319 | +179.9 | −74.6 to +475.1 | 10 | 0.1606 | 0.2792 |
| Modulated | 319 | +256.5 | −74.0 to +587.0 | 4 | 0.0645 | 0.1224 |

![Stacked dimming as a function of phase shift for both TOI-2096 clocks](phase-controls.png)

## Which observations contribute?

| Sector | Linear median depth (ppm) | Modulated median depth (ppm) |
|---|---:|---:|
| 40 | +268 | −51 |
| 41 | −249 | +128 |
| 47 | +142 | −198 |
| 53 | +697 | +635 |
| 60 | +42 | +769 |

Positive values indicate dimming. The statistic averages the five sector medians with equal weight. Sectors 53 and 60 supplied the largest positive modulated depths. Omitting sector 60 reduced that stack to 128 ppm; omitting sector 53 reduced it to 162 ppm. Every single-sector omission still gave positive dimming for both clocks. The same star and photometry underlie both sets of 319 windows.

## What the controls test

The common-phase curve shifts all sectors together by multiples of 1/64 of each clock's linear period, leaving its modulation intact. Three shifted phases matched or exceeded the frozen modulated depth. Neighboring shifts overlap substantially given the 5.675-hour measurement duration. For the randomization test, each sector receives an independent offset, paired across clocks. The two-clock comparison uses the larger simulated depth on each draw, counting ties and applying the plus-one correction. It tests how unusual the observed dimming is if phase is exchangeable within sectors. Only five sectors contribute to the sector-bootstrap interval; its precision is limited. These controls do not exclude a weaker signal.

The [frozen protocol](../../../experiments/phase6/toi2096-stack/PROTOCOL.md) carries forward the TOI-1749 weighting, random seeds, thresholds and controls. All 640 sector/clock/phase combinations met the coverage rule. Every unshifted event depth exactly matched its frozen value. The [phase table](sector-phases.csv) and [summary](summary.json) include each control depth, event count, omission result and test statistic.

## Reproduction

From the repository root with the original sector 60 and [additional TOI-2096 light curves](../toi2096-repeat/README.md) cached:

~~~sh
python -m science.multiplanet.toi2096_stack
shasum -a 256 -c reports/phase6/toi2096-stack/replay.sha256
python -m pytest -q
~~~

Offline replay reproduced both numeric outputs byte for byte. All 14 checksums for the prior capped-mask results, TOI-2096 repeat test and TOI-1749 stack verified. The suite recorded 29 passed and one deselected.
