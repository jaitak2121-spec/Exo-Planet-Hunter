# Does linear timing drift explain the TOI-904 miss?

**The three-sector refinement did not recover the 2.543-day signal in sector 38.** Fitting only sectors 12, 13 and 27 predicted transits about 10.5 minutes earlier in sector 38. The revised clock showed 59 ppm of dimming, which was small relative to the event scatter and ranked 20th of 64 tested phases. Both clocks supplied ten measurable transit windows.

## Three-sector fit

The [protocol](../../../experiments/phase6/toi904-timing/PROTOCOL.md) was locked before fitting. We kept the 45-minute transit duration, cycle numbering, reflected PDCSAP detrending and known-planet masks. We fitted small linear changes to period and epoch by maximizing the mean sector depth relative to each sector's typical depth variation at shifted phases. The grid varied the transit-time correction in sectors 12 and 27 from −90 to +90 minutes in three-minute steps, keeping a linear clock between the anchors. Sector 38 FITS and measurements were excluded from training. The older frozen-clock sector 38 result motivated the experiment, so this is a retrospective forecast check. The refitted clock was committed at `49b1a8f` before the new sector 38 evaluation.

| Training sector | Frozen phase depth (ppm) | Refitted phase depth (ppm) |
|---|---:|---:|
| 12 | +233.4 | +251.8 |
| 13 | +737.9 | +755.7 |
| 27 | +440.9 | +431.0 |

The training objective changed from 2.257 to 2.301. The best fit corrected the sector 12 anchor by 0 minutes and the sector 27 anchor by −6 minutes, across 160 cycles. This shortened the period from **2.543012784787** to **2.542986743120 days**, about 2.25 seconds per orbit. The epoch at the frozen cycle zero changed from BTJD 1631.480084027758 to 1631.480162152758.

The forecast was sensitive to the training sectors. Omitting sector 12, 13 or 27 led to a later prediction at the sector 38 midpoint by 26.2, 16.4 or 80.7 minutes, respectively, relative to the original clock. The all-sector fit predicted an earlier transit. These were training sensitivity checks and the alternative clocks were not tested on sector 38.

## Sector 38 check

| Clock | Transit windows | Median signed depth (ppm) | Contrast | Phase rank |
|---|---:|---:|---:|---:|
| Original | 10 | −150.1 | −0.71 | 45/64 |
| Three-sector refinement | 10 | +58.6 | +0.36 | 20/64 |

Positive depth is dimming. The rank counts offsets giving at least as much dimming, including the predicted phase itself. All 64 offsets had usable coverage. Although the revised clock gave a more positive depth, contrast fell short of the required 3 and the phase tail fraction was 31.3%, above the 5% control screen. The phase ranks are descriptive and the controls share photometry. The fit therefore does not support the tested linear timing correction as the explanation for the miss. It leaves the identity of the sector 27 dip, other cycle counts and nonlinear timing unresolved.

## Verification

The original sector 38 measurement and its phase rank matched the prior publication exactly. We cross-checked the fitting statistic at the selected clock against the original event implementation in every training sector. An offline replay regenerated the fit grid, training record and test results byte for byte. The test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_timing fit
python -m science.multiplanet.toi904_timing evaluate
shasum -a 256 -c reports/phase6/toi904-timing/replay.sha256
shasum -a 256 -c reports/phase6/archival-weak-repeat/replay.sha256
~~~

[Training record](training.json) · [Complete fit grid](grid.csv) · [Sector 38 measurements and controls](sector38.json)
