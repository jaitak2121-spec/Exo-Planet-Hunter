# Can two TESS sectors predict TOI-1130 b’s later transits?

Four usable transit centers in sector 27 and four in sector 67 favored 268 orbits between the first measured events in each sector. The resulting linear clock failed the repeat screen in both later sectors. The eight measurements constrained the local timing pattern enough to rank clocks, but their preferred extrapolation missed all four measured sector 94 transits by more than a day.

We independently searched each training light curve for its strongest periodic dip, masked those events and searched the remaining samples. This gave residual periods of 4.06784 and 4.07072 days. We measured individual centers, tested nine integer counts (264 through 272), ranked them by training timing error and saved every forecast before scoring. No published period or epoch entered any step. The later sectors had been examined in earlier studies, so this is a retrospective test. [Frozen protocol](../../../experiments/phase6/toi1130-cycles/PROTOCOL.md)

| Orbits between training sectors | Fitted period (days) | Training RMS (minutes) | Sector 94 timing error (minutes) | Sector 104 timing error (minutes) |
|---|---:|---:|---:|---:|
| 268 | 4.063338 | 13.91 | −1743 to −1601 | +7 to +110 |
| 267 | 4.078625 | 24.00 | +184 to +238 | +187 to +195 |

Errors give the observed center minus the nearest predicted center, rounded to minutes. They use four usable later centers in sector 94 and five in sector 104, measured by independent two-pass searches. All eight leave-one-event-out training fits favored 268. Those fits share data and do not give a probability for the cycle count.

The frozen repeat test used the original later photometry and required at least three measurable windows and a contrast score of at least three. At the winning clock, sector 94 gave five measurable windows, median dimming −107 ppm and contrast −0.04. Sector 104 gave six windows, 758 ppm and contrast 1.06. None of the nine counts passed in either sector. The counts of measurable forecast windows differ from the counts of accepted local center fits because these procedures use different windows and coverage rules.

Timing variations can bias the periods inferred from a short stretch of transits. The comparison shows how well two sectors can fit a constant clock while leaving its long-term phase unreliable. The smaller sector 94 errors for 267 are retrospective diagnostics. This experiment alone cannot establish the physical orbit count, identify the planet from timing alone, or separate dynamical variations from measurement and masking errors. The earlier [independent timing audit](../toi1130-ttv/README.md) provides the external evidence for physical timing variations.

## Data and replay

The [sector forecast table](sector-predictions.csv) contains every predicted center within each later sector’s time span for all nine counts. Filter training_winner to True for the primary forecast. Times are BTJD (BJD on the TDB scale minus 2457000). [Full sealed schedule](predictions.csv) · [Training fits and residuals](training.json) · [Evaluation and individual timings](evaluation.json)

From the repository root with the Phase 6 environment and cached fresh-cohort observations, run the stages in order.

```sh
python -m science.multiplanet.toi1130_cycles train
python -m science.multiplanet.toi1130_cycles test
shasum -a 256 -c reports/phase6/toi1130-cycles/replay.sha256
```
