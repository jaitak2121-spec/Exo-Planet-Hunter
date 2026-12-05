# How sensitive was the archival discovery screen?

The original masked search in TOI-1266 and TOI-904 yielded no early signal eligible for later-sector testing. To interpret that result, we added synthetic transits to the four cached early light curves before detrending and companion masking. We ran the original blind search and applied its frozen screening rules. The reserved sectors remained unopened.

| Injected transit depth | Clock in the three-peak shortlist | Correct clock passed the early gate | Wrong clock passed |
|---|---:|---:|---:|
| 300 ppm | 3/4 | 0/4 | 0/4 |
| 700 ppm | 4/4 | 4/4 | 0/4 |
| 1,500 ppm | 4/4 | 4/4 | 0/4 |

Each row covers the same two hosts and two periods (1.73 and 4.31 days). Epochs were held fixed across depths for the same host and period. The recovered peaks at 700 and 1,500 ppm ranked first in all eight trials. Three detectable 300 ppm signals failed the score threshold and at least one single-sector contrast check. The fourth did not appear in the shortlist. The known-planet mask removed about 4.3% of injected in-transit cadences in the TOI-904 1.73-day runs and removed none from the other tested placements. The two original uninjected searches passed zero signals.

The screen can find injected depths of 700 ppm and above at the tested periods and phases in these observations. Its negative result leaves shallower signals plausible. Four trials per depth, two stars, two periods and one phase per host and period are insufficient to set a completeness limit. The injected shapes were circular, the noise came from real photometry, and the search assumed a constant period. Early advancement is a prediction worth testing in untouched sectors. It provides no validation of a planet.

## Verification

The [protocol](../../../experiments/phase6/archival-sensitivity/PROTOCOL.md) was committed at `6a1752c`. Blind peaks and gate decisions were committed at `b8fca47` before truth matching. The [sealed trials](trials.json) include all ranked peaks, per-sector measurements, durations and mask losses. The [matching record](results.json) contains every outcome. The original pilot checksums passed, and the test suite reported 30 passed and one deselected.

From the repository root with the original early FITS cache:

```sh
python -m science.multiplanet.archival_sensitivity search
python -m science.multiplanet.archival_sensitivity evaluate
shasum -a 256 -c reports/phase6/archival-sensitivity/replay.sha256
shasum -a 256 -c reports/phase6/archival-pilot/replay.sha256
```
