# HD 23472 frozen-clock repeat in nine untouched sectors

**The 6.555854-day signal failed to repeat at its frozen clock.** Nine additional public two-minute TESS SPOC light curves supplied 32 measurable transit windows. The median of the nine sector-median depths was −27.6 ppm, where negative depth means net brightening. The predicted phase ranked 99th out of 128 by dimming. Three of nine sectors had positive depth, and two had contrast at least 1. The previous test in sectors 4, 11 and 29 remains inconclusive.

## Coverage and result

The MAST inventory returned 15 public products for TIC 425997655. We excluded the six previously used sectors and tested all nine remaining products. We computed and committed the coverage from timestamps, quality flags, photometric availability and the original five-planet masks before measuring any depth. The same reflected PDCSAP preprocessing, 6.5558542668-day period, 1328.6813101 BTJD epoch and 1.75-hour duration were used throughout. All nine new sectors had at least three usable events at the frozen phase. [MAST archive access](https://archive.stsci.edu/missions-and-data/tess) · [Frozen protocol](../../../experiments/phase6/hd23472-frozen-repeat/PROTOCOL.md) · [Archive inventory](../../../experiments/phase6/hd23472-frozen-repeat/inventory.json)

| TESS sector | Usable windows | Median dimming (ppm) | Contrast |
| --- | ---: | ---: | ---: |
| 30 | 3 | −50.3 | −0.92 |
| 31 | 3 | −4.2 | −0.05 |
| 34 | 4 | +57.5 | +0.51 |
| 64 | 4 | −63.1 | −1.32 |
| 68 | 3 | −143.5 | −1.38 |
| 69 | 3 | +133.8 | +1.31 |
| 95 | 4 | −27.6 | −0.50 |
| 96 | 4 | +55.2 | +1.43 |
| 97 | 4 | −77.4 | −1.07 |

At each of the 127 shifted phases, we independently applied the same coverage rule before stacking. All 128 phases, including the forecast phase, had enough sectors to rank. Although sectors 69 and 96 showed local dimming at the predicted phase, six of the nine showed net brightening and the phase rank was far outside the predeclared top 5%. This test addresses coherence at one fixed ephemeris. Long-baseline timing drift and mask error remain possible limitations. The phase rank is a screening statistic from shared observations, and the experiment does not establish completeness for other periods or epochs.

## Replay

Use the committed coverage and receipts. If the cache is empty, fetch the listed FITS from MAST without rewriting the coverage archive. The evaluator checks the FITS hashes, cadence counts and window cycle numbers against the seal.

```sh
python - <<'PYTHON'
from science.data_access.tess import fetch
from science.multiplanet.hd23472_frozen_repeat import CACHE, COVERAGE, read

for row in read(COVERAGE)["sectors"]:
    if "receipt" in row:
        fetch(row["spec"], CACHE)
PYTHON
python -m science.multiplanet.hd23472_frozen_repeat evaluate
shasum -a 256 -c reports/phase6/hd23472-frozen-repeat/replay.sha256
```

[Coverage and FITS provenance](coverage.json) · [Per-sector measurements and phase controls](results.json) · [Original inconclusive result](../residual-search-weak/README.md)
