# Independent repeat tests for three weak TESS signals

No forecast passed the reserved-sector screen. Two had enough coverage and failed to repeat. The HD 23472 test was inconclusive because the three sectors could not support the joint phase-control test. The Kepler-10 discovery search was interrupted and supplied no forecast. [Primary search and cohort](../residual-search-expanded/README.md) · [Frozen repeat protocol](../../../experiments/phase6/residual-search-weak/PROTOCOL.md)

| Host | Frozen period (days) | Reserved sectors | Median dimming at frozen clock by sector (ppm) | Usable events by sector | Joint rank | Outcome |
| --- | ---: | --- | --- | --- | --- | --- |
| HD 23472 | 6.555854 | 4, 11, 29 | +64, −32, +86 | 2, 3, 3 | — | Insufficient coverage |
| TOI-1670 | 0.889532 | 19, 20, 21 | +3, −1, +68 | 23, 26, 27 | 73/128 | Failed repeat screen |
| TOI-1438 | 0.413336 | 17, 18, 19 | +16, +4, −31 | 45, 46, 54 | 57/128 | Failed repeat screen |

The search froze each period, epoch and duration before the nine reserved SPOC light curves were downloaded. Each phase control shifts the same forecast across all three sectors. The statistic is the median of the three sector-median depths, giving each sector equal weight. Positive depth denotes dimming. A phase needs at least three measurable events in each sector, and the joint test needs at least 96 usable phases. Because there were three forecasts, its frozen tail threshold was 0.05/3, requiring rank 2 or better when all 128 phases are usable. The final screen also requires positive depths in all three sectors and contrast of at least 1 in two sectors.

For TOI-1670, sector 21 contributed most of the apparent dimming, and sector 20 showed slight net brightening. For TOI-1438, the largest sector-level deviation at the forecast phase was brightening in sector 19. For HD 23472, sector 4 had just two usable windows at the frozen phase and none of the 128 phases met the joint coverage requirement. These outcomes follow the fixed clocks without adjusting the period, epoch or duration using reserved observations. The phase grid reuses the same photometry and provides a screening rank. The pilot does not estimate survey completeness. No peak warranted pixel localization or treatment as a candidate.

## Replay

Use the archived forecasts and receipts. If the cache is empty, fetch only the reserved products in the frozen manifest. The evaluator checks their FITS hashes and the provenance chain before recomputing phase statistics.

```sh
python - <<'PYTHON'
from science.data_access.tess import fetch
from science.multiplanet.residual_search import CACHE, WEAK_OUT, MANIFEST, read

advanced = {row["host"] for row in read(WEAK_OUT / "forecasts.json")["hosts"] if row.get("forecast")}
for host in read(MANIFEST)["hosts"]:
    if host["host"] in advanced:
        for spec in host["reserved_specs"]:
            fetch(spec, CACHE)
PYTHON
python -m science.multiplanet.residual_search evaluate --weak
shasum -a 256 -c reports/phase6/residual-search-weak/replay.sha256
```

[Sealed periods and epochs](forecasts.json) · [FITS receipts](reserved-receipts.json) · [Per-sector depths and 128 phase controls](validation.json)
