# Multi-sector TESS residual transit search

The first named pool supplied no eligible fresh target and did not enter the flux search. The brightness-ranked expansion screened 80 NASA Exoplanet Archive hosts. It excluded 59 at the catalogue stage, 16 without an eligible sector split and one after reaching the four-host cap. The four selected systems had three discovery sectors and three later sectors fixed before the search. The isolation screen used discovery-sector CROWDSAP headers. Nearby stars still need pixel-level checks for any surviving signal. [Original protocol](../../../experiments/phase6/residual-search/PROTOCOL.md) · [Expansion protocol and catalogue](../../../experiments/phase6/residual-search-expanded/) · [MAST TESS data products](https://archive.stsci.edu/missions-and-data/tess/data-products)

| Host | Discovery sectors | Reserved sectors | Known transiting planets masked |
| --- | --- | --- | ---: |
| HD 23472 | 1, 2, 3 | 4, 11, 29 | 5 |
| TOI-1670 | 15, 16, 18 | 19, 20, 21 | 2 |
| TOI-1438 | 14, 15, 16 | 17, 18, 19 | 2 |
| Kepler-10 | 40, 41, 53 | 54, 55, 74 | 2 |

## Primary search

None of the nine peaks from the three completed systems met the joint screen. Kepler-10 is incomplete. The discovery sectors spanned about 378 days and produced a grid of approximately 2.1 million trial periods. The local run stopped after more than 30 minutes without producing a saved peak. Its reserved light curves remained unopened. The completed systems were rerun separately to archive their full results, and their peak periods and gate outcomes matched the first run.

| Host | Strongest BLS peak (days) | Score | Primary outcome |
| --- | ---: | ---: | --- |
| HD 23472 | 0.494486 | 5.49 | Below score 7, known-period harmonic match |
| TOI-1670 | 0.889532 | 5.88 | Below score 7 |
| TOI-1438 | 0.629642 | 5.69 | Below score 7, known-period harmonic match |
| Kepler-10 | — | — | Local run interrupted |

The primary search declined to advance a forecast. The primary outcomes are archived separately from the [exploratory weak-peak test](../residual-search-weak/README.md). The archive tests selected up to one weak forecast per completed system under criteria sealed before opening the reserved light curves.

[Per-peak discovery statistics and mask coverage](forecasts.json) · [Primary holdout decisions](validation.json)

## Replay

Fetch the manifest-pinned discovery data with `python -m science.multiplanet.residual_search download-training`. To verify the completed primary searches and preserve the incomplete Kepler-10 record:

```sh
python - <<'PYTHON'
from science.multiplanet.residual_search import MANIFEST, FORECASTS, discover, read

hosts = {h["host"]: h for h in read(MANIFEST)["hosts"] if h["status"] == "selected"}
for result in read(FORECASTS)["hosts"]:
    if result.get("status") == "incomplete":
        continue
    assert discover(hosts[result["host"]]) == result
PYTHON
shasum -a 256 -c reports/phase6/residual-search-expanded/replay.sha256
```
