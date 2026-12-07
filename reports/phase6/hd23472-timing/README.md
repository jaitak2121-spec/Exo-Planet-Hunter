# HD 23472 timing-drift test from sectors 1–3

**The training-only linear correction did not explain the missed repeat.** The refined clock predicted a period of 6.562220 days, about 9.2 minutes longer per orbit than the original 6.555854-day period. It did not recover coherent dimming on the same nine later sectors. The original result is preserved and reproduced exactly. [Original repeat test](../hd23472-frozen-repeat/README.md) · [Frozen timing protocol](../../../experiments/phase6/hd23472-timing/PROTOCOL.md)

## Training-only clock

Only sectors 1, 2 and 3 supplied flux to the fit. The grid shifts the predicted central event in the first and last training sectors and interpolates linearly between those shifts, keeping duration and the original five known-planet masks fixed. Each training sector contributes its median dimming relative to scatter measured at shifted phases. The selected fit moved the two anchors by −30 and +52.5 minutes, with the latter at the search boundary. The selected median sector depths were 256, 28 and 45 ppm. Sector 3 had only two usable events at the original clock, so the original lacks a three-sector training score.

Over the long gap the period difference accumulates. The new clock shifts the forecast about 18.0 hours later in sector 30 and 60.6 hours later in sector 97. Omitting sector 3 changed the fit to a shorter period. In sector 97 the three leave-one-sector-out fits gave shifts from 28.0 hours earlier to 62.4 hours later. This range measures sensitivity to the choice of training observations without assigning a confidence level. [Training data and leave-one-sector-out results](training.json) · [Full timing grid](grid.csv)

## Comparison on the nine later sectors

| Clock | Qualifying sectors at predicted phase | Usable windows in those sectors | Median signed dimming | Joint phase rank | Positive sectors |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 9 | 32 | −27.6 ppm | 99/128 | 3/9 |
| Refined | 4 | 13 | −32.6 ppm | 102/123 | 2/4 |

Negative signed dimming denotes net brightening. Both clocks use the same nine products. The refined timing leaves sectors 30, 31, 69 and 97 with at least three measurable events at the predicted phase. None of these four sectors reached contrast 1. For phase controls, each clock applies the same coverage rule at every shift. The fitted linear correction failed to explain the missed repeat and leaves other possible timing histories unresolved. The later photometry had already been evaluated at the original clock, so the comparison is retrospective even though the revised period and epoch use only early observations.

## Replay

Use the discovery FITS pinned in the [original search](../residual-search-expanded/README.md) and the later FITS pinned in the [frozen repeat](../hd23472-frozen-repeat/README.md). From the repository root:

```sh
python -m science.multiplanet.hd23472_timing fit
python -m science.multiplanet.hd23472_timing evaluate
shasum -a 256 -c reports/phase6/hd23472-timing/replay.sha256
shasum -a 256 -c reports/phase6/hd23472-frozen-repeat/replay.sha256
```

[Sector-level forecasts, depths and phase controls](evaluation.json)
