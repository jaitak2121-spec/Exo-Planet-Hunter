# HD 23472 sector 69 PRF calibration mismatch

**A shift toward the Gaia neighbor can make a signal injected at HD 23472 look like it came from the neighbor.** At the measured 72.73 ppm aperture depth, moving the injection model 0.25 TESS pixels toward the neighbor reduced correct nominal picks for HD 23472 from 26 to 21 out of 67 and produced one supported assignment to the wrong star. The same phase also produced a wrong supported assignment when the shifted profile was widened by 20%.

## Paired results

Each condition used the same 67 shifted placements per source. The 13 conditions, including the matched calibration, also each included an overlay at the exact frozen phase. Positive shifts along the star-to-star axis point from HD 23472 toward the neighbor. The injected profiles changed, while both fitting templates and the blended-aperture depth stayed fixed. All 204 original uninjected and nominal injection trials reproduced before the comparisons. [Frozen protocol](../../../experiments/phase6/hd23472-sector69-prf-mismatch/PROTOCOL.md) · [Original injections](../hd23472-sector69-prf-injection/README.md) · [MAST calibration documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview)

| Injection profile | Correct nominal picks when injected at HD 23472 | Wrong supported picks when injected at HD 23472 | Correct nominal picks when injected at neighbor | Correct supported picks when injected at neighbor |
| --- | ---: | ---: | ---: | ---: |
| Matched PRF | 26/67 | 0/67 | 38/67 | 1/67 |
| −0.25 pixel along axis | 26/67 | 0/67 | 33/67 | 1/67 |
| +0.25 pixel along axis | 21/67 | 1/67 | 43/67 | 2/67 |
| 20% wider | 28/67 | 0/67 | 38/67 | 1/67 |
| +0.25 pixel along axis and 20% wider | 22/67 | 1/67 | 43/67 | 2/67 |

Over all scenarios, correct nominal picks ranged from 21 to 28 for HD 23472 and 33 to 43 for the neighbor. The +0.25-pixel shift changed five HD 23472 trial winners directly from one star to the other. Neither perpendicular shift changed a nominal or supported pick. Width changes alone produced no direct star-to-star swaps. The wrong supported assignments under the two shifted profiles occurred at the same phase placement, so they trace one realization of the sector background.

At the exact frozen phase, both +0.25-pixel scenarios switched the nominal winner to the neighbor for an injection at HD 23472. No overlay at either position passed the attribution rule. The shifts and widths are stress tests without assigned probabilities. They do not measure the actual calibration error or identify the cause of the original dimming. The dip remains unlocalized and the nine-sector non-recovery stands. [Per-scenario recovery](recovery.csv) · [Paired outcomes and fit scores](trials.csv) · [Summary and overlays](summary.json)

## Replay

Use the sector 69 pixel and calibration products pinned in the [original experiment](../hd23472-sector69-prf-injection/README.md).

```sh
python -m science.multiplanet.hd23472_sector69_prf_mismatch
shasum -a 256 -c reports/phase6/hd23472-sector69-prf-mismatch/replay.sha256
```
