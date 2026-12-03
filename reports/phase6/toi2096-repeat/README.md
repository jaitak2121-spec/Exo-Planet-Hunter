# TOI-2096 repeat test in four additional TESS sectors

Neither frozen clock recovered the weak 0.354-day signal in sectors 40, 41, 47 or 53. Combined with the earlier sector 60 result, zero of five tested sectors passed for either clock. The signal remains unclassified.

The MAST census for TIC 142748283 returned eight distinct public two-minute SPOC target light curves. Sectors 14, 20 and 21 supplied the training data. The four additional sectors predate sector 60 but were evaluated at the same training-only clocks. The census returned no compatible sector after 60. It covers a particular data product; sky coverage in other cadences or full-frame images is outside this count. [Query, observation IDs and selected products](../../../experiments/phase6/toi2096-repeat/inventory.json)

| Sector | Linear windows | Linear median dimming (ppm) | Linear contrast | Modulated windows | Modulated median dimming (ppm) | Modulated contrast |
|---|---:|---:|---:|---:|---:|---:|
| 40 | 75 | 268 | 0.81 | 76 | −51 | −0.18 |
| 41 | 67 | −249 | −0.54 | 66 | 128 | 0.28 |
| 47 | 64 | 142 | 0.47 | 65 | −198 | −0.53 |
| 53 | 66 | 697 | 1.79 | 67 | 635 | 1.76 |

Each window measures flux at a forecast transit relative to the surrounding flux. Positive values indicate dimming. The original screen requires at least three measurable windows and a contrast of 3 or greater. All eight tests had sufficient window coverage. Sector 53 showed dimming under both schedules, but the event-to-event scatter kept both contrasts below threshold. The two schedules use the same photometry and are correlated. The earlier sector 60 test gave contrasts of 0.10 and 2.17. Taken together, these results weaken the interpretation of stable dimming at the two saved clocks. They cannot exclude a weaker or differently timed signal.

The linear clock has a period of 0.35319429 days. The modulated clock adds the previously fitted sinusoidal timing term to its 0.35318281-day linear component. Both used the original duration (5.675 hours), preprocessing and unmasked flux. All coefficients came from the [frozen training fit](../capped-mask/TOI-2096/fit.json). Sector 60 reproduced the original depths and contrasts exactly before any additional-sector scoring. [Full-precision results](scores.csv) · [Per-window depths, FITS source URLs, coverage and checksums](measurements.json)

## Reproduction

Use the project environment and run from the repository root. The comparison requires the original cached sector 60 FITS and provenance at the location in the [cross-system manifest](../../../experiments/phase6/cross-system/manifest.json). The measure stage downloads any missing additional products from the frozen inventory. The replay stage uses only local files.

~~~sh
python -m science.multiplanet.toi2096_repeat measure
python -m science.multiplanet.toi2096_repeat replay
shasum -a 256 -c reports/phase6/toi2096-repeat/replay.sha256
~~~

Offline replay reproduced both new result files byte for byte. All 13 prior capped-mask and attribution checksums verified. The repository suite recorded 28 passed and one deselected.
