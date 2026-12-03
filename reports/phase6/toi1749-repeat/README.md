# Does the weak TOI-1749 signal recur at the saved clocks?

Neither clock passed the repeat screen in any of 33 additional sectors. Every test had 32–57 measurable forecast windows. Sector 86 reproduced its original event depths and contrasts exactly (linear 1.33, modulated −1.01). Across all 34 post-training sectors, each clock therefore has zero passes.

| Clock | Highest contrast in additional sectors | Sector | Measurable windows | Median dimming |
|---|---:|---:|---:|---:|
| Linear | 1.37 | 49 | 35 | 176 ppm |
| Modulated | 2.67 | 26 | 49 | 310 ppm |

The sector 26 result was the highest among 66 additional clock-by-sector tests and fell below the frozen threshold of 3. The evidence now spans 34 sectors of the same star and offers no sector-level support for persistent dimming at either schedule. A fainter signal or a different timing pattern could evade this test. The residual remains unclassified.

![Sector-level contrasts for both clocks against the frozen threshold](sector-contrasts.png)

## Data and scoring

The MAST query returned 37 distinct public two-minute SPOC target light curves for TIC 233602827. Sectors 14, 15 and 16 supplied the clock fits. Sector 86 was the original test, leaving 33 additional post-training sectors. All 33 precede sector 86. This census covers the same data product as the original test and does not assess other cadences or full-frame observations. [Frozen MAST inventory](../../../experiments/phase6/toi1749-repeat/inventory.json)

The linear period was 0.46887599 days. The modulated model adds a sinusoidal timing term to its 0.47703140-day linear component. Both clocks used the original training duration of 5.35 hours. Each predicted center was scored on the original unmasked photometry by comparing in-window flux to local sidebands. Positive depths indicate dimming. Passing requires at least three measurable windows and a sector contrast of at least 3. The contrast measures median dimming relative to its estimated error from event scatter. Its false-alarm probability has not been calibrated for these correlated trials. No sector was used to adjust a clock. [Frozen clocks](../capped-mask/TOI-1749/fit.json) · [Protocol](../../../experiments/phase6/toi1749-repeat/PROTOCOL.md)

## Reproduction

The [scores table](scores.csv) contains every clock-by-sector test. The [measurement record](measurements.json) contains per-window depths, coverage, product URLs, input checksums and the clock-fit digest. Use the project environment and run from the repository root. The original sector 86 light curve and its sidecar must be present at the cache path in the [cross-system manifest](../../../experiments/phase6/cross-system/manifest.json). The download stage uses the committed inventory, and the replay runs offline.

~~~sh
python -m science.multiplanet.toi1749_repeat download
python -m science.multiplanet.toi1749_repeat replay
python -m science.multiplanet.toi1749_repeat figure
shasum -a 256 -c reports/phase6/toi1749-repeat/replay.sha256
~~~

Both new numeric outputs matched on offline replay. The shared scorer also reproduced both prior TOI-2096 result files byte for byte in a temporary directory. All 13 capped-mask and attribution checksums verified. The repository suite recorded 28 passed and one deselected.
