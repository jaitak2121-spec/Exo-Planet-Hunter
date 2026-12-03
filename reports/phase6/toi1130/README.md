# TOI-1130 b after masking c

**Sector 27 recovered b. Sector 67 and the combined fit returned periods close to b but failed the epoch criterion. The combined residual clock failed the repeat screen in both later sectors.** This experiment revisits the fresh-cohort result in which the unmasked winner matched c.

| Training data | Unmasked winner (days) | Winner after masking c (days) | Masked score | b windows overlapped / measurable | Result against b |
|---|---:|---:|---:|---:|---|
| Sector 27 | 8.339522 | 4.067844 | 21.36 | 4/4 | Recovered; center error +23 min |
| Sector 67 | 8.346575 | 4.070723 | 27.25 | 0/4 | Epoch mismatch; +603 min |
| Sectors 27+67 (primary) | 8.349517 | 4.063360 | 31.82 | 4/8 | Epoch mismatch; +659 min |

The published linear reference for b is 4.077039 days. The combined masked period differs by 0.336%, inside the 0.5% tolerance. The permitted center offset is half the 2.3-hour reference duration, or 69 minutes. The score and period criteria alone would have accepted the combined peak. The epoch criterion ruled it out. The sign refers to the fitted center relative to the reference at the comparison time used by the benchmark. The eight reference windows were counted on surviving samples; the unmasked joint data had nine.

## Frozen later-sector tests

| Later sector | Training clock | Measurable events | Median depth (ppm) | Contrast | Repeat |
|---|---|---:|---:|---:|---|
| 94 | Joint unmasked | 3 | 13,736 | 105.76 | Supported |
| 94 | Joint after masking c | 4 | −169 | −2.11 | Below threshold |
| 104 | Joint unmasked | 3 | 14,394 | 47.95 | Supported |
| 104 | Joint after masking c | 6 | 451 | 0.80 | Below threshold |

Both later sectors had enough covered events to assess the masked clock. Sector 94's nominal in-transit samples were brighter than their local baselines, while the positive median in sector 104 had contrast below 3. The unmasked control continued to pick up the strong c-like signal. These checks constrain the predictive performance of the winning linear clock. They leave the physical cause of the sector-dependent timing mismatch unresolved.

## Design and reproduction

The c-only input used the archived 8.3498494-day period, its published epoch and uncertainty, and the 2.02-hour duration. The uncertainty-expanded mask removed 244 discovery cadences in sector 27 and 373 in sector 67. All retained fluxes and errors were identical between arms. Each sector was detrended separately. The joint search compared 239,117 trial periods spanning 0.35–10 days for each arm, with seven trial durations and no published b clock. The fixed full-domain grid accounts for the long interval between training sectors. The best peaks were committed before repeat testing. Both later repeat measurements were saved before scoring against b. The four sectors had been examined in earlier work, so these are retrospective checks.

Run from the repository root with the fresh-cohort cache. Two complete offline runs reproduced the training peaks, repeat measurements and catalogue scores byte for byte. Checksums of the earlier fresh-cohort results also matched. The offline suite passed 23 tests with one live archive test deselected.

```sh
.venv/bin/python -m science.multiplanet.toi1130 train
.venv/bin/python -m science.multiplanet.toi1130 test
.venv/bin/python -m science.multiplanet.toi1130 score
shasum -a 256 -c reports/phase6/toi1130/replay.sha256
```

[Protocol](../../../experiments/phase6/toi1130/PROTOCOL.md) · [Companion mask input](../../../experiments/phase6/toi1130/companion.json) · [Saved peaks and event coverage](peaks.json) · [Later event depths](later.json) · [Reference and recovery decisions](attribution.json)
