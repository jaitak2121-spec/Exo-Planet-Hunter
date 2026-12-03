# Later-sector tests of three masked recoveries

We searched public MAST records for the same two-minute SPOC product class used in Phase 6. Each query returned its discovery product. All later eligible sectors were fixed before their flux was measured. The first later sector per host is the primary follow-up.

| Host | Sector | Role | Measurable events | Median depth (ppm) | Contrast | One-grid-step shift (min) | Outcome |
|---|---:|---|---:|---:|---:|---:|---|
| TOI-561 | 35 | Primary | 43 | -71 | -2.07 | 153 | below screen |
| TOI-561 | 45 | Additional | 46 | -42 | -1.38 | 209 | below screen |
| TOI-561 | 46 | Additional | 49 | -57 | -1.69 | 214 | below screen |
| TOI-561 | 72 | Additional | 40 | -36 | -1.06 | 361 | below screen |
| TOI-776 | 37 | Primary | 2 | 212 | — | 2718 | insufficient |
| TOI-776 | 63 | Additional | 1 | -187 | — | 5344 | insufficient |
| TOI-776 | 90 | Additional | 3 | 31 | 1.39 | 8062 | below screen |
| TOI-776 | 100 | Additional | 3 | -99 | -1.85 | 9284 | below screen |
| TOI-776 | 101 | Additional | 2 | 53 | — | 9376 | insufficient |
| GJ 9827 | 70 | Primary | 16 | -83 | -1.63 | 455 | below screen |
| GJ 9827 | 92 | Additional | 15 | -89 | -2.18 | 812 | below screen |

**None of the three primary sectors supported a repeat at the frozen times.** TOI-561 and GJ 9827 had sufficient event coverage but failed the contrast threshold. TOI-776 had two measurable events in its primary sector. Of the eight additional sectors, six fell below threshold and two had insufficient coverage. The original two-host advancement criterion remains unmet.

An offline replay reproduced the complete measurement JSON byte for byte. The offline suite passed 21 tests with one live archive test deselected.

## Interpretation

Positive median depth indicates dimming relative to the two local baseline windows. A supported repeat requires at least three measurable events and a depth contrast of at least 3. The contrast assumes independent event depths and lacks a calibrated false-alarm probability. The host-level primary result uses one sector selected in advance. Additional sectors share a discovery ephemeris and were assessed individually.

The one-grid-step column describes how far a predicted center would shift if the fitted period changed by one discovery grid step. It measures extrapolation sensitivity. It is neither a timing-error estimate nor evidence that the transits actually shifted. A below-threshold result alone cannot distinguish timing drift, residual variability, noise or a weak transit. The archived blind periods, epochs, durations and companion-mask rules were held fixed.

## Replay

From a project checkout with the locked Phase 6 environment and archived discovery arrays, use the frozen manifest. The measurement command downloads missing public FITS products. Replay uses only the local cache.

```sh
.venv/bin/python -m science.multiplanet.later_sectors measure
.venv/bin/python -m science.multiplanet.later_sectors replay
shasum -a 256 -c reports/phase6/later-sectors/replay.sha256
```

[Per-event measurements and FITS digests](measurements.json) · [Summary CSV](summary.csv) · [Product census](../../../experiments/phase6/later-sectors.json) · [Selection and measurement protocol](../../../experiments/phase6/LATER_SECTORS.md) · [MAST archive](https://archive.stsci.edu/missions-and-data/tess)
