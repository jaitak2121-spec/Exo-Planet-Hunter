# Why the frozen masked recoveries missed their later transits

Accumulated period error explains the missed repeat screen in the earliest later sector for each of the three designated planets. Holding the discovery transit center fixed and replacing only the fitted period restored dimming in 10 of 11 sectors. Using the full published linear ephemeris also passed in those same ten sectors. Each run used the same underlying cadences, fluxes, companion masks, event sidebands and fitted duration. Moving the timing windows changed which cadences and events contributed.

| Planet, primary sector | Blind → published period (days) | Predicted shift at sector midpoint | Frozen median depth (events) | Period-only median depth (events) | Published-clock median depth (events) |
|---|---|---:|---:|---:|---:|
| TOI-561 b, 35 | 0.44663635 → 0.44656970 | 159 min earlier | −71 ppm (43) | 247 ppm (41) | 231 ppm (41) |
| TOI-776 b, 37 | 8.23737676 → 8.24662000 | 1,185 min later | 212 ppm (2) | 883 ppm (3) | 829 ppm (3) |
| GJ 9827 b, 70 | 1.20890776 → 1.20898190 | 67 min later | −83 ppm (16) | 519 ppm (17) | 427 ppm (17) |

TOI-561 b's blind period was about 5.76 seconds too long per orbit. Over 1,654 cycles that displaced the primary prediction by more than twice its 76.5-minute full measurement window. Both corrected clocks passed in sectors 35, 45, 46 and 72. By sector 72 the accumulated difference exceeded half an orbit, so the nearest corrected transit lies on the other side of the frozen prediction. The table of measurements gives both signed shifts.

For TOI-776 b the corrected clock moved the primary window almost 20 hours later. This also changed coverage from two to three measurable events, the minimum required. Both corrected clocks passed in sectors 37, 63, 90 and 101. In sector 100 each yielded only one measurable event. That sector is inconclusive even though the one event had positive depth.

GJ 9827 b passed in both sectors 70 and 92 after correction. A 67-minute shift exceeded the primary half-window of 38.25 minutes. In the primary sectors the full published-clock contrasts were 6.70, 3.93 and 6.03 for TOI-561 b, TOI-776 b and GJ 9827 b respectively, versus the frozen threshold of 3.

## Reference choices and scope

The period-only clock anchors to the frozen transit nearest the median discovery timestamp. The full clock uses the period and epoch together from the same published solution. All three were verified against the explicit BJD-TDB rows in the frozen NASA Planetary Systems snapshot. Epochs below are BTJD (BJD-TDB minus 2,457,000).

| Planet | Published epoch | Timing source |
|---|---:|---|
| TOI-561 b | 2317.75002 | [Piotto et al. 2024](https://ui.adsabs.harvard.edu/abs/2024MNRAS.535.2763P/abstract) |
| TOI-776 b | 2288.87130 | [Fridlund et al. 2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...684A..12F/abstract) |
| GJ 9827 b | 738.82586 | [Bonomo et al. 2023](https://ui.adsabs.harvard.edu/abs/2023A%26A...677A..33B/abstract) |

Published clocks can incorporate some of the same observations. This retrospective test shows how the choice of linear period affected a repeat prediction. It supplies no measurement of a changing physical orbital period. The primary tests use three hosts; additional sectors share these hosts and clocks. The original frozen-time result was zero supported repeats for these three hosts, and the original advancement decision still stands.

## Reproduction

From the repository root with the later-sector FITS cache present (see the original follow-up for the acquisition command):

```sh
.venv/bin/python -m science.multiplanet.later_drift
shasum -a 256 -c reports/phase6/later-drift/replay.sha256
shasum -a 256 -c reports/phase6/later-sectors/replay.sha256
```

All 11 frozen event series matched the original records. Two runs produced byte-identical measurement JSON and summary CSV. The offline suite passed 21 tests, with one live archive test deselected.

[All sector and clock comparisons](summary.csv) · [Event-level measurements](measurements.json) · [Archived NASA references](../../../experiments/phase6/withheld.json) · [Protocol](../../../experiments/phase6/LATER_DRIFT.md) · [Original frozen results](../later-sectors/README.md)
