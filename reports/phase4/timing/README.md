# Why the repeat-sector predictions missed

We replayed the 14 repeat observations using their archived TESS photometry. Every frozen repeat event and depth matched the previous analysis. This retrospective audit changes the predicted times while keeping the flux, duration, event-coverage rule and detection threshold fixed. The eight targets without a selected repeat product remain unevaluated.

## Which planet produced the TOI-270 peak?

The blind search returned 5.656975 days. In the discovery paper the periods of b, c and d are 3.360080, 5.660172 and 11.38014 days. The blind result is within 0.057% of c. The timing distinguishes c from a possible half-period alias of d. Every measurable blind center aligned with c within the frozen 38.25-minute half-window. Neither b nor d aligned with any. Sector 3 had only two events with sufficient sideband coverage, both even cycles. Sector 4 supplied four more, including both odd and even cycles. The offsets from c ranged from −6.4 to +2.8 minutes in sector 3 and −34.0 to −15.6 minutes in sector 4. [Discovery ephemerides, Table 1](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/19356/Gunther_2019_NA_TOI_270_AAM.pdf?sequence=1)

| Published clock | Median measured depth in sector 3 (events) | Median measured depth in sector 4 (events) | Best original BLS power within 0.5% of period |
|---|---:|---:|---:|
| b | 951 ppm (6) | 864 ppm (5) | 43.54 |
| c | 3,581 ppm (2) | 3,926 ppm (4) | 201.52 |
| d | 2,894 ppm (2) | 3,102 ppm (2) | Outside grid |

At the fixed window width, c produced deeper dips than b in both sectors. The original single-peak search ranked c's period about 4.6 times higher in BLS likelihood improvement than b's best nearby period. This accounts for the mismatch with the named benchmark planet. The depth estimates use local medians and a common 76.5-minute window. The power ratio is descriptive and has no direct odds interpretation. Published transit-timing variations for c and d also limit extrapolation of their linear clocks. The original TOI-270 b benchmark miss stands. [Published timing analysis](https://doi.org/10.1093/mnras/stab3483)

## When did timing drift matter?

Of the seven observations originally below the repeat threshold, four passed when we changed only the period. We anchored the new prediction to the original blind transit nearest the first sector's midpoint. This isolates accumulated period error from any change to the starting epoch. A positive shift places the predicted dip later. For example, a roughly 12-second underestimate per orbit for WASP-4 b accumulated to 108 minutes over 548 orbits, exceeding the entire 103.5-minute measurement window.

| Target | Orbits from anchor | Shift (min) | Full window (min) | Frozen → period-only median (ppm) | Full published clock (ppm, events) |
|---|---:|---:|---:|---:|---:|
| HD 219134 b | 63 | −90.2 | 45.0 | −57 → 244 | 233 (8) |
| WASP-4 b | 548 | +108.2 | 103.5 | −11,343 → 24,977 | 24,958 (15) |
| WASP-96 b | 214 | +139.0 | 103.5 | −5,954 → 13,360 | 13,351 (6) |
| TOI 147.01, known false positive | 126 | −119.3 | 103.5 | −2,452 → 6,762 | Epoch unavailable in snapshot |

The first three also passed with both period and epoch set by the published ephemeris. For TOI 147.01 the catalogue-period change supports a mistimed eclipselike signal, with weaker attribution because the reference epoch was unavailable. Negative frozen depths mean the nominal in-transit samples were brighter than their local baseline. Shifting a window can also change which events meet coverage requirements. Here WASP-4 b changed from 16 measurable events to 15. These experiments establish sensitivity to prediction error. They do not measure orbital decay.

**Remaining three below threshold.** The recorded peaks for HD 21749 c, L 98-59 b and TOI 203.01 all failed the original period-match criterion. The full named-planet clocks for HD 21749 c and L 98-59 b yielded 156 ppm across four events and 435 ppm across 12, respectively, both above threshold. A catalogue-assisted recovery at a different clock does not satisfy the period-drift test. TOI 203.01 had a 0.403-day peak against a 51.945-day catalogue period and lacked an archived reference epoch. Its peak's origin remains unresolved.

**Other repeat outcomes.** TOI-178 b, TOI-700 d and TOI 137.01 each had only two measurable frozen events. At the full named-planet clock TOI-178 b remained below threshold and TOI-700 d had only one measurable event. TOI 137.01 lacked a reference epoch. The four original positive repeats remain positive in the published frozen record. Three were reference-matched planets, and the fourth was the TOI-270 companion signal.

## Interpretation and replay

The target set is small and selected. Testing known clocks after inspection cannot establish a new blind recovery rate. Event-depth contrast assumes independent events. Catalogue estimates can incorporate TESS observations, so agreement with catalogue times is a consistency check rather than an independent new detection.

With both original caches available, run the commands below. The offline suite passed 17 tests with one live archive test deselected. Two runs produced identical measurement digests.

```sh
uv run --locked python -m science.vetting.drift
shasum -a 256 -c reports/phase4/timing/replay.sha256
uv run --locked pytest -q
```

[Event depths, clock parameters and offsets](measurements.json) · [Audit design](../../../experiments/phase4/DRIFT.md) · [Frozen repeat results and data provenance](../followup/README.md) · [Archived reference choices](../../phase3/supplemental/observations.csv)
