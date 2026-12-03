# Does a narrower companion mask recover usable transit timings?

The capped mask restored 63,802 of 79,820 cadences (79.9%) in five previously empty training light curves across four hosts. All five yielded at least one accepted local transit time in the blind residual search. None of the four hosts had consistent blind periods across the three training sectors. Period-guided tracking supplied comparable forecasts for two hosts. Neither forecast model passed the later photometric repeat screen in either host.

## Where the observations returned

| Host | Previously empty sector | Cadences retained / available | Accepted blind transit centers in that sector |
|---|---:|---:|---:|
| TOI-1749 | 14 | 14,761 / 18,424 | 12 |
| TOI-1749 | 15 | 9,439 / 11,822 | 8 |
| TOI-2096 | 14 | 14,718 / 18,423 | 19 |
| TOI-451 | 4 | 11,829 / 14,790 | 3 |
| TOI-561 | 45 | 13,055 / 16,361 | 3 |

The original six-hour half-width removed the entire orbit in these light curves. We froze one intervention: limit the half-width to 10% of the fitted period, retaining the original width when it was narrower. The cap leaves 80% or more of *orbital phase* available. The fraction of actual observations retained depends on sampling. In TOI-561 sector 45 the blind stronger and residual peaks both rounded to 0.4434 days. A narrower mask can leave the first signal visible, so even three acceptable local timings need not belong to a second object.

## Later-sector clocks

Each model used only the first three training sectors. The guided search anchored both periods to photometric peaks from the first sector and fitted each later sector's phase freely. The two models were frozen together before evaluation. Timing error is mean absolute distance to the closest predicted center in minutes. The repeat screen uses unmasked photometry across measurable forecast windows; its contrast cutoff is 3.

| Host | Later sector(s) | Accepted guided test centers | Linear error | Sinusoidal error | Repeat contrast, linear / sinusoidal |
|---|---|---:|---:|---:|---:|
| TOI-1749 | 86 | 12 | 99.7 | 152.1 | 1.33 / −1.01 |
| TOI-2096 | 60 | 7 | 92.7 | 129.3 | 0.10 / 2.17 |
| TOI-451 | 107 | — | — | — | Too few training centers |
| TOI-561 | 46, 72 | — | — | — | Too few training centers |

TOI-451 had 3, 1 and 1 accepted guided training centers. TOI-561 had 1, 1 and 0. The minimum is two per training sector. The [outcomes table](outcomes.csv) includes both search methods across all five reserved host-sector pairs. Empty score cells identify clocks that could not be fitted.

Both fitted linear clocks had smaller timing errors in their single test sectors. Their repeat contrasts stayed below threshold despite 38 and 47 measurable forecast windows. These hosts were selected for a known preprocessing failure and the guided search restricts the periods it can return. The experiment establishes that limiting the mask can restore measurements and make a forecast comparison possible. It provides no independent confirmation of a recurring planetary signal or a population-level preference between clocks.

## Reproduction

The [frozen protocol](../../../experiments/phase6/capped-mask/PROTOCOL.md) uses the original products and splits. The [coverage table](coverage.csv) compares widths and retained cadences at the same first-pass peak for each extraction. For period-guided searches those uncapped counts are counterfactual because the original pipeline could lack an anchor. The [frozen baseline](../cross-system/README.md) records actual uncapped outcomes. The host directories contain the fitted coefficients, measured centers, rejected events, forecasts matched to individual timings, and repeat statistics.

From the repository root with the original cached FITS products and project environment:

~~~sh
python -m science.multiplanet.capped_mask train
python -m science.multiplanet.capped_mask test
shasum -a 256 -c reports/phase6/capped-mask/replay.sha256
shasum -a 256 -c reports/phase6/cross-system/replay.sha256
python -m pytest -q
~~~

Offline replay reproduced all ten new result files byte for byte. All 21 frozen cross-system result checksums verified. The repository suite recorded 28 passed and one deselected.
