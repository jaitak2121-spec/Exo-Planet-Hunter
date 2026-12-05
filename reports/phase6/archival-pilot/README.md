# Fresh isolated-system archival pilot

**None of the six early-sector peaks met the frozen criteria for later-sector testing.** This pilot covered TOI-1266 and TOI-904. Their four reserved light curves remained unopened. The pilot produced no new candidate and supplies no constraint on signals below its search threshold.

## Cohort and isolation screen

The frozen pool held 12 named systems. TOI-700 had already been analyzed by the project. Eight other systems lacked the required multi-planet set of complete BJD-TDB transit clocks in the catalogue query. TOI-1468 failed the isolation screen, with CROWDSAP about 0.91 and a bright nearby Gaia source. Both selected systems had CROWDSAP above 0.99 in each early sector and no Gaia source within four magnitudes of the target in the SPOC aperture plus a one-pixel halo. A catalogue screen has limited resolution and cannot rule out unresolved companions. [Cohort, catalogue snapshot and Gaia fields](../../../experiments/phase6/archival-pilot) · [TESS products at MAST](https://archive.stsci.edu/missions-and-data/tess)

| System | Early sectors | Reserved sectors | Quality-selected cadences after masking |
|---|---|---|---:|
| TOI-1266 | 14, 15 | 21, 22 | 31,643 / 32,444 |
| TOI-904 | 12, 13 | 27, 38 | 27,327 / 28,999 |

## Masked early search

We masked catalogue transits of b and c in each system, then searched the combined detrended early light curves using box least squares. The period grids contained 40,414 and 39,419 trials. Phase coverage and contrast were measured independently in each early sector at each selected period and epoch. The screening rule required combined score ≥7 and contrast ≥3 with at least three measurable events in both sectors. None of the six peaks matched the two masked planet periods or their tested harmonics. All six fell below the combined and two-sector contrast requirements.

| System | Peak period (days) | Combined score | Early sector contrasts in order |
|---|---:|---:|---:|
| TOI-1266 | 1.04218 | 5.85 | 2.05 / 1.69 |
| TOI-1266 | 0.83938 | 5.23 | 0.30 / 2.66 |
| TOI-1266 | 8.09982 | 5.07 | 1.74 / 1.19 |
| TOI-904 | 2.54301 | 5.64 | 1.06 / 3.16 |
| TOI-904 | 3.17355 | 5.22 | 2.31 / 2.71 |
| TOI-904 | 0.59704 | 4.99 | 2.65 / 1.91 |

TOI-904's 2.543-day peak illustrates the reason for requiring two early sectors. One sector passed the contrast screen, while the other had six measurable windows and a contrast of only 1.06. The frozen rule sent zero forecasts forward. The [early record](early-search.json) preserves all periods, epochs, depths, window counts and rejections. The [later-stage record](later-results.json) records the four unused sectors and the digest of the sealed early search. No later photometry was downloaded, and no pixel attribution was attempted.

This is a two-system feasibility pilot. It tests the highest-power peaks under one BLS grid and one timing model. The period search ends at 10 days, requires short transit shapes, and vetoes possible harmonics. A later candidate search may have different completeness if the signal varies in transit time, falls outside the grid, or has few transits per sector.

## Replay

The [protocol](../../../experiments/phase6/archival-pilot/PROTOCOL.md) fixes both splits and the advancement rule. Use the TESS cache at `data/phase6-archival-pilot` and the committed cohort record. The acquisition command re-queries live catalogues, so replay uses the frozen manifest and already cached early FITS files.

~~~sh
python -m science.multiplanet.archival_search search
python -m science.multiplanet.archival_search evaluate
shasum -a 256 -c reports/phase6/archival-pilot/replay.sha256
~~~

Both output files reproduced byte for byte. The prior TOI-2096 mismatch results passed their checksum checks. The repository test suite recorded 30 passed and one deselected.
