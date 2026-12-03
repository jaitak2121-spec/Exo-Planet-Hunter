# Can two TESS sectors predict later transits?

Yes for all three primary tests. Fitting the period and epoch to the discovery sector and the first later sector produced detectable dimming in seven of the eight remaining sectors. The original single-sector clocks passed in zero of eight on the same photometry. No published timing parameters were supplied to the refit or the test.

| Planet | Fitting sectors | Seed → fitted period (days) | First test sector | Median dimming (events) | Additional tests |
|---|---|---|---:|---:|---|
| TOI-561 b | 8, 35 | 0.44663635 → 0.44657029 | 45 | 281 ppm (51) | 46 and 72 passed |
| TOI-776 b | 10, 37 | 8.23737676 → 8.24657304 | 63 | 952 ppm (4) | 90 and 101 passed; 100 insufficient |
| GJ 9827 b | 42, 70 | 1.20890776 → 1.20897429 | 92 | 531 ppm (16) | No further sector in the manifest |

The primary contrasts were 7.70, 14.41 and 11.16 respectively, against a threshold of 3. In the inconclusive TOI-776 sector 100, the fitted times yielded 584 ppm median dimming across only two events; three were required. The full-period values, fitted mid-transit times in BTJD, training hashes, period bounds and alternative solutions are in [clocks.json](clocks.json). Numerical precision in that file describes the grid solution rather than a statistical uncertainty.

## Interpretation

Two well-separated observations constrain how much timing error can accumulate between transits. Here the refit preserved the approximate discovery period and searched nearby periods and phases using weighted box least squares. The transit width was fixed from discovery. All winning periods lay inside the search bounds. The earlier masked detection supplied the seed; its original companion search had used published companion clocks. From that seed onward this experiment used only observed flux, uncertainty, timestamps and the recorded discovery settings. Removing the companion masks for both arms avoided injecting catalogue timing information. It also means individual event counts can differ from the earlier masked audit.

These are retrospective predictions for sectors excluded from the fits. The project had already inspected these systems and observations during earlier work. Three selected known planets share only eight evaluation sectors; multiple sectors on one host are correlated. The test supports two-sector refinement for these cases and supplies neither a blind discovery rate nor a newly qualified host under the original advancement protocol.

## Reproduce

Run with the discovery and later-sector FITS caches available. The protocol was committed before fitting and the clocks were committed before this experiment evaluated the eight test sectors. Two complete runs produced identical digests for the clock file, event-level results and summary CSV. Prior frozen and catalogue-assisted checksums also matched. The offline suite passed 21 tests with one live archive test deselected.

```sh
.venv/bin/python -m science.multiplanet.two_sector train
.venv/bin/python -m science.multiplanet.two_sector test
shasum -a 256 -c reports/phase6/two-sector/replay.sha256
```

[Protocol](../../../experiments/phase6/TWO_SECTOR_CLOCKS.md) · [All eight test outcomes](summary.csv) · [Individual event depths and clock digest](test.json) · [Earlier published-clock audit](../later-drift/README.md)
