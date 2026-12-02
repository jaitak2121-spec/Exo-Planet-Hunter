# Experiments

| Study | Inputs | Evidence |
| --- | --- | --- |
| Phase 2 initial WASP-18 b smoke | One TESS SPOC file, original nearest-padding median | [Archived pilot](../reports/wasp18-sector02-nearest-pilot/REPORT.md) |
| Phase 2 corrected WASP-18 b smoke | Same file and saved catalogue, reflected padding | [Corrected result](../reports/wasp18-sector02/REPORT.md) |
| Phase 3 blind benchmark | 16 confirmed systems, six public TOI controls and eight field stars | [Benchmark](../reports/phase3/BENCHMARK.md), [acquisition receipts](../reports/phase3/acquisition.json) |
| Phase 3 injection recovery | 16 development and 144 held-out injections into different TESS field stars | [Injection results](../reports/phase3/INJECTION_RECOVERY.md) |
| Phase 3 preprocessing and control comparisons | Four paired detrending methods and thresholds 5/7/10/15/20 | [Preprocessing and controls](../reports/phase3/PREPROCESSING.md) |

The Phase 3 manifest and protocol were hashed before any Phase 3 blind detections. With the primary timing result preserved, missing or ambiguous default timestamps prompted a separately archived alternate-ephemeris sensitivity analysis. Synthetic tests are exercised in the ordinary unit suite; empirical results come from frozen archival observations and separately labelled injected signals.
