# Experiments

The first recorded experiment is the [WASP-18 b recovery smoke test](../reports/wasp18-sector02/REPORT.md). It used one real light curve. The offline test suite uses explicitly synthetic FITS fixtures.

## Draft for the next milestone

Freeze a 5–10-target sample by verified availability of public two-minute SPOC products. Include strong confirmed planets, challenging cases, and a separate set of catalogue false positives. Record every inclusion, exclusion or failed run. Compare blind periods and epochs after searching. Predefine how harmonic matches are scored and report them separately from direct recoveries.

Start injection recovery at 10–20 trials with fixed seeds and host assignments. Insert synthetic signals into observed photometry before ExoHunter normalization and detrending. Record which processing has already been applied by SPOC, because injections into PDCSAP cannot test transit suppression by the SPOC pipeline itself. Include uninjected controls to measure false-positive detections. Predefine recovery criteria and thresholds, report numbers of injections and distinct hosts, and use host-aware uncertainty when repeated trials share a light curve. Retain failures and timing records.

Weak-signal sensitivity and false-positive rates require this controlled evaluation. ML evaluation follows an interpretable baseline and host-grouped held-out splits.
