# Held-out stellar-host evaluation · 5 December 2026

**The trained classifier ran end to end. The experiment did not establish an advantage over conventional vetting.** Logistic regression won validation by average precision (0.822) and stayed locked for testing. It ranked the test candidates below S/N and the transparent rule. The test set is small, and the uncertainty intervals overlap.

## Data and method

| Split | Confirmed planet | False positive (FP) | False alarm (FA) | Distinct hosts |
|---|---:|---:|---:|---:|
| Training | 27 | 28 | 28 | 83 |
| Validation | 10 | 10 | 9 | 29 |
| Held out | 10 | 10 | 10 | 30 |
| Total | 47 | 48 | 47 | 142 |

The NASA snapshot was frozen on 5 December 2026, 15:08 IST. The queries and SHA-256 digests are in `dataset/manifest.json`. The manifest held 143 observations. One confirmed training target lacked two measurable transit windows. The bounded NASA TOI query excluded 4,318 rows with dispositions other than CP, KP, FP or FA before sample construction. A confirmed example required a catalogue match in both TIC and period. FP and FA are catalogue labels for the supplied signal, not assertions about whether the star hosts planets. The observation is the earliest accessible eligible two-minute SPOC sector for each host.

The 11 inputs summarize depth, approximate white-noise S/N, cadence scatter, long-trend variability, measured event count, phase coverage, proximity to gaps, transit shape, odd/even discrepancy, same-duration phase-0.5 secondary significance, and event-depth consistency. Transit duration sets the windows. This first model uses no periodogram, pixel localization or contamination attributes. The S/N proxy omits time-correlated errors. The fixed median filter can attenuate features, and a phase-0.5 secondary check can miss eccentric eclipses. Cohort size and the lack of a matched external validation sample did not justify a CNN.

## Results

PR AUC is reported as average precision (AP). F1 and the confusion matrices use each method’s frozen validation threshold. Counts are TN / FP / FN / TP. Brier is reported for scores on the probability scale. S/N and rules supply ranking statistics.

| Method | Precision | Recall | F1 | Balanced accuracy | ROC AUC | AP | False positive rate | Counts | Brier |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| Majority | 0.000 | 0.000 | 0.000 | 0.500 | 0.500 | 0.333 | 0.00 | 20 / 0 / 10 / 0 | 0.333 |
| S/N | 0.500 | 1.000 | 0.667 | 0.750 | 0.850 | 0.676 | 0.50 | 10 / 10 / 0 / 10 | — |
| Vetting rule | 0.455 | 1.000 | 0.625 | 0.700 | 0.840 | 0.745 | 0.60 | 8 / 12 / 0 / 10 | — |
| Logistic (selected) | 0.500 | 1.000 | 0.667 | 0.750 | 0.735 | 0.493 | 0.50 | 10 / 10 / 0 / 10 | 0.202 |
| Random forest | 0.600 | 0.900 | 0.720 | 0.800 | 0.850 | 0.692 | 0.30 | 14 / 6 / 1 / 9 | 0.147 |
| Boosted trees | 0.500 | 1.000 | 0.667 | 0.750 | 0.805 | 0.565 | 0.50 | 10 / 10 / 0 / 10 | 0.184 |
| Logistic without shape family | 0.476 | 1.000 | 0.645 | 0.725 | 0.765 | 0.531 | 0.55 | 9 / 11 / 0 / 10 | 0.196 |
| Logistic without consistency family | 0.500 | 0.700 | 0.583 | 0.675 | 0.750 | 0.556 | 0.35 | 13 / 7 / 3 / 7 | 0.226 |
| Logistic without noise family | 0.526 | 1.000 | 0.690 | 0.775 | 0.780 | 0.535 | 0.45 | 11 / 9 / 0 / 10 | 0.196 |

The selected model’s host-bootstrap 95% intervals were AP 0.290–0.831, F1 0.444–0.839 and balanced accuracy 0.639–0.861 (2,000 resamples). The rule’s AP interval was 0.466–0.957. These are separate intervals and do not establish equivalence or significant differences. The simple rule uses S/N minus odd-even and positive secondary penalties. It is a comparable fixed subset of conventional diagnostics, not the entire earlier ExoHunter vetter. The forest had the fewest false positives of the ML models at its tested cutoff, and missed one genuine planet. We retain the validation-selected model. Full intervals, calibration points and slices for each model are in `results/evaluation.json`.

The selected model correctly flagged 10/10 confirmed signals. It correctly screened 4/10 catalogue FPs and 6/10 FAs. In the weak measured-depth slice (<1,000 ppm absolute), it kept all 4 confirmed signals and falsely kept 4 of 13 negatives. No held-out row met the predeclared measured gap-edge definition, so the study has no near-gap performance estimate. Both known multi-planet hosts in test were confirmed positives and flagged. Two positives do not support a meaningful multiplicity performance estimate. The preset 0.10 abstention margin around the logistic cutoff abstained on 0/30 hosts. Scores are uncalibrated for the deployment population and the calibration plot is descriptive for this enriched sample.

All three logistic ablations raised held-out AP relative to the full logistic, while their validation APs were lower. These reversals and the small cohort limit conclusions about which feature group generalizes. Validation-only single-column permutations illustrate score dependence within this cohort. The error bars are permutation standard deviations and are not uncertainty intervals for external scientific importance.

## Case audit

- **TOI-2604.01, sector 35.** Catalogue-confirmed. Logistic score 0.640 and rule agrees with the planet-like flag. Median replacement of S/N lowers the score by 0.088, while the measured coverage lowers it by 0.101 relative to the training median. A signed score change reflects model behavior conditional on other values, without establishing causation.
- **TOI-1459.01, sector 17.** Catalogue false alarm. Logistic score 0.825 and rule also flags it as planet-like. Measured event count contributes +0.071 relative to the training median, and event-depth consistency contributes +0.026. Odd/even evidence is missing. This is a failure even though the score exceeds the 0.374 threshold by 0.451. Check additional sectors and pixels before prioritizing a signal like this. The case alone does not identify the mechanism of the false alarm.

The remaining errors and each score are available in `results/predictions.csv`. No classification from this experiment confirms a new exoplanet.

## Artifacts and resources

Model configurations, fitted transforms, validation cutoffs and checkpoint hashes are in `results/frozen.json`; six trained Joblib files are under `checkpoints/`. The case explorer and dashboard captures show actual checkpoint inference on real held-out photometry. All scientific plots are supplied as PNG (300 dpi) and SVG under `results/figures/`. The sources, manifest, file receipts and features are in `dataset/`. Raw products are fetched from recorded URLs and take about 265 MiB of local storage. Training used one local CPU thread per estimator, approximately 0.013 s logistic, 0.090 s forest and 0.018 s boosted fit time. FITS processing and bootstrapping take longer than training. No paid computing was used.

The demo runs offline locally and has no public application deployment. The baseline project remains independently versioned on `main`. The ML branch, independently runnable code, preserved prior package and v2 evidence make the work ready for technical review. Organizer eligibility and AI-assistance permission remain open.
