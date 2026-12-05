# Host and feature leakage audit

| Control | Verified result |
|---|---|
| Allocation before feature processing | The 143-source manifest assigned each TOI to a host split before feature extraction. One training confirmed host lacked two measurable events and was excluded without replacement. |
| Host overlap | Each retained row has a unique TIC, one sector and one signal. The initial selection also excludes sky positions within three arcseconds of a previously picked target. This catches obvious duplicate identities and does not resolve every shared aperture or unresolved binary. |
| Duplicate inputs | SHA-256 was verified at feature extraction and unique hashes were enforced at training/evaluation. No synthetic examples or light-curve variants were used. |
| Fit scope | Across-host imputation, missingness indicators, scaling and estimators were fit on the 83 training hosts. The 29 validation hosts determined cutoffs and model selection. The 30 test hosts supplied final evaluation only. Median filtering operates separately on each light curve. |
| Feature allowlist | Each checkpoint receives a named subset of 11 flux/coverage features. Identifiers, labels, disposition, confirmation matches, sector, catalogue multiplicity, sky coordinates and the raw ephemeris are excluded as model columns. |
| Test lock | Cohort `ba79269`, feature and training plan `e382727`, checkpoint/selection lock `84761a9`. The first evaluation stopped without exporting metrics due to a Pandas indexing mismatch in rule-score bootstrapping. `c652794` made the rule array positional before rerunning. Frozen checkpoint and threshold hashes were unchanged. |
| Missing evidence | Four odd/even statistics are missing across the full cohort. Models use training medians and training-observed missingness indicators. The rules apply zero penalty for unavailable odd/even or secondary evidence. |
| Multiplicity | Confirmed-system counts were retained for error analysis only. The confirmed-table exposure and one-signal-per-TIC sampling make this a limited multiplicity check. |

## Residual bias

Every class uses the same TOI columns to define event windows, but those values can reflect different amounts of follow-up. Confirmed clocks may be more accurate and baseline labels may use evidence related to the same photometry. That is a possible proxy even though raw catalogue clocks are withheld as predictors. The scope is vetting publicly catalogued, period-supplied signals. A next evaluation could freeze original SPOC trigger clocks independently of follow-up, include more sectors and worse sampling, and apply selection to a larger set with survey-like class proportions.

The pilot checks host IDs and file bytes, and does not claim independence from sky field, observing sector, common systematics, or all neighboring contaminating sources. The bootstrap resamples hosts within the frozen test cohort and does not measure systematic shifts in the survey sample.
