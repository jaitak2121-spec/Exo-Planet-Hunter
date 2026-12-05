# ExoHunter ML · fresh SPOC-trigger evaluation

**The frozen random forest improved the candidate ranking over the frozen conventional rule. The primary logistic comparison was inconclusive.** The forest achieved average precision (AP) of 0.728 versus 0.597 for the rule. The paired difference was +0.131, with a multiplicity-adjusted interval of +0.049 to +0.203. Its frozen decision cutoff still flagged 109 of 160 false positives and missed 25 of 160 confirmed signals. This supports a ranking benefit in this sample and leaves automatic vetting unvalidated.

## Cohort and data lineage

The protocol was committed at `73f86d2`, the 320-host roster at `0eee577`, and its unscored features at `4fb76cd`. Every pilot TIC, including the unsuccessful feature-extraction case, was excluded from this holdout. No retained TIC or FITS SHA-256 overlapped the pilot. The independent overlap audit also found no fresh–fresh or pilot–fresh catalogue positions within 3 arcseconds.

Delivery indexes were obtained for all 96 prespecified single sectors. The NASA TOI and confirmed-planet snapshots from the pilot were frozen inputs to labelling. The archive contained DV XML for 1,571 eligible catalogue hosts, of whom 1,421 had an accepted match (817 confirmed and 604 FP). The linkage ledger records all 1,784 inspected target-sector deliveries, including 363 without an acceptable unambiguous match. From the matched pool, 160 confirmed hosts and 160 FP hosts were sampled in the prespecified hash order. All selected hosts had same-sector two-minute light curves and usable features, giving 320 distinct hosts in 86 sectors. Of the five eligible FA hosts left after the pilot exclusions and catalogue cuts, none appeared in the single-sector DV indexes. No false alarms were evaluated and none were replaced with another label.

The fold for each host is anchored to the TPS attributes `orbitalPeriodInDays`, `epochTjd` and `trialTransitPulseDurationInHours` under `planetCandidate`, verified against that target's stored XML and checksum. Across the 320 hosts, the catalogue-link residual at the trigger epoch had median 6.71 minutes for confirmed planets and 7.18 minutes for FP labels. This measures agreement with the label reference at one epoch, not uncertainty in the trigger clock or typical error for unlinked triggers. [TESS data products specification, Table 36](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf#page=70)

## Ranking and frozen-cutoff results

AP summarizes precision over the ranked list. The paired tests compare AP on identical hosts with 2,000 bootstrap draws, preserving the class counts and using the same draw for both methods. The two secondary comparisons each use a 97.5% interval to provide a joint 95% familywise confidence level. Reported intervals are bootstrap estimates. The candidate thresholds remain as specified by pilot validation.

| Method | AP | ROC AUC | Precision | Recall | F1 | Balanced accuracy | False-positive rate | TN / FP / FN / TP | Brier |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| Majority | .500 | .500 | .000 | .000 | .000 | .500 | .000 | 160 / 0 / 160 / 0 | .500 |
| S/N | .594 | .592 | .500 | .981 | .662 | .500 | .981 | 3 / 157 / 3 / 157 | — |
| Vetting rule | .597 | .599 | .498 | .988 | .662 | .497 | .994 | 1 / 159 / 2 / 158 | — |
| Logistic (primary) | .636 | .677 | .563 | .863 | .681 | .597 | .669 | 53 / 107 / 22 / 138 | .243 |
| Random forest (secondary) | .728 | .697 | .553 | .844 | .668 | .581 | .681 | 51 / 109 / 25 / 135 | .238 |
| Boosted trees (secondary) | .697 | .667 | .498 | .938 | .651 | .497 | .944 | 9 / 151 / 10 / 150 | .272 |

| Prespecified comparison | AP difference vs rule | Paired interval used for inference | Outcome |
|---|---:|---:|---|
| Logistic, primary | +.039 | −.022 to +.099 | Inconclusive |
| Random forest, adjusted secondary | +.131 | +.049 to +.203 | Positive on this cohort |
| Boosted trees, adjusted secondary | +.100 | −.005 to +.190 | Inconclusive after adjustment |

The rule's fixed cutoff flagged 317 of 320 hosts. The forest's fixed cutoff discarded 50 false flags the rule would have kept, and it also discarded 24 planets the rule flagged while retaining one planet the rule missed. The selected logistic abstention band withheld 50 predictions. Of the 270 remaining, 169 were correct. The model scores are uncalibrated for survey prevalence.

The weak measured-depth slice (<1,000 ppm absolute) contained 26 planets and 37 FP hosts. The forest flagged 14 planets and 9 FPs, compared with 26 and 36 for the rule. The gap-edge slice contained only 4 planets and 15 FP hosts under the unchanged feature definition. The forest flagged 2 and 7, the rule 4 and 15, and logistic 0 and 1. These are small descriptive slices.

TOI-1385.01 in sector 16 illustrates a high-scoring FP. At the trigger clock the measured dip was about 23,000 ppm, and the pilot diagnostics found small odd–even disagreement and no positive depth at phase 0.5. Both the rule and logistic gave it very high scores. This single-sector evidence does not identify the FP mechanism. In sector 38, the confirmed TOI-6551.01 scored very low in logistic and fell below the rule's threshold. Strong dimming at phase 0.5 triggered the secondary penalty. A follow-up would need to distinguish a true secondary from another signal or photometric structure. Both examples are recorded in the predictions and have public source URLs in the manifest.

See the [precision–recall curves](figures/trigger-precision-recall.png) and [paired AP comparisons](figures/paired-model-rule-differences.png). The full bootstrap intervals, fixed-threshold metrics, scores and sample sizes are in [evaluation.json](evaluation.json) and [predictions.csv](predictions.csv).
## Scientific interpretation

An original TPS clock is the period and reference transit center at which the SPOC search first flagged a signal in the archived processing run. Some of the data are from reprocessed deliveries, so “original” here identifies the pre-fit trigger fields in that delivery. The pulse duration is the search template width. It can differ from the physical transit duration. The evaluator computed the pilot photometric diagnostics at those fields without recentering. A sideband deficit or missing odd/even measurement can therefore reflect coarse trigger timing, incomplete observations or astrophysics.

The catalogue clock was used to make sure the same named signal was being labelled. Its residual at the trigger epoch was a label-linkage check and was never a feature. This linkage gate favors triggers that agree with follow-up and omits unlinked signals, ambiguous aliases and unknown dispositions. The class quotas intentionally set a high confirmed fraction. Absolute precision and calibration from this experiment are specific to the enriched sample. Paired intervals measure resampling uncertainty at fixed catalogue mix, conditional on the model and matching procedure. They do not include training variability, common systematics across stars in a sector or catalogue label uncertainty. Comparison with the earlier pilot cannot isolate the clock effect because the clocks, stellar hosts and negative populations changed together.

This is a test of the frozen models transferred from catalogue-clock training to original trigger-clock inputs. A result here does not test whether training a new model on original triggers would improve performance. It also does not test blind detection completeness, earlier-than-catalogue prediction, or planet confirmation.

## Verification

The isolated replay reproduced the feature table, input lock, predictions and evaluation JSON byte for byte. All 320 archived XML trigger fields were independently checked against the manifest. The two focused TPS contract checks passed. The existing suite reported 30 passed and 1 deselected. Cached re-extraction took 4.85 seconds and cached scoring with bootstrap took 4.13 seconds on the local CPU. Public downloads were the main elapsed-time cost. No model was retrained and no paid computing was used.
