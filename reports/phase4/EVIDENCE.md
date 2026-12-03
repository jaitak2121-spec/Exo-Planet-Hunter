# Phase 4 preliminary grant evidence

Across 80 near-gap trials from six held-out stars, the gain in preserved injected depth with reflected padding was positive for every host. One host had an especially large effect. Omitting it still left a gain of 30.3 percentage points. The audit measures the local survival of an injected transit; overall detection efficiency remains much less precisely constrained.

Three high-scoring signals matched published false positives. Only one of these also showed a flagged secondary. Two confirmed-planet matches showed that same flag. These observations motivate combining photometry with independent localization and follow-up. The grant evidence supports a reproducible baseline and a targeted preprocessing study. Independent source localization and astrophysical validation remain open.

[Per-star audit](AUDIT.md) · [Candidate dossiers and vetting](VETTING.md) · [Literature review](LITERATURE.md) · [Phase 3 evidence](../phase3/CLAUDESTRONOMY_EVIDENCE.md)

## Verification

The offline suite passed 15 tests; one live archive test was deselected. Repeating both Phase 4 analysis modules reproduced the SHA-256 digests of candidates.json and per-star.csv. The archived Phase 3 replay matched its scientific tables, and 130 previously published experiment and configuration files matched the Phase 3 checkout byte for byte.

Run from the project root with the Phase 3 FITS cache present:

```sh
uv run --locked python -m science.vetting.phase4
uv run --locked python -m science.vetting.audit
uv run --locked pytest -q
```

## Repeat-sector timing and signal attribution

In the TOI-270 system the strongest blind peak matched planet c in period and aligned with all six measurable event centers across two TESS sectors. None aligned with b or d. The shallower dips of the named target, b, were visible at its published clock. This example shows why a single-peak pipeline can detect a real companion while missing its benchmark target.

Of seven below-threshold repeats, three confirmed planets returned above threshold when only the period was corrected. Accumulated shifts of 90–139 minutes displaced their predicted transit windows. All three also passed at the full published ephemeris. The known false positive TOI 147.01 likewise repeated after a period correction, illustrating why recurrence alone cannot confirm a planet. Its archived catalogue epoch was unavailable. These retrospective results explain individual failures while preserving the original blind benchmark and repeat counts. [Timing audit and event-level evidence](timing/README.md)

## Removing a known companion

Masking TOI-270 c's published transit windows and repeating the blind search failed to put TOI-270 b first in either individual sector or the combined light curve. In the combined run, 11 predicted b transits retained coverage. The winning 5.690473-day signal overlapped none of them. Its period was close to half planet d's published period, and four covered peak centers lay within eight minutes of predicted d transits. This negative result documents a failure mode for the current single-peak pipeline even after companion masking. The two sectors come from one system, limiting any inference about completeness. [Paired results and reproducibility](toi270-mask/README.md)

## Recovery after masking both TOI-270 companions

With fixed windows around the published transits of c and d, the blind residual search recovered b in sector 3 and in the combined sector 3+4 data. The combined winner had a period of 3.361380 days against the published 3.360156 days, a score of 12.15 against a threshold of 7, and event overlap at all 11 covered b transits. Sector 4 alone missed b and returned a below-threshold peak at 0.354224 days. Masking c alone missed b in every comparison. The combined and sector 3 results share observations. This is evidence for conditional recovery in a known multi-planet system. The original benchmark still counts TOI-270 b as missed. [Paired results and reproducibility](toi270-mask-cd/README.md)
