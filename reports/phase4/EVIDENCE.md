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
