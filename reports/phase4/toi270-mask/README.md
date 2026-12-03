# Does removing TOI-270 c reveal b?

**The top residual BLS peak missed b in all three datasets.** The primary sector 3 comparison reproduced the original unmasked peak at 5.656975 days. Removing the observed cadences within two hours on either side of c's published transit centers shifted the winner to 5.686347 days. The reference period of b is 3.360156 days.

| TESS sectors | Removed / usable cadences | Unmasked → masked peak (days) | Masked score | Covered b events before → after | Masked peak events overlapping b |
|---|---:|---:|---:|---:|---:|
| 3, original benchmark | 239 / 12,974 | 5.656975 → 5.686347 | 19.00 | 6 → 6 | 0 |
| 4, repeat observation | 476 / 14,444 | 5.660264 → 7.585769 | 14.12 | 5 → 5 | 0 |
| 3 + 4 | 715 / 27,418 | 5.659483 → 5.690473 | 21.15 | 11 → 11 | 0 |

Each remaining b event counted here has at least five usable in-window cadences. Counts alone do not establish adequate signal-to-noise. The archived b reference lacks a duration, so the original evaluation uses each candidate's fitted duration for coverage and epoch tolerance. Every masked peak exceeds the score threshold of 7, but all fail the period and overlap checks. Sector 3 also has only two covered events at its residual peak.

## What won after masking c?

A post-hoc comparison of the saved winners with the published ephemeris of planet d provides a plausible explanation. The search grid ends at ten days. Planet d's 11.38014-day period falls outside it, but a box recurring twice per orbit can still line up with d's transits. The combined masked winner, 5.690473 days, is within 0.008% of half d's period. Of its six covered centers, four fall 3–8 minutes from predicted d transits. The two others fall approximately halfway between successive d transits. Sector 3's two covered centers both fall within 12 minutes of d transits. In sector 4 the winner lies near two-thirds of d's period and two of its three covered centers fall within five minutes of d. These are timing associations; the search did not establish the source of every residual dip. [Discovery ephemerides and prior attribution](../timing/README.md)

At b's published times the earlier timing audit measured median dimming of about 951 ppm and 864 ppm in sectors 3 and 4. Measuring depth at supplied times asks a different question from ranking an unknown period first. The paired experiment shows why removing the strongest known companion once can still leave a weaker planet below another periodic signal.

## Design and replay

Commit 5e9dfd0 fixed the c mask, datasets and recovery rules before execution. Both arms use identical reflected, sector-wise detrending. Only masked cadences are dropped before the full-grid search. The search receives no period or epoch for b. All six winning peaks are written to disk before b's archived reference is read. Each input FITS digest is recorded. These three comparisons reuse two sectors of the same system and cannot estimate a survey-wide recovery rate. The original benchmark is preserved.

With the Phase 3 and 4 FITS caches in place, run from the repository root:

```sh
uv run --locked python -m science.vetting.mask_toi270
shasum -a 256 -c reports/phase4/toi270-mask/replay.sha256
uv run --locked pytest -q
```

Two runs reproduced both result files byte for byte. The offline suite passed 18 tests with one live archive test deselected.

[Frozen protocol](../../../experiments/phase4/MASK_TOI270.md) · [Blind peaks and event centers](blind-peaks.json) · [Reference evaluation](evaluation.json)
