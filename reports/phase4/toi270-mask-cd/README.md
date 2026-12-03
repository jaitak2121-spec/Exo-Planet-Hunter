# TOI-270 b after masking both known companions

The strongest residual BLS peak recovered TOI-270 b in sector 3 and in the joint search of sectors 3 and 4. Sector 4 alone missed b. The comparison below changes only whether cadences around d's published transits are removed. Both arms already mask c. The reference period for b is 3.360156 days.

| TESS sectors | Peak with c masked (days) | Peak with c and d masked (days) | Dual-mask score | Dual-mask depth (ppm) | Outcome for b |
|---|---:|---:|---:|---:|---|
| 3 | 5.686347 | 3.358442 | 9.64 | 852 | Recovered |
| 4 | 7.585769 | 0.354224 | 5.08 | 126 | Incorrect period, below score threshold |
| 3 + 4 | 5.690473 | 3.361380 | 12.15 | 851 | Recovered |

In sector 3 the fitted transit center was 1.62 minutes later than predicted at the reference comparison epoch, with overlap at all six covered b events. The combined result was 3.36 minutes late and overlapped all 11 covered events. Period errors were 0.051% and 0.036%, respectively, inside the frozen 0.5% tolerance. Both scores cleared 7.

Sector 4 retained five covered b events. Its winning box was six hours wide and repeated every 8.50 hours. With the archived candidate-duration fallback, that broad, frequent box overlapped all five windows by the cadence-count criterion despite its incorrect period. Its score also fell below 7. The sector 4 data contribute to the joint detection, but the sector 4 search alone provides no independent recovery.

## What the comparison establishes

Adding d's mask removed 239 additional cadences in sector 3 and 238 in sector 4. The two masks together removed 1,192 of 27,418 usable cadences in the joint run. The retained flux and uncertainty values were identical in the paired arms. All three c-only controls reproduced the archived results exactly.

The joint c-only winner was close to half d's period. Removing d's predicted transit windows changed which periodic signal ranked first and exposed a peak consistent with b. The search received no b period or epoch. The observing sectors and companion clocks were already known, and the joint dataset includes sector 3. These results demonstrate recovery conditional on known-companion masking in one system. The original single-peak benchmark still records a miss for b.

## Reproduction

Commit 1198364 fixed ±2-hour masks at c's and d's published transit times before these runs. The code saves the six blind-search winners before comparing them to b's archived reference. The BLS grid, detrending and recovery rules follow Phase 3. The b reference lacks a measured duration in the selected catalogue row, so the epoch and overlap checks use each winner's fitted duration.

With the original Phase 3 and Phase 4 FITS caches present, run:

```sh
uv run --locked python -m science.vetting.mask_toi270 --compare-d
shasum -a 256 -c reports/phase4/toi270-mask-cd/replay.sha256
uv run --locked pytest -q
```

Two runs reproduced both result files byte for byte. The offline suite passed 19 tests, with one live archive test deselected.

[Frozen protocol](../../../experiments/phase4/MASK_TOI270_CD.md) · [Blind peaks, event centers and FITS digests](blind-peaks.json) · [Catalogue evaluation](evaluation.json) · [Previous c-only experiment](../toi270-mask/README.md)
