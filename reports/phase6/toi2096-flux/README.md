# Does TOI-2096 dim in both photometric products after masking planets b and c?

At the frozen modulated clock, the median forecast window remained dimmer than its sidebands in SAP and PDCSAP in sectors 53 and 60 under both mask orders. Neither sector passed the repeat screen in both flux products. Sector 60's PDCSAP pass depended on when the trend was estimated.

## Matched-cadence results

All depths below are sector medians in ppm. Each cell gives SAP / PDCSAP. The screen requires contrast ≥3 across at least three measurable forecast windows. The mask also removes known-planet samples from the local baseline sidebands.

| Sector | Clock | Unmasked depth | Mask after trend: depth | Mask after trend: contrast | Mask before trend: depth | Mask before trend: contrast |
|---|---|---:|---:|---:|---:|---:|
| 53 | Linear | 516 / 697 | 591 / 782 | 1.70 / 2.09 | 529 / 699 | 1.35 / 1.82 |
| 53 | Modulated | 707 / 635 | 712 / 464 | 2.13 / 1.37 | 753 / 472 | 2.10 / 1.40 |
| 60 | Linear | 135 / 42 | 332 / 407 | 0.74 / 0.91 | 146 / −34 | 0.33 / −0.08 |
| 60 | Modulated | 681 / 769 | 906 / 1,079 | 2.73 / 3.53 | 555 / 676 | 1.66 / 2.10 |

In sector 60 the modulated PDCSAP measurement rose from 769 ppm (contrast 2.17) before masking to 1,079 ppm (3.53) after excising known-planet windows from the detrended light curve. Excising the same timestamps before estimating the trend gave 676 ppm (2.10). Both masked comparisons use the same 43 windows and cadences. Removing cadences before filtering changes the segments available for the trend estimate. The amplitude and threshold crossing are therefore sensitive to preprocessing. The linear measurement in sector 60 also changes sign in PDCSAP. Sector 53 stays positive throughout.

## What the comparison establishes

SAP measures flux in the photometric aperture. PDCSAP applies the SPOC corrections to flux from the same exposures, so agreement is a processing robustness check. The two selected sectors had supplied the largest modulated depths in the five-sector stack. This retrospective check cannot establish how often such dimming occurs by chance. The masked modulated dimming persists outside the predicted transits of b and c; that observation alone cannot identify its source. The earlier five-sector phase-control result remains the relevant test of timing coherence. [Five-sector evidence](../toi2096-stack/README.md)

The frozen clocks and 5.675-hour duration were identical in every measurement. Each sector used matching SAP and PDCSAP timestamps. In sector 53 the mask removed 480 of 17,304 usable cadences (303 for b and 177 for c). In sector 60 it removed 335 of 12,646 (199 and 136). We reused the published linear ephemerides and uncertainty windows from the prior audit; unmodeled transit timing variations could shift individual known transits. [Protocol](../../../experiments/phase6/toi2096-flux/PROTOCOL.md) · [Reference ephemerides](../../../experiments/phase6/capped-attribution/clocks.csv)

## Reproduction

From the repository root with the original cached two-minute SPOC observations and project environment:

~~~sh
python -m science.multiplanet.toi2096_flux
shasum -a 256 -c reports/phase6/toi2096-flux/replay.sha256
~~~

The [scores](scores.csv) give all 24 sector, clock, product and masking combinations. The [measurements](measurements.json) contain per-window depths, FITS digests and coverage counts. Both new numeric files reproduced byte for byte. All native unmasked PDCSAP window depths matched the frozen measurements exactly. All 17 checked prior result digests verified. The repository suite recorded 29 passed and one deselected.
