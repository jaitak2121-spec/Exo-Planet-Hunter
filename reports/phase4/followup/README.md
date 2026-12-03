# Independent observation supplement

The fixed sample contains 16 confirmed planets and six catalogue false-positive controls. We froze product selection and the repeat screen in commit d389bb5 before acquiring follow-up photometry. The repeat search asks whether flux falls again inside transit windows predicted from the original blind period. A small period error accumulates over hundreds of orbits and can move a genuine transit outside its predicted window.

Of 14 later sectors examined, four supported the original peak, seven fell below the screen and three had insufficient events or variance. Eight targets lacked a later product in the inventories examined. HD 15337 b, WASP-62 b and pi Men c repeated at a benchmark-matched period. TOI-270 b repeated at a period that missed the specified planet. This experiment measures recurrence of a brightness signal. A different planet, eclipsing binary or stellar variation could also recur. The contrast statistic assumes independent event depths and its threshold has no measured population false-alarm rate.

## Pixel case studies

**WASP-4 b.** Across 18 measured events the strongest dimming pixel lay 0.18 pixel from the nominal target. Removing each event in turn preserved the peak pixel. One Gaia source projects into the optimal aperture using the nominal coordinates. The pixel data are consistent with dimming near the target.

**TOI 133.01.** Across four events the peak lay 0.21 pixel from the nominal target, despite this object's published false-positive disposition. Removing individual events moved the peak between two adjacent pixels. Eight Gaia sources project into the optimal aperture. These data cannot distinguish an on-target eclipse from unresolved or blended dimming.

![WASP-4 b difference image](402026209-difference.png)
![TOI 133.01 difference image](219338557-difference.png)

The brightest decrement is a pixel-scale estimator. Subpixel point-response fitting, pointing systematics, source motion and correlated pixel noise limit localization. The leave-one-event-out check measures sensitivity to individual events. It provides no astrometric confidence radius.

## Field and repeat measurements

All 22 Gaia DR3 queries succeeded through NASA IRSA. Counts include all catalogue sources within 60 arcseconds and depend on catalogue completeness. G-band brightness differs from TESS-band brightness. We used unpropagated coordinates and rounded the WCS position to the nearest stamp pixel for the two aperture checks. Positions alone cannot determine the fraction of each star's light entering the aperture. For the other 20 targets the cone inventory supplies field context only. This work uses ESA Gaia mission data processed by DPAC, and public NASA TESS data from MAST.

| Target | Repeat sector | Covered events | Median depth (ppm) | Repeat screen | Gaia sources |
|---|---:|---:|---:|---|---:|
| HD 15337 b | 4 | 5 | 271.9 | repeat support | 3 |
| HD 21749 c | 2 | 3 | -18.3 | below screen | 5 |
| HD 219134 b | 24 | 8 | -57.3 | below screen | 65 |
| L 98-59 b | 5 | 7 | 176.1 | below screen | 23 |
| LHS 3844 b | — | — | — | no later product in inventories | 6 |
| LTT 1445 A b | — | — | — | no later product in inventories | 2 |
| TOI-178 b | 29 | 2 | -48.4 | insufficient events or variance | 4 |
| TOI-270 b | 4 | 4 | 3093.8 | repeat support | 8 |
| TOI-700 d | 3 | 2 | 174.0 | insufficient events or variance | 25 |
| WASP-121 b | — | — | — | no later product in inventories | 44 |
| WASP-19 b | — | — | — | no later product in inventories | 86 |
| WASP-4 b | 29 | 16 | -11343.2 | below screen | 4 |
| WASP-43 b | — | — | — | no later product in inventories | 5 |
| WASP-62 b | 2 | 6 | 13047.8 | repeat support | 83 |
| WASP-96 b | 29 | 6 | -5953.5 | below screen | 2 |
| pi Men c | 4 | 3 | 310.3 | repeat support | 9 |
| TOI 133.01 | — | — | — | no later product in inventories | 8 |
| TOI 137.01 | 2 | 2 | 147.3 | insufficient events or variance | 16 |
| TOI 146.01 | — | — | — | no later product in inventories | 7 |
| TOI 147.01 | 29 | 6 | -2452.3 | below screen | 4 |
| TOI 151.01 | — | — | — | no later product in inventories | 11 |
| TOI 203.01 | 2 | 54 | -88.1 | below screen | 5 |

## Reproducibility

The three source manifests record product identity, retrieval URL and SHA-256. The earlier ESA and Potsdam acquisition failures remain archived. The Gaia CSV snapshots are included under `catalogue/`. From the repository root, with the verified Phase 3 cache present, run the commands below. The first three commands populate the separate Phase 4 cache. The analysis and tests then run offline.

```sh
uv run --locked python -m science.vetting.acquire_followup --kind repeat
uv run --locked python -m science.vetting.acquire_followup --kind pixel
uv run --locked python -m science.vetting.acquire_followup --kind gaia
uv run --locked python -m science.vetting.followup
shasum -a 256 -c reports/phase4/followup/replay.sha256
uv run --locked pytest -q
```

Two consecutive local analyses reproduced the diagnostic JSON and both image digests. The offline suite passed 16 tests with one live archive test deselected. A synthetic offset transit checked the pixel orientation, angular-coordinate transform and leave-one-out peak. All original dossiers, phase configurations and experiment reports are preserved.

[Full measurements](diagnostics.json) · [Summary CSV](summary.csv) · [Protocol](../../../experiments/phase4/FOLLOWUP.md) · [Original grant evidence](../EVIDENCE.md) · [IRSA](https://irsa.ipac.caltech.edu/) · [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3)
