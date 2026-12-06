# TOI-904 additional-sector stack at the frozen clock

**The 2.543-day signal did not repeat in the additional-sector stack.** The eight newly tested sectors give a mean signed depth of **−59.9 ppm** across 64 usable transit windows. Negative depth means brightening. The frozen phase ranked **56th of 64** common offsets, and 81.6% of the independently shifted sector stacks were at least as deep.

## Public observations

The public MAST query for TIC 261257684 returned 12 qualifying single-sector, two-minute SPOC products. Sectors 12 and 13 defined the original search and sectors 27 and 38 had already been tested. We froze all eight other products before opening their flux. The archive query also returned six multisector SPOC rows and a 20-second sector 27 product. Neither entered the like-for-like stack. This census is scoped to targeted two-minute SPOC data and does not test FFI-only cutouts or other reductions. [MAST TESS data products](https://archive.stsci.edu/missions-and-data/tess/data-products) · [Frozen product list and MAST inventory](../../../experiments/phase6/toi904-stack)

The original period **2.543012784787149 days**, BTJD epoch **1631.4800840277576** and **45-minute** width were used without adjustment. The fit from the later timing investigation was not used. Each new sector was detrended and masked using the original PDCSAP procedure and frozen TOI-904 b/c ephemerides. All eight sectors met the requirement of at least three measurable event windows at every phase shift.

| New sector | Retained cadences | Frozen-phase windows | Median signed depth (ppm) | Rank out of 64 |
|---|---:|---:|---:|---:|
| 39 | 18,348 | 11 | −205.3 | 51 |
| 61 | 14,415 | 7 | +291.8 | 4 |
| 65 | 18,028 | 9 | +96.5 | 19 |
| 66 | 11,103 | 6 | +52.6 | 26 |
| 67 | 13,459 | 7 | +192.2 | 13 |
| 88 | 12,586 | 7 | −204.6 | 58 |
| 93 | 14,418 | 9 | −460.3 | 61 |
| 94 | 14,519 | 8 | −242.2 | 57 |

Positive depth is dimming. Rank 1 is the deepest among the 64 tested phases. Four of eight sectors showed positive depth. Sector 61 was the strongest positive at the frozen phase, but three shifted phases in that sector gave greater dimming. The new stack remains negative after dropping any single sector (−110.2 to −2.7 ppm).

## Stacks and controls

| Sector-balanced stack | Sectors | Windows | Signed depth (ppm) | 95% sector-resampling interval (ppm) | Common phase rank | Independent phase tail fraction |
|---|---:|---:|---:|---:|---:|---:|
| Additional observations only | 8 | 64 | −59.9 | −227.3 to +106.1 | 56/64 | 0.8158 |
| Additional plus previously checked sectors 27 and 38 | 10 | 81 | −18.8 | −180.5 to +146.4 | 43/64 | 0.6367 |

Each sector contributes its median event depth with equal weight. The main control shifts every sector by the same phase fraction. The second control randomly selects a separate offset for each sector, with 9,999 seeded draws. Both compare signed mean depth, so a larger value means stronger dimming. The intervals resample sectors, and the controls reuse the same flux data. These are descriptive checks rather than calibrated discovery probabilities. The all-sector check includes previously inspected data and is secondary.

The original constant-period clock had no consistent dimming at its predicted times, even when sector 27 was included. This result addresses the fixed clock and mask. By sector 94 the forecast is about 880 cycles from the recorded epoch. An error of about 1.5 seconds per orbit would move the predicted center by half the 45-minute box at that baseline if the reference epoch were exact. Other clock errors and timing variation remain outside this check.

![Per-sector depths and phase-controlled stacks](phase-controls.png)

## Reproduce

The protocol and eight product names were committed at `16cac03` before downloading new photometry. [Receipts](receipts.json) retain source URLs and hashes. [Results](results.json) and [phase table](sector-phases.csv) retain the signed measurements and controls. All 128 historical sector-phase measurements matched the prior report exactly. Offline replay reproduced the JSON and CSV byte for byte. The test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_stack download
python -m science.multiplanet.toi904_stack evaluate
MPLBACKEND=Agg python -m science.multiplanet.toi904_stack_figure
shasum -a 256 -c reports/phase6/toi904-stack/replay.sha256
~~~
