# TOI-237 c joint transit timing

**The joint fit corrected the sector 69 timing error, but the reserved photometry still fell short of the repeat threshold.** The original forecast was 47 minutes late relative to the published clock. The new forecast was only 1.4 minutes early. It yielded a median depth of 1,192 ppm and contrast 1.06 in sector 69, below the original threshold of 3.

## Fit using sectors 2 and 29 only

The joint fit used 12 measurable windows in sector 2 and 11 in sector 29. Nine additional windows were excluded for insufficient coverage. We fit a fixed one-hour trapezoid, a slope and offset for each window's baseline, one positive depth per sector, and one shared linear clock. This lets all usable event samples constrain the period without treating every noisy single-event center as equally precise. The sealed clock retained the original orbit count and used no published c timing parameters. The prior known-b mask and reflected PDCSAP treatment were reused. [Frozen protocol](../../../experiments/phase6/toi237-joint-timing/PROTOCOL.md)

The training fit shifted the early anchors by −4 and −22 minutes. The selected period was **1.744862274223 days** (BTJD epoch **1367.801851243388**) versus the original **1.744892107159 days**. Withholding one event at a time moved the sector 69 prediction between **10.0 minutes earlier and 10.5 minutes later** than the joint fit. This diagnostic measures sensitivity to individual windows, not a calibrated forecast interval.

## Reserved sector 69

| Clock | Signed timing error versus published clock | Measurable windows | Median dimming (ppm) | Contrast | Phase rank |
|---|---:|---:|---:|---:|---:|
| Original two-sector BLS | 47.2–47.8 min late | 11 | 883 | 0.60 | 7/64 |
| Joint event fit | 1.42–1.43 min early | 10 | 1,192 | 1.06 | 5/64 |

The joint forecast ranked fifth among the 64 phases, with four shifted offsets at least as deep. The controls reuse the same photometry and the rank is descriptive. The earlier replay also measured contrast 1.27 at the published clock itself, with the published transit width. The improved timing therefore does not remove the limitation of the sector 69 photometry under the frozen sideband check.

The clock was committed at `a6cde82` before the new evaluation. Sector 69 had already been inspected at other clocks in the earlier published-planet replay. This is a retrospective forecast check and it establishes no new planet. [Original development replay](../discovery-controls/README.md)

## Reproduce

Offline replay reproduced the new training and test JSON files byte for byte. The earlier forecast and results passed their checksums, and the original sector 69 measurements reproduced exactly. The test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi237_joint_timing fit
python -m science.multiplanet.toi237_joint_timing test
shasum -a 256 -c reports/phase6/toi237-joint-timing/replay.sha256
shasum -a 256 -c reports/phase6/discovery-controls/replay.sha256
~~~

[Joint fit and event records](training.json) · [Reserved-sector measurements and phase controls](sector69.json)
