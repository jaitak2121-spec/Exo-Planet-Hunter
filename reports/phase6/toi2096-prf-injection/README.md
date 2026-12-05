# Can the five-sector pixel fit distinguish the two sources at the measured depths?

The joint fit has limited source-recovery power at the observed dimming. It recovers the Gaia neighbor more often than TOI-2096 when the same loss is injected at each position. At the frozen timing-variation clock and the larger measured loss, it correctly supports the neighbor in 41.3% of trials and the target in 13.7%. The observed preference for the neighbor should be interpreted alongside that sensitivity difference.

| Frozen clock | Injected loss (e⁻/s) | Injected source | Correct pick | Correct supported | Wrong source supported |
|---|---:|---|---:|---:|---:|
| Linear | 0.070 | TOI-2096 | 55.7% | 3.7% | 0.8% |
| Linear | 0.070 | Gaia neighbor | 67.0% | 7.0% | 0.7% |
| Linear | 0.153 | TOI-2096 | 77.3% | 16.5% | 1.0% |
| Linear | 0.153 | Gaia neighbor | 90.1% | 36.2% | 0.7% |
| Timing variation | 0.070 | TOI-2096 | 49.0% | 3.5% | 2.5% |
| Timing variation | 0.070 | Gaia neighbor | 74.0% | 11.5% | 0.7% |
| Timing variation | 0.153 | TOI-2096 | 72.8% | 13.7% | 2.6% |
| Timing variation | 0.153 | Gaia neighbor | 93.7% | 41.3% | 0.5% |

A pick uses the higher single-source improvement. A supported pick also requires the joint detection and the favored source's conditional contribution to pass the existing phase controls at adjusted p ≤ 0.05. All percentages use 9,999 schedules per row and include ties and unsupported fits in the denominator. With no added signal, 1.1% of linear schedules and 2.9% of timing-variation schedules supported either source. At the stronger 2.804 e⁻/s loss measured for known planet c, every synthetic injection was correctly supported at either position and clock. That is an algorithm check at a larger loss amplitude. A real neighbor may be too faint to sustain such a loss.

## What was injected

Both measured losses from the joint timing-variation fit were injected using each candidate's calibrated pixel response in sectors 40, 41, 47, 53 and 60. Each scenario reused identical randomly shifted sector schedules, real noise, masks, gaps and weighting. We applied box-shaped losses to in-window cadences. All phase offsets were checked for injection spillover into the sidebands. Consequently adding a constant loss to each in-window pixel shifts its median by that amount exactly. We used the equivalent image translation for bulk trials and checked it against explicit cadence-level injection for both positions in each sector and clock. The JSON also records overlays at the exact frozen phase. Those add dimming to pixels that could already contain a signal and sit outside the recovery-rate calculation. At the exact timing-variation phase, both measured-depth neighbor overlays passed the support rule. Neither target overlay passed. The shallower target overlay still gave the neighbor the higher score.

The injection and recovery templates use the same PRF, a favorable assumption that omits response mismatch and uses constant absolute box depths. The trials reuse five sectors of one star. The rates describe sensitivity in these data under this injection design. They do not give the probability that either source caused the observed dimming. The real residual remains unclassified. [Injection protocol](../../../experiments/phase6/toi2096-prf-injection/PROTOCOL.md) · [Frozen joint fit](../toi2096-prf-joint/README.md)

## Replay

Use the TESS and calibration FITS caches referenced by the earlier pixel studies. The [recovery table](recovery.csv) gives exact counts, and the [summary](summary.json) includes the frozen-phase overlays.

~~~sh
python -m science.multiplanet.toi2096_prf_injection
shasum -a 256 -c reports/phase6/toi2096-prf-injection/replay.sha256
~~~

Both numeric outputs reproduced byte for byte. The earlier joint fit, individual PRF comparison and pixel diagnostics passed their frozen checksum checks. The repository suite recorded 30 passed and one deselected.
