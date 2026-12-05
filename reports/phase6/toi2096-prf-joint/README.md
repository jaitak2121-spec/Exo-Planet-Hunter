# Joint two-source fit across five TESS sectors

The Gaia neighbor gives the better single-source fit at the frozen timing-variation clock, including every leave-one-sector-out fit. The phase controls leave both the joint dimming and its source below the predeclared evidence threshold. At the linear clock, both fitted loss amplitudes are zero.

| Frozen clock | TOI-2096 loss (e⁻/s) | Gaia neighbor loss (e⁻/s) | Joint adjusted p | Target conditional adjusted p | Neighbor conditional adjusted p |
|---|---:|---:|---:|---:|---:|
| Linear | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 |
| Timing variation | 0.070 | 0.153 | 0.0888 | 0.6576 | 0.1059 |

The amounts describe absolute dimming within the pixel stamp. For each clock, the two source amplitudes are shared across sectors 40, 41, 47, 53 and 60. Each sector has its own calibrated response templates and a free constant background. The model compares TOI-2096 with Gaia DR3 1126422935075485184 at fixed positions. The same b+c mask, event windows and pixel weights as in the earlier study apply to the observed phase and all controls. Shared amplitudes assume stable absolute dimming across sectors. [Protocol](../../../experiments/phase6/toi2096-prf-joint/PROTOCOL.md) · [Original sector fits](../toi2096-prf-five/README.md)

At the timing-variation clock, the target-only fit improved on a flat image by 0.86 weighted squared residual units and the neighbor-only fit by 3.97. Allowing both positions gave 4.35. Removing the target template therefore cost 0.39, and removing the neighbor cost 3.49. The single-source target-minus-neighbor difference was −3.10, with a descriptive 95% within-sector event bootstrap interval of −13.67 to +6.95. Every omission favored the neighbor, with differences ranging from −5.88 to −1.07. Both loss intervals include zero.

Two of 31 common shifts achieved greater or equal joint improvement at the timing-variation clock. Among 9,999 controls with independently chosen shifts by sector, 887 matched or exceeded the observed joint improvement for at least one clock. Conditional tests compare the improvement lost when removing a source with the maximum across both sources and both clocks. They use the same shifted data and include ties. The neighbor's adjusted p of 0.1059 exceeds the 0.05 criterion. These probabilities describe the phase comparisons under the chosen null, with correlated pixels and overlapping phase windows.

The on-target check with known planet c selected 2.80 e⁻/s on TOI-2096 and zero on the neighbor. Its target-minus-neighbor difference was +54.61 (descriptive interval +32.50 to +99.81), and the joint fit ranked first among the 32 common phases. This stronger signal shows that the templates can discriminate between these positions. The 0.354-day residual remains unclassified.

## Replay

Use the FITS and calibration caches from the earlier studies. The [fit record](fits.json) contains the per-clock event counts, common-phase fits, bootstrap intervals and omitted-sector estimates in sector order.

~~~sh
python -m science.multiplanet.toi2096_prf_joint
shasum -a 256 -c reports/phase6/toi2096-prf-joint/replay.sha256
~~~
