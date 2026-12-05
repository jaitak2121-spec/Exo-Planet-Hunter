# Pixel-response mismatch changes recovery rates for TOI-2096

Shifting or rescaling the injected pixel response changed which source the fit picked. The Gaia neighbor still had higher correct-pick and supported-recovery rates than TOI-2096 in all 48 matched comparisons across perturbations, depths and clocks.

| Frozen clock | Injected loss (e⁻/s) | Source | Correct picks, nominal → perturbed range | Supported recoveries, nominal → perturbed range |
|---|---:|---|---:|---:|
| Linear | 0.070 | TOI-2096 | 55.7% → 47.7–62.6% | 3.7% → 2.2–5.8% |
| Linear | 0.070 | Gaia neighbor | 67.0% → 54.3–77.3% | 7.0% → 3.5–13.4% |
| Linear | 0.153 | TOI-2096 | 77.3% → 61.9–86.7% | 16.5% → 8.2–29.8% |
| Linear | 0.153 | Gaia neighbor | 90.1% → 72.2–97.5% | 36.2% → 14.6–68.0% |
| Timing variation | 0.070 | TOI-2096 | 49.0% → 41.0–56.9% | 3.5% → 2.2–5.4% |
| Timing variation | 0.070 | Gaia neighbor | 74.0% → 62.8–83.7% | 11.5% → 6.8–19.3% |
| Timing variation | 0.153 | TOI-2096 | 72.8% → 54.6–83.5% | 13.7% → 6.9–26.3% |
| Timing variation | 0.153 | Gaia neighbor | 93.7% → 78.8–98.8% | 41.3% → 20.1–70.5% |

At the timing-variation clock and 0.153 e⁻/s, a 0.25-pixel shift toward the neighbor combined with 20% broadening changed the pick or tie status for 1,869 of 9,999 TOI-2096 injections. Correct picks fell from 72.8% to 54.6%, and supported recovery fell from 13.7% to 6.9%. Across the tested perturbations at that clock and depth, the neighbor still led by at least 12.2 percentage points on correct picks and 13.1 points on supported recovery when both sources received the same perturbation. This is an asymmetry in the fit's recovery sensitivity. The real 0.354-day residual remains unclassified.

## Design and interpretation

The comparison reuses the same five TESS sectors, both frozen clocks, both measured dimming amplitudes, and 9,999 identical phase schedules per case. Twelve scenarios shift or rescale only the injected pixel response. The largest displacement was 0.25 pixel and the largest width change was 20%. Shifts were oriented along or across the target–neighbor axis on the detector in each sector, maintaining the same direction on the sky. Each injected template was renormalized within the stamp so that every scenario used the same total loss. The fit still used the original calibrated response, noise weights and control thresholds. We checked the shifted and broadened templates against explicit injections into the real pixel cadences. The tested offsets and widths are sensitivity scenarios, with no assigned probability or measured calibration uncertainty. [Frozen protocol](../../../experiments/phase6/toi2096-prf-mismatch/PROTOCOL.md) · [MAST calibration documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview)

A correct pick means that the injected position had the better single-source fit. A supported recovery additionally requires adjusted p ≤ 0.05 for both the joint dimming and the chosen source's contribution. The denominator includes all schedules, including ties and unsupported fits. The reported ranges run across the specified perturbations. Trial-level pick changes compare each scenario with the nominal template on the same phase schedule. These outcomes describe sensitivity in this particular archive and cannot identify the source of the actual residual. [Original matched-template study](../toi2096-prf-injection/README.md)

## Replay

Use the previous TESS and calibration FITS caches. The [recovery table](recovery.csv) gives source picks, tied fits, supported recoveries, and paired changes. The [summary](summary.json) records scenario parameters and the digest of the earlier injection result.

~~~sh
python -m science.multiplanet.toi2096_prf_mismatch
shasum -a 256 -c reports/phase6/toi2096-prf-mismatch/replay.sha256
~~~

The nominal measured-depth and uninjected counts matched the saved experiment exactly. Both original injection outputs and both new numeric outputs reproduced byte for byte. The prior joint fit passed its checksum check. The test suite recorded 30 passed and one deselected.
