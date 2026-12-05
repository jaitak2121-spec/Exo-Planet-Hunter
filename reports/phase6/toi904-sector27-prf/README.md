# Does a calibrated pixel response identify the TOI-904 dip?

**The weak 2.543-day sector 27 dip remains unlocalized.** Its on-clock difference image fits a dimming at TOI-904 better than at the faint Gaia neighbour, but the improvement is small relative to shifted-phase controls. The same test favors TOI-904 for the stronger, known TOI-904 b transit.

We held period, epoch, width, cadence selection and the known-planet mask fixed. The seven frozen difference-image windows reproduce the earlier image exactly. The two tested positions are the proper-motion-corrected Gaia DR3 sources 4620844400530949376 (TOI-904) and 4620844400530954624, separated by 1.25 TESS pixels. Four archived camera 3, CCD 3 calibration files bracket the cutout center at detector column 924, row 566. We interpolated the detector response, predicted its pixel pattern at each source, and fit each model independently with a nonnegative dimming amplitude and a uniform image background. See the [frozen protocol](../../../experiments/phase6/toi904-sector27-prf/PROTOCOL.md) and [calibration receipts](../../../experiments/phase6/toi904-sector27-prf/calibrations.json). [MAST PRF documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview)

| Measurement | Weak residual | Known TOI-904 b control |
|---|---:|---:|
| Covered windows | 7 | 2 |
| Fitted TOI-904 dimming, e⁻/s | 1.137 | 7.237 |
| Fitted Gaia neighbour dimming, e⁻/s | 0.000 | 0.952 |
| Improvement over flat background, target / neighbour | 0.409 / 0.000 | 17.924 / 1.074 |
| Rank of the better fit, across valid phases | 20/64 | 1/52 |
| Rank of the absolute difference between fits | 18/64 | 1/52 |
| 95% event-resampling interval for target minus neighbour | −1.982 to +6.395 | +14.362 to +19.536 |

The weak target template ranked 14th of 64 phases even when considered alone. The neighbour amplitude landed on the nonnegative fit boundary. A zero at that boundary does not exclude the neighbour. The target had the higher score in 66.0% of the 500 event resamples, with 24.2% ties and 9.8% favouring the neighbour. The interval includes zero, and neither control rank reached the required top 5%. The primary result is inconclusive.

The figure compares the reduction in weighted image residuals from each source model. Larger is better within a panel. Off-phase variance weights and descriptive ranks help compare with actual residual structure. They do not remove correlations between nearby phases or pixels. The known-b control uses its own clock and mask, which leaves only two on-clock windows and 52 valid phases. Its success checks that this procedure can recognize the stronger on-target pattern. It gives no source-discrimination rate at the weak signal's amplitude. Other sources, imperfect PRFs, detector jitter and unresolved blends remain possible. The earlier sector 38 non-recovery is unchanged.

![Fitted PRF scores at the frozen and shifted phases](phase-controls.png)

## Reproduce

The [numeric record](results.json) includes templates, phase-by-phase amplitude and background fits, ranks, and the event-resampling summary. The test ran offline after the calibration download. A second fit reproduced the results byte for byte. The prior provenance and result checksums were verified, and the repository test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_prf download
python -m science.multiplanet.toi904_prf fit
MPLBACKEND=Agg python -m science.multiplanet.toi904_prf_figure
shasum -a 256 -c reports/phase6/toi904-sector27-prf/replay.sha256
~~~
