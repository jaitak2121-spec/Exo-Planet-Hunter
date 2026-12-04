# PRF comparison of TOI-2096 and the sector 60 Gaia neighbor

**Sector 60 favors the Gaia neighbor at the frozen timing-variation clock. Sector 53 gives nearly equal fits, so the source remains unresolved.**

| Sector | Clock | Target minus neighbor fit improvement | 95% event-bootstrap interval | Target / neighbor phase ranks |
|---|---|---:|---:|---:|
| 53 | Linear | −0.66 | −5.80 to +2.91 | 32 / 4 |
| 53 | Timing variation | +0.06 | −2.60 to +4.19 | 13 / 13 |
| 60 | Linear | −0.03 | −7.41 to +1.55 | 32 / 10 |
| 60 | Timing variation | −2.46 | −13.32 to +1.87 | 32 / 3 |
| 53 | Known planet c | +11.10 | +3.76 to +26.92 | 1 / 1 |
| 60 | Known planet c | +9.47 | +3.06 to +23.33 | 1 / 1 |

Fit improvement is the reduction in weighted squared residuals relative to a flat image. Positive differences favor TOI-2096. A phase rank of 1 places the frozen phase first among 32 offsets including itself. If the fitted loss is zero, ties count against its rank. Pixel noise and overlapping phase windows make these scores descriptive.

At the sector 60 timing-variation clock, the neighbor fit puts 0.374 electrons per second of loss in the stamp, while the best nonnegative target loss is zero. Two shifted phases yielded larger neighbor fit improvements. Across all four residual comparisons, the bootstrap intervals span zero. Known planet c favored the target in all 500 event resamples in each sector, although the control covered only four transits in sector 53 and three in sector 60. Thus the method can separate the two positions for a stronger on-target signal.

We used the official MAST camera/CCD pixel response models, interpolated across four nearby detector grid points and sampled at the proper-motion-adjusted Gaia positions. The same difference images, time windows and b+c masks from the frozen analysis were used. The models hold the two sky positions fixed, allow a nonnegative dimming amplitude and fit a constant offset. The comparison uses two specified sources and a diagonal noise weighting. It leaves open other sources, correlated detector structure and weak dimming below the localization precision. [MAST calibration documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview) · [Frozen protocol](../../../experiments/phase6/toi2096-prf/PROTOCOL.md) · [Earlier pixel maps](../toi2096-pixels/README.md)

## Reproduction

Use the [original pixel and light-curve caches](../toi2096-pixels/README.md). The acquisition script downloads the eight calibration FITS files. Their URLs and SHA-256 digests are recorded in the [calibration manifest](../../../experiments/phase6/toi2096-prf/calibrations.json). The analysis verifies all six zero-phase images against the earlier audit before fitting. The [fit record](fits.json) includes both improvements at every phase, amplitudes and bootstrap results.

~~~sh
python -m science.multiplanet.toi2096_prf_sources
python -m science.multiplanet.toi2096_prf
shasum -a 256 -c reports/phase6/toi2096-prf/replay.sha256
~~~
