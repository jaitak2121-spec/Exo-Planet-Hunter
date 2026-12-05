# Can the TOI-904 pixel fit distinguish the two stars at measured depth?

**Rarely at the weak signal's measured PRF amplitude.** At equal injected losses of 1.137 e⁻/s, the frozen procedure supported the correct origin in **0/63 TOI-904 trials** and **2/63 Gaia-neighbour trials**. The fits frequently produced a higher score for one star, but seldom had enough evidence to support that preference.

We subtracted the calibrated source's pixel response directly from the original TESS cadence samples inside each usable transit window, before differencing or stacking. Masks, timestamps, noise and sidebands were held fixed. We tested the same 63 displaced schedules at both source positions, with six to nine usable events and 132–207 injected cadences per schedule. The true frozen phase was tested separately as an overlay on its existing dip. Each trial used the other 63 uninjected phases to set pixel weights and compare fit strength and source preference. Support requires that both statistics rank in the top 5% and that the event-resampling interval excludes zero. [Frozen protocol](../../../experiments/phase6/toi904-sector27-prf-injection/PROTOCOL.md)

| Dose | Injected position | Correct higher score | Wrong higher score | Ties | Correct supported |
|---|---|---:|---:|---:|---:|
| Measured PRF loss (1.137 e⁻/s) | TOI-904 | 35/63 | 16/63 | 12/63 | **0/63** |
| Measured PRF loss (1.137 e⁻/s) | Gaia neighbour | 44/63 | 15/63 | 4/63 | **2/63** |
| Aperture-equivalent loss (2.798 e⁻/s in aperture) | TOI-904 | 54/63 | 9/63 | 0/63 | **1/63** |
| Aperture-equivalent loss (2.798 e⁻/s in aperture) | Gaia neighbour | 62/63 | 1/63 | 0/63 | **24/63** |
| Known-b scale (7.237 e⁻/s) | TOI-904 | 63/63 | 0/63 | 0/63 | **26/63** |
| Known-b scale (7.237 e⁻/s) | Gaia neighbour | 63/63 | 0/63 | 0/63 | **58/63** |

No trial supported the wrong injected source under all criteria. The 63 uninjected schedules yielded zero supported source assignments, although 39 had a non-tied score preference. These schedules reuse one real sector and overlap in phase. The counts are descriptive and give no calibrated false assignment or completeness rate.

The measured PRF dose uses the nonzero fit at TOI-904. It applies the same total cutout loss to each star. The aperture-equivalent dose instead converts 441 ppm using the observed raw aperture continuum and accounts for different aperture throughput (90.2% for the target and 79.0% for the neighbour). It injects 3.101 and 3.544 e⁻/s in the cutout, respectively. This larger, approximate scenario is separate from the measured pixel-fit dose.

At the actual frozen phase, the measured-depth **neighbour injection still gave TOI-904 the higher score**, and neither measured-depth overlay was supported. At the aperture-equivalent dose, both positions won when injected but neither passed the event-resampling criterion. The results show that even the correctly specified PRF can confuse the sources on this background. The stronger benchmark demonstrates the difference between a correct ranking and a supported assignment, even when every raw ranking is correct. Its transit schedule is the residual's 2.543-day schedule, while the known-b observation was a separate positive control on its own clock.

The weak dip remains unlocalized. Injection and fitting used the same nominal calibration, so the experiment does not quantify additional errors from PRF mismatch. The sector 38 non-recovery and earlier pixel fits remain intact.

![Nominal PRF source recovery in sector 27](source-recovery.png)

## Reproduce

The unmodified cadence data reproduced the original frozen image, fit scores, phase ranks and resampling interval. All 384 cadence-level injection image checks agreed with the expected translation of the difference images to numerical tolerance. The [trial CSV](trials.csv) records every outcome, including the frozen-phase overlays. The [summary](summary.json) records aggregate counts and input hashes. The offline replay matched both result files byte for byte. The existing suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_prf_injection
MPLBACKEND=Agg python -m science.multiplanet.toi904_prf_injection_figure
shasum -a 256 -c reports/phase6/toi904-sector27-prf-injection/replay.sha256
~~~
