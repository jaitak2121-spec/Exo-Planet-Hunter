# Statistical audit of the six held-out hosts

| TIC | Near trials | Nearest depth retained | Reflected depth retained | Paired gain | Gain excluding host |
| --- | ---: | ---: | ---: | ---: | ---: |
| 53933768 | 13 | 71.1% | 100.7% | +29.6% | +41.3% |
| 101101390 | 13 | 81.9% | 100.2% | +18.4% | +43.4% |
| 197788558 | 12 | 83.3% | 99.6% | +16.4% | +43.4% |
| 266783926 | 12 | 9.5% | 100.3% | +90.7% | +30.3% |
| 300658296 | 14 | 49.3% | 100.1% | +50.8% | +37.0% |
| 441795983 | 16 | 66.1% | 99.3% | +33.2% | +40.9% |

The trial-weighted paired gain was +39.4% of injected depth (95% whole-host bootstrap +23.1% to +60.8%). The equally weighted host gain was +39.8%. 6/6 hosts had a positive estimate. Leaving one host out gave +30.3% to +43.4%. Six clusters limit the precision and representativeness of these intervals.

The Phase 3 summary resamples complete hosts and weights their contributions by trial counts. The paired calculation above uses event records directly and shares each sampled host across both methods. Injections on the same star reuse the same flux and often the same boundaries. Event counts cannot be interpreted as independent stars.

The archived manifest, configuration and protocol hashes match the recorded freeze. The recorded freeze precedes the blind and held-out runs. Placement arms, seed, periods, depths and recovery criteria appear in the frozen documents. The exact epochs were generated deterministically from the observed timestamps. Filesystem records and self-recorded timestamps support internal chronology only; the public Git commit followed the experiment.

The five-cadence split prevents filtering across long missing stretches. The separate 0.10-day threshold selects major gaps for evaluation. Neither cutoff was optimized here. Barycentric variations near an exact five-cadence separation can change segment assignment. Timing windows in the truncated filter and cadence windows in the padded filters are slightly different on irregular sampling. Near-gap placement deliberately enriches edge events; these results describe the stress test.

For each native uninjected light curve the CSV supplies median and fifth-percentile flux residuals within and beyond two hours of major gaps. These are descriptive negative controls: the native flux can contain real variability, and gap-adjacent cadences can have spacecraft systematics. A difference between tails cannot establish an artificial transit. Short segments use a unity trend in all methods. The Phase 3 controls and this check leave residual uncertainty about reflection-induced features.

[Full per-star measurements](per-star.csv)
