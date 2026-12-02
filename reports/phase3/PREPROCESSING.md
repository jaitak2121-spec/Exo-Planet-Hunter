# Detrending near TESS observation gaps

## Depth preservation and runtime

The paired depth test compares the control and injected flux after the same detrending procedure, then fits their difference to the exact injected shape. This measures how much of the injected signal survived preprocessing, independently of which BLS peak won. Within each distance category, event-level coefficients are summarized per trial before averaging, so a short-period trial contributes once. Intervals resample whole stars.

| Method | Preserved depth within 2 h of a major gap | Preserved depth farther away | Preprocessing median | Preprocessing + search median |
| --- | ---: | ---: | ---: | ---: |
| Nearest | 60.6% [39.8, 77.2] | 97.0% | 1.31 ms | 0.401 s |
| Reflected | 100.0% [99.6, 100.4] | 98.3% | 1.36 ms | 0.407 s |
| Truncated | 97.2% [95.9, 98.5] | 98.7% | 13.04 ms | 0.420 s |
| Biweight | 97.6% [96.0, 100.2] | 99.5% | 41.99 ms | 0.448 s |

There were 80 eligible near-gap events in 80 trials and 1,918 farther events in 144 trials per method, spanning six stars. Confidence intervals are 95% host-bootstrap intervals. Coefficients slightly over one are possible when trend and normalization respond to the injection.

![Depth preservation near and far from major gaps and runtime distributions](figures/preprocessing-depth-and-runtime.png)

Reflecting the edge mainly improved preservation of transits next to gaps in this setup. Its paired overall recovery advantage over nearest padding was +3.5 percentage points with a 95% host-bootstrap interval of −9.7 to +13.9 points. Biweight had the largest farther-from-gap point estimate, with overlapping intervals. The data therefore support a local depth-preservation finding and leave the overall recovery ranking uncertain. The known-planet report and held-out trial tables include estimated periods, epochs, formal depth SNR, heuristic scores and runtimes for each method. [Event-level depth data](heldout/depth-events.csv) · [Depth and uncertainty summary](depth-preservation.csv) · [Benchmark](BENCHMARK.md)

## False-positive controls

The threshold sweep includes 6 unlabelled uninjected field stars and 6 independent TOIs with published false-positive (4) or false-alarm (2) dispositions. A threshold crossing requires adequate event coverage. An unlabelled peak counts as a crossing with unverified cause. A crossing on a published false-positive case is counted as alignment with that known false positive only if its period agrees with the TOI period. The published groups were sampled for diagnostic stress testing, so their rates do not estimate field prevalence.

With reflected padding, score ≥7 retained 90/144 injected recoveries, crossed threshold on 1/6 unlabelled field stars and 4/6 published cases, including 3 period matches to catalogued false positives. At ≥10 it retained 83/144, crossed on 0/6 unlabelled field stars and 3/6 published cases, including 2 period matches to false positives. At ≥20 it retained 66/144 and still crossed on 2/6 published cases. Threshold increases remove some weak signals and some misleading peaks. One repeating non-planetary dip can have a high score. Zero crossings in a handful of controls leaves substantial uncertainty.

![Trade-off across thresholds, shown separately for recovery, unlabelled controls and published cases](figures/thresholds-and-controls.png)

The score uses the BLS depth and the larger of its model uncertainty and a transit-duration block-scatter estimate. Its numerical threshold is a heuristic and does not carry an assigned false-alarm probability. Pixel-level localization, odd-even and secondary-eclipse checks remain separate vetting tasks. [Threshold results and intervals](thresholds.csv) · [Individual control measurements](catalogue/observations.csv)
