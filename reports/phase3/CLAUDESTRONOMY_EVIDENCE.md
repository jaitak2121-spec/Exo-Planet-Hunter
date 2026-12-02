# Claudestronomy preliminary evidence package

ExoHunter asks whether a low-cost TESS search can recover more weak transits at a controlled rate of misleading peaks. This package documents the conventional baseline. It can be reviewed independently and rerun locally from public MAST data and archived NASA catalogue snapshots.

## Findings supported by the current evidence

- A blind two-minute WASP-18 b smoke test matched the NASA period within 5.46 seconds, with the fit saved before the reference lookup. [Phase 2 data and report](../wasp18-sector02/REPORT.md)
- With explicitly timed supplemental ephemerides, a one-sector, one-peak BLS search recovered 9–10 of 16 designated known planets depending on detrending method. Default-row timing metadata alone permitted full evaluation of only three targets. [Benchmark report](BENCHMARK.md)
- Four methods processed the same 144 held-out synthetic transits in six real TESS field-star light curves. Recovery ranged from 85/144 to 90/144 at the frozen primary threshold. [Injection report](INJECTION_RECOVERY.md)
- Repeating endpoint values attenuated measured transit depth near observation gaps. Reflected padding preserved depth in this controlled sample, while the difference in overall recovery remained uncertain. Published false-positive signals survived thresholding. [Preprocessing and controls report](PREPROCESSING.md)

## Reviewer materials

- [Frozen target manifest](../../experiments/phase3/targets.json), [protocol](../../experiments/phase3/PROTOCOL.md), and [research literature matrix](../../docs/LITERATURE_REVIEW.md)
- [Numeric results summary](summary.json), [held-out trial record](heldout/trials.csv), [near-gap event measurements](heldout/depth-events.csv), [control sweep](thresholds.csv), [recorded validation](VALIDATION.md), and [reproducibility commands](../../QUICKSTART.md)
- [Known-planet figure](figures/known-planet-benchmark.svg), [completeness heatmaps](figures/period-depth-completeness.svg), [preprocessing and runtime](figures/preprocessing-depth-and-runtime.svg), and [false-positive controls](figures/thresholds-and-controls.svg)

## Proposed next evaluation

Expand by distinct stars and verified contaminants so uncertainty is driven by a broader sample of light curves. Match cadence pattern, period and transit duty cycle across edge and interior comparisons. Test candidate vetting on grouped held-out hosts against the fixed conventional baseline, including strong eclipsing-binary and systematic false positives. The metrics should report sensitivity at the same control crossing rate, alongside calibrated uncertainty and compute cost.

The current data support preprocessing and search-baseline claims. AI performance, survey-wide completeness, and occurrence rates remain unmeasured. This is research evidence for consideration, rather than an application submission.
