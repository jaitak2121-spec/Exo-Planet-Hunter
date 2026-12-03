# TOI-1130 b timing audit

**Transit timing variations matter in all four sectors. A cycle-count alias and the choice of linear reference also mattered.** Sector 27 had already passed the original b recovery rule. In sector 67 the frozen BLS winner tracked the published b events closely despite failing the test against the older linear clock. In sectors 94 and 104 a dynamical forecast published in 2024 successfully predicted dimming that the frozen joint clock missed.

Borsato et al. fitted TESS sectors 27 and 67 together with other observations. Their table E1 supplies measured centers and defines a mean linear period of 4.07867 days with reference BTJD 2392.81470. Their table E6 forecasts individual transits for 2024–2028, including the two later sectors. We compared these clocks on identical two-minute SPOC photometry after applying the original c mask. Earlier sector timings share observations with the paper; later-sector predictions preceded data collection. [Borsato et al. (2024)](https://doi.org/10.1051/0004-6361/202450974) · [Earlier dynamical analysis by Korth et al. (2023)](https://doi.org/10.1051/0004-6361/202244617)

| Sector | Event-time source | Median offset from paper's mean linear clock | Median offset from frozen joint BLS | Depth at event times (measurable events) | Contrast |
|---|---|---:|---:|---:|---:|
| 27 | Published measurements | −83 min | −10 min | 2,401 ppm (4) | 15.7 |
| 67 | Published measurements | −110 min | −12 min | 2,410 ppm (5) | 21.7 |
| 94 | Published forecast | +101 min | −1,684 min | 2,316 ppm (4) | 19.5 |
| 104 | Published forecast | +77 min | +33 min | 2,354 ppm (6) | 10.2 |

Offsets are event time minus nearest predicted transit, over the published events in each sector. Positive values mean the event occurred or was forecast later. Counts for flux measurements require usable in-window samples and both local sidebands, and can therefore be smaller than the number of scheduled centers. The publication's measured centers and tabulated prediction uncertainties are retained per event. [Timing offsets](timings.csv)

![Timing variations and common-cycle depth comparison](comparison.png)

## Which failure does each effect explain?

**Sectors 27 and 67.** In sector 27 the published event times agree with the original catalogue clock to a median +8 minutes. In sector 67 the corresponding offset grows to +608 minutes, while the single-sector BLS centers differ from the published events by a median of only three minutes (event minus BLS = −3 min). Thus the earlier sector 67 epoch rejection missed a signal occurring at b's independently published measurement times. Relative to Borsato's mean linear clock, b was about 110 minutes early there. Most of the ten-hour catalogue discrepancy comes from the different extrapolated linear reference. The 659-minute joint epoch-test statistic from the previous study was evaluated at a single reference epoch in the combined data; it is distinct from the per-sector timing offsets above.

**Across the training gap.** Between published b epochs −87 and +180 there are 267 orbital intervals. The nearest frozen joint BLS centers are cycles 0 and 268. A 4.063360-day clock can overlap the signal in both training sectors while inserting one extra orbit between them. This reconciles the previous 4/8 overlap against catalogue windows with good alignment to published event times in both training sectors.

**Later sectors.** In sector 94 the event-specific prediction was about 28 hours earlier than the nearest joint BLS window, far larger than the approximately 101-minute nonlinear timing offset relative to Borsato's mean clock. The extrapolated BLS alias accounts for much of that miss. In sector 104 the joint offset swept from −29 to +95 minutes over seven scheduled events. Some dips then lay partly or entirely outside the frozen 1.725-hour box. The forecasts passed in both sectors without optimizing times on later photometry. The mean linear clock alone failed the threshold in both, including when every model was restricted to the same covered cycles. The frozen original joint screen still has contrasts −2.11 and 0.80.

**Local cross-check.** A separate fixed-shape timing fit around each published center yielded usable offsets for four events in sector 27, four in 67, four in 94 and five in 104. All nine accepted later centers were within six minutes of the 2024 forecast. This constrained fit searches only ±45 minutes, favors strong covered events, and supplies a descriptive offset rather than a calibrated timing uncertainty. Its centers were never used for the primary fixed-time depth test. The comparison supports b's event sequence and timing model in known photometry; it leaves the original blind-recovery outcomes intact.

## Reproduction

With the original fresh-cohort FITS cache, run the two modules below and verify the new and original digests.

```sh
.venv/bin/python -m science.multiplanet.toi1130_ttv
.venv/bin/python -m science.multiplanet.toi1130_ttv_figure
shasum -a 256 -c reports/phase6/toi1130-ttv/replay.sha256
shasum -a 256 -c reports/phase6/toi1130/replay.sha256
```

Two offline runs matched the numerical outputs byte for byte. The offline suite passed 23 tests with one live archive test deselected. [Fixed protocol](../../../experiments/phase6/toi1130-ttv/PROTOCOL.md) · [Source tables and checksums](../../../experiments/phase6/toi1130-ttv/sources.json) · [All depths, fit flags and common-cycle results](results.json) · [Frozen search](../toi1130/README.md)
