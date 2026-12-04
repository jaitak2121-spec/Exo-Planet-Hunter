# Does the masked TOI-2096 residual add up in both flux products?

At the modulated clock the primary stacks agreed to within 3 ppm: SAP gave 341 ppm of dimming and PDCSAP gave 338 ppm. Both ranked third among the 64 common phases, and both remained positive upon omitting any single sector. Neither reached the predeclared cross-product evidence threshold. The weak 0.354-day signal remains unclassified.

| Mask timing | Clock | SAP depth (ppm) | SAP adjusted p | PDCSAP depth (ppm) | PDCSAP adjusted p |
|---|---|---:|---:|---:|---:|
| After detrending (primary) | Linear | 182 | 0.3512 | 239 | 0.2141 |
| After detrending (primary) | Modulated | 341 | 0.0639 | 338 | 0.0659 |
| Before detrending | Linear | 133 | 0.4727 | 118 | 0.5152 |
| Before detrending | Modulated | 308 | 0.0948 | 253 | 0.1801 |

Each linear stack used 305 measurable windows; each modulated stack used 307. The primary modulated 95% sector-bootstrap intervals were −19 to +701 ppm for SAP and −18 to +722 ppm for PDCSAP. Omitting sector 60 reduced the modulated depths to 200 and 153 ppm. Of the 9,999 paired phase randomizations, 638 produced at least one depth as large as the measured SAP stack and 658 as large as the measured PDCSAP stack. The adjusted p-values include the prescribed plus-one correction.

In the earlier unmasked PDCSAP stack, the modulated depth was 256 ppm and the two-clock adjusted p was 0.1224. After detrending and masking, PDCSAP reached 338 ppm with a comparable two-clock p of 0.0532. SAP alone passed the two-clock comparison (0.0349). Accounting for both products as predeclared changed the SAP p to 0.0639. Masking before detrending reduced the modulated depths and weakened their phase specificity. The photometry supports a positive average at the saved phase; five sectors and these controls supply insufficient evidence for a coherent planetary transit.

## Measurement and phase controls

We used sectors 40, 41, 47, 53 and 60. Both products use the same timestamps within each comparison. The published b and c transit windows include half the transit duration plus twice the propagated ephemeris uncertainty. Their union was removed from the signal windows and sidebands even in the shifted controls. Possible timing departures from the published linear ephemerides can affect this exclusion. Each sector median is computed from its measurable forecast windows, then all five sectors receive equal weight. Positive depth means dimming.

The primary measurement estimates the trend first and then removes known transits. The sensitivity measurement removes the same timestamps before estimating the trend, which changes the segments available to the filter. We scored all 64 common offsets for each product, clock and mask order. For each of 9,999 randomizations we used an independent phase for each sector, sharing its index across both clocks and products. The four-way adjusted p compares the measured depth with the largest of the four randomized stacks for that same mask order. The decision rule requires positive dimming and adjusted p ≤0.05 in both products at the same clock. The two-clock column in the results allows comparison with the earlier PDCSAP-only analysis. No clock or phase was refitted. [Protocol](../../../experiments/phase6/toi2096-masked-stack/PROTOCOL.md) · [Earlier unmasked stack](../toi2096-stack/README.md)

The phase rank counts the frozen phase among 64 common phases, with rank 1 indicating the greatest dimming. Adjacent offsets overlap. The bootstrap intervals resample sectors and are descriptive with only five sectors. Both products come from the same exposures. The two mask orders are sensitivity comparisons on those exposures.

## Data and replay

The [stack table](stacks.csv) gives results for both clocks, window counts, intervals, ranks and p-values for each product and mask order. The [phase table](sector-phases.csv) records every sector median and window count. The [summary](summary.json) includes sector omission estimates, control curves, cadence exclusions and FITS digests.

From the repository root using the original cached two-minute TESS products:

~~~sh
python -m science.multiplanet.toi2096_masked_stack
shasum -a 256 -c reports/phase6/toi2096-masked-stack/replay.sha256
python -m pytest -q
~~~

Offline replay reproduced all three numeric result files byte for byte. The five original unmasked PDCSAP event series for each clock matched exactly. Both previous masked-sector audits matched in full. All six checksums for the prior repeat, stack and flux results verified, and the repository suite recorded 29 passed and one deselected.
