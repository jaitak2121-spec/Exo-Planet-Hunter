# Multi-planet benchmark and archival search decision

**Removing known companions changed which peaks won, but added no confirmed-target recoveries to the primary held-out BLS comparison.** Four of eight designated targets met the criteria with either arm, and they were the same four hosts. Clustered synthetic trials suggest that masking can help particular systems. The discovery gate remained closed.

![Held-out recovery and paired host injections](benchmark.png)

## Sample and known-planet results

Twelve hosts were fixed before the search. Four had previously informed development. Of the eight new hosts, seven had a selected observation, six had both a product and a usable target clock, and three had both a usable clock and two selected sectors. The main denominator includes all eight, with a 95% Wilson interval of approximately 22–78% for 4/8 under a binomial sampling model. The purposive sample limits population interpretation. Target designation by planet letter does not ensure b is the weakest planet in every system.

| Host | Ordinary BLS | Masked BLS | Later sector at masked peak |
|---|---|---|---|
| HD 108236 | Harmonic | Incorrect period | Below repeat screen |
| TOI-561 | Recovered | Recovered | No selected repeat |
| TOI-776 | Recovered | Recovered | No selected repeat |
| TOI-421 | Reference clock unavailable | Reference clock unavailable | Below repeat screen |
| GJ 9827 | Recovered | Recovered | No selected repeat |
| HD 191939 | Insufficient target coverage | Insufficient target coverage | Above repeat screen |
| TOI-1260 | No selected product | No selected product | No selected repeat |
| TOI-125 | Recovered | Recovered | Above repeat screen |

**Other methods.** Simultaneous fixed-clock box subtraction recovered 4/8. Segment-wise biweight detrending followed by masked BLS recovered 5/8, including HD 108236. Iterative BLS retrieved 4/8 at any of up to three passes, against 4/8 at rank one. The stopping rule can prevent removing a strong signal with only two observed events. Masked TLS gave three geometric matches across the eight hosts. TLS used ten-minute bins, a solar template and its own realized period grid; three observed withheld periods were outside their TLS grids. Its SDE and BLS detection score are on different scales. See the actual grid limits, score or SDE, depths, epochs and runtimes in each blind record. TLS emitted missing-transit and per-transit noise warnings for some light curves. HD 108236 f and HD 191939 d lacked eligible companion clocks. Residual trends, box-shape mismatch and unknown timing variations can all affect the rankings.

**Development check.** In cached TOI-270 sector 3, ordinary BLS selected c. Masked BLS reproduced the previous 3.358442-day b peak, including its depth, epoch and score. Box subtraction and biweight masked BLS also selected 3.358442 days. TLS returned 3.362044 days with SDE 13.50. The ordinary blind peak had only two covered events and iterative masking stopped under its frozen rule. An independent raw-cadence check found no b in-transit cadences lost in either TOI-270 sector using the discovery ephemeris and a 1.387-hour target window. Other systems experienced overlaps: the primary masks removed 71, 99 and 152 target-window cadences for HD 108236, TOI-561 and GJ 9827 respectively. All individual counts and signed timing errors are in the [evaluation table](evaluation.csv).

## Injections, controls and computational cost

Across 11 observed hosts, 44 injections produced 88 paired BLS searches. The independent evaluation subset comprised four trials on each of seven observed hosts (28 injections; four additional planned trials could not run). Ordinary BLS recovered 12/28 and masked BLS recovered 16/28. None of these successes coincided with a matching uninjected winner. HD 108236 and TOI-421 each gained two recoveries; the other five had equal counts. The paired gain was 14.3 percentage points (95% whole-host bootstrap 0–28.6 points, 10,000 draws). The two protocols shared the exact simulated flux for each comparison.

Masking removed some in-transit samples in 10/28 evaluation injections. Median retained synthetic depth, estimated by regressing the paired flux difference on the input template among each arm's surviving samples, was 87.8% in both arms. Complementary evidence comes from the separate [six-host gap experiment](../phase4/AUDIT.md). A cadence loss can reduce statistical power even when the depth measured in surviving samples stays similar.

Four of six labelled false-positive/false-alarm controls crossed the ordinary BLS threshold, including three period matches to their published dispositions. With an empty companion list the primary mask is the identity. These enriched controls do not establish a field false-positive rate. Unmatched crossings and incomplete catalogue comparisons in the benchmark are retained separately in [summary.json](summary.json).

Median first-sector search times on this machine, excluding photometric preparation, were 0.38 s for ordinary BLS, 0.37 s for masked BLS, 0.40 s for box-subtracted BLS, 0.37 s for masked BLS after biweight preprocessing and 3.45 s for masked TLS. Box fitting, mask construction, FITS I/O and preprocessing add overhead beyond these search-only measurements. The separately recorded preprocessing times permit comparison of detrenders. The TLS speed comparison includes ten-minute binning and different grid coverage.

## Repeat sectors and advancement decision

Only TOI-125 among the eight evaluation hosts both recovered the target under the primary mask and met the repeat screen at the frozen discovery ephemeris. Its later observation had six measured events, median depth 701 ppm and event-depth contrast 5.03. A one-grid-step change in period projects to a 45.6-minute timing shift at the later sector. This sensitivity omits epoch error, covariance and physical transit-timing variations. HD 191939 had a repeat crossing but lacked sufficient discovery-sector coverage for target recovery. Some later products are unavailable in the fixed inventories even when other archive products may exist.

The advancement rule required two evaluation hosts satisfying both criteria. We therefore ended at benchmark validation. No new-signal search or discovery claim was made. All later checks used archival sectors, and catalogue-assisted companion removal is retrospective.

[Per-host injections](per-host.csv) · [Trial records](trials.csv) · [Evaluation records](evaluation.json) · [Archive receipts](receipts.json) · [Protocol](../../experiments/phase6/PROTOCOL.md) · [Independent review](AI_REVIEW.md)
