# Phase 3 experimental protocol

The experiment estimates one-sector TESS detection performance on a fixed, purposive set and measures how preprocessing changes injected signals close to observation gaps. These are preliminary benchmark results. Rates describe this sample and design.

## Sample and blinding

- Freeze each TIC, product name, sector, role and reason in the target manifest. The confirmed sample intentionally spans bright and faint hosts, prominent gas giants, shallow small planets and longer periods that can exceed one-sector coverage. Choose the first 120-second SPOC product among the inventoried sectors. Retain acquisition failures and scientific misses in the denominator. WASP-18 belongs to Phase 2 development and does not enter the Phase 3 counts.
- Keep development and held-out survey field stars disjoint by TIC. Select field products from the specified sector inventories by seeded file-name hash and disallow all benchmark TICs and previously selected hosts. Their planet status is unverified. The public false-positive cases have separately documented dispositions. No observed detection information enters product selection.
- Run each method and persist its candidate, quality/coverage and timings for every target before acquiring the numerical NASA reference ephemerides. Archive the queries, CSV responses and hashes. Missing rows, non-BJD-TDB epochs and coverage limitations receive explicit outcomes. A catalogue period beyond the blind search limits is an out-of-scope failure for the all-target rate and is reported separately.
- One highest-likelihood BLS peak per light curve is tested. Direct period agreement means relative error ≤0.5%. Ratios of 1/3, 1/2, 2 and 3 within the same tolerance are labeled harmonics and never counted as recoveries. For confirmed planets with a BJD-TDB epoch, propagate the reference to the epoch nearest the observation midpoint and compute the wrapped fitted offset there. Tolerance is half the catalogue transit duration, with the fitted duration as fallback for a missing catalogue duration. A match also requires ≥3 expected transit windows with at least five retained cadences and ≥3 windows with five cadences inside both the expected and the fitted window.

## Detrending methods

All methods operate on the same quality-zero, finite SPOC PDCSAP flux and positive errors. Gap segmentation starts at >5 nominal cadences. The window is 0.75 days. Segments shorter than this window are left at the global normalization level for all methods, including the two reproductions of Phase 2 behavior.

| Method | Trend estimator |
| --- | --- |
| Nearest | Original running median using cadence index with repeated endpoint values. |
| Reflect | Same cadence-index median with reflected endpoints. |
| Truncated | Exact sliding median over observed timestamps within each segment, including one-sided truncated windows at edges. |
| Biweight | Tukey biweight location within the same timestamp windows on 30-minute anchors, linearly interpolated within each segment. Center starts at median; scale is MAD; tuning is 5; run two updates. No observations are created by trend interpolation. |

All four share the locked Astropy BLS grid from `configs/phase3.toml` (0.35–10 days subject to the baseline, 0.75–6 hours). Record formal depth SNR, and for threshold comparisons also compute depth over the larger of its formal error and 1.4826 times the MAD of contiguous out-of-transit block means divided by the square root of the observed transit count. Blocks are one fitted duration long, retain at least half their expected cadences, and lie inside segments. With fewer than ten qualifying blocks use the formal error and flag the fallback. This is a heuristic ranking score, with primary threshold 7 and sensitivity sweep at 5/7/10/15/20. It has no calibrated false-alarm probability.

## Injections

Add exposure-averaged flux decrements to delivered PDCSAP before any ExoHunter filtering, using the quality-zero flux median as the reference continuum. This preserves the original additive variability, quality, uncertainties and timestamp pattern. A circular orbit with geometric overlap of uniformly bright stellar and opaque planetary discs supplies ingress and egress. Set the radius ratio from the specified geometric depth, derive scaled semimajor axis from period and stellar density, and derive inclination from impact parameter. Sample each 120-second integration at five sub-cadences. The model ignores limb darkening and uses fixed template densities independently of host characterization.

- Smoke: two development backgrounds, two depths, two periods, paired edge/interior placement, totaling 16 injections. Held-out: six backgrounds, four depths, three periods, paired placement, totaling 144 injections. The same injected time series goes through all four methods.
- For each host, depth and period, use the same seeded template density and impact parameter for both placements. For the edge placement, anchor one transit center a quarter duration inside an observable segment at a randomly selected edge of an internal gap >0.10 d. For the interior placement, draw an observed anchor at least 0.25 d from those edges and the sector endpoints. Periodicity can bring other events near gaps in either arm. Record event-level and nearest-qualifying-event distances and use the actual measured distance for sensitivity curves. Retain coverage failures.
- Direct recovery requires ≥3 expected and ≥3 matching observed windows with ≥5 cadences, period within 0.5%, wrapped epoch error within half the injected first-to-fourth-contact duration, and score ≥7. Use the control search and the injection truth only after fitting the injected light curve. Record whether the uninjected peak already independently matches the injection under these rules.
- Separately estimate depth preservation by regressing paired processed flux differences (control minus injected) on the injected relative decrement, with an intercept, within each observed transit window plus local out-of-transit data. Use a window within two full transit durations of the event center, and guard overlapping periods by also requiring the nearest truth cycle. Require ≥5 in-transit and ≥5 out-of-transit points. An attenuation factor of 1 means the local pipeline difference preserved the modeled depth. This measurement includes missed blind detections.

## Controls and inference

Search all uninjected backgrounds. Report threshold crossings and explicitly distinguish published false-positive cases from unlabelled control peaks. Use archived TOI periods to describe whether the peak is consistent with a published signal when available; a peak elsewhere is unadjudicated. Report thresholds for both groups separately.

Group injection uncertainty by host. Use a 95% bootstrap interval from 3,000 resamples of whole host clusters with seed 37139, and retain numerators, denominators and host counts. Empty bins or bins with fewer than two contributing hosts have no interval. Zero-width intervals at all-zero/all-one recovery reflect limited empirical support. Use Wilson intervals for descriptive benchmark and control counts. Paired differences compare methods on the same host and trials. Record method runtime as worker-local elapsed time with a single BLAS thread and up to three local workers. Scale only if the smoke test preserves exact sample pairing, strong injections are detected, and all output statistics are valid.
