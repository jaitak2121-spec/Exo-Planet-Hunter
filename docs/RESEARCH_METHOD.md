# Research method

## Question and scope

Can an affordable AI-assisted search recover more weak planetary transit signals at a fixed false-positive rate? The initial experiment verifies that the classical pipeline can recover a prominent, known signal from a single public TESS sector.

WASP-18 was selected for a strong transit and verified two-minute SPOC coverage. The target identity was known and the search was blind to its ephemeris. The selection is designed to test the pipeline and provides a favorable example.

## Procedure

1. Download the exact Sector 2 light curve, validate mission, TIC, sector, time convention and cadence, and preserve the FITS with its SHA-256 digest.
2. Plot the SAP and PDCSAP photometry as delivered. SAP is simple aperture photometry. PDCSAP has received SPOC systematics correction.
3. For the search, retain quality-zero PDCSAP cadences with finite times, finite fluxes and positive finite uncertainties. Divide flux and uncertainty by the sector median flux. Split the series at separations greater than five nominal cadences. Divide by the running median on segments of at least 541 cadences. Use a unity trend on shorter segments. The filter reflects the segment at each boundary. The archived pilot used nearest-value padding, which repeated endpoint flux and weakened some near-gap transits. Gaps keep their original timestamps and the preprocessing performs no flux clipping.
4. Fit an inverse-variance weighted box model. BLS scans for a periodic pattern of lower flux over a short window. Here the configured period range is 0.35–8 days, subject to the baseline limit, and the test durations are 0.75–3.25 hours. The main peak maximizes BLS log-likelihood improvement. A transit window needs five retained cadences to count toward event coverage.
5. Persist the BLS result before querying the NASA default confirmed-planet row. Compare the period within 0.5% and after checking that the catalogue uses BJD-TDB, subtract 2,457,000 to express the epoch in BTJD. Propagate the epoch by the nearest integer number of catalogue cycles. Require agreement within half the fitted duration and at least three observed transit windows. The recovery criterion requires a direct period match. Candidate periods at harmonics are available for visual inspection in the periodogram.
6. Preserve catalogue schema, row, hashes, plots, retained-cadence arrays, exact settings, code dependency lock and runtime.

The baseline time window supports several cycles across the scan range. The duration grid, detrending and cadence requirements are engineering choices for the smoke test. They should be frozen and tested for transit preservation before a sensitivity study.

## Learning resources

- [NASA's TESS light-curve tutorial](https://heasarc.gsfc.nasa.gov/docs/tess/HowToFindAnExoplanet-UserVersion.html) explains the origin and treatment of the photometry.
- [Lightkurve's transit walkthrough](https://lightkurve.github.io/lightkurve/tutorials/3-science-examples/exoplanets-identifying-transiting-planet-signals.html) shows periodograms and phase folding.
- [Astropy's Box Least Squares guide](https://docs.astropy.org/en/stable/timeseries/bls.html) explains the fitted model and objective.

## Phase 3 benchmark extension

The [frozen Phase 3 protocol](../experiments/phase3/PROTOCOL.md) defines the target sample, the four detrending variants, the shared blind BLS grid and event-level match criteria. Results apply to one pinned TESS sector per target. The detector emits a best candidate even for noise or contamination. A separate score and cadence check determine whether the peak crosses the study's screening threshold.

The injection model uses circular-orbit geometry and overlap of two discs. Short exposure averaging avoids introducing step changes tied to the observational grid. The injected and native flux share the same timestamps, uncertainties, and quality flags. Reusing each injected time series across the four methods isolates the impact of detrending on the search. Paired depth regression isolates a different effect, the amount of known signal that survives preprocessing. The whole-host bootstrap respects shared observations across repeat injections.

The comparison stage requires saved blind results before obtaining numerical truth. For HJD-UTC or unspecified BJD in default rows, the default comparison leaves epochs unresolved. The [supplemental timing analysis](../experiments/phase3/SUPPLEMENTAL_EPHEMERIDES.md) uses complete alternative NASA rows with explicit BJD-TDB where needed and retains the default results. False-positive controls have published TOI dispositions. Other field stars have unverified astrophysical status.

## Independent observation checks

The Phase 4 follow-up uses the saved blind period and epoch to predict transits in a later sector. Local sidebands estimate the brightness the star would have had during each event. The pixel check applies the same idea to individual stamp pixels to locate the strongest dimming. The [frozen protocol](../experiments/phase4/FOLLOWUP.md) specifies event coverage and repeat support. The [results and limitations](../reports/phase4/followup/README.md) document how timing drift, crowding and pixel resolution affect interpretation.
