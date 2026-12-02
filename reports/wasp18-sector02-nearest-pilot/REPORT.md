# WASP-18 b recovery pilot with nearest-value padding

**Outcome.** The strongest blind BLS peak passed the period, epoch and event-coverage criteria for a match to WASP-18 b. This smoke test verifies the workflow on a strong known signal. It provides one observed case for subsequent validation work.

This pilot used nearest-value filter padding. Review of its residuals found that this choice suppressed parts of several transits near observation gaps. See the [reflected-padding run](../wasp18-sector02/REPORT.md) for the revised result.

## Observation and preprocessing

The run used a 2,004,480-byte public TESS SPOC target light curve for TIC 100100827, Camera 2, CCD 2, Sector 2. The 120-second product spans about 27.41 days in August–September 2018. Of 19,737 original rows, 18,299 PDCSAP cadences passed the finite-value, uncertainty, and quality filters. The largest gap between retained timestamps was 1.449 days. The [original photometry](original-light-curve.png) displays SAP and PDCSAP flux independently and includes finite flagged points where available. The [FITS provenance](observation.json) identifies the MAST source, pipeline version, headers, and exact SHA-256 digest.

## Measurements

| Quantity | Measured value |
| --- | ---: |
| Strongest BLS period | 0.9415154097 d |
| NASA Planetary Systems default period | 0.9414522300 d |
| Period difference | +5.46 s |
| Fitted mid-transit | 1354.4568197617 BTJD |
| Reference epoch propagated to the observing window | 1354.4547222201 BTJD |
| Epoch difference | +3.02 min |
| BLS box depth | 0.9652% relative flux |
| BLS box width | 1.725 h |
| Events meeting the five-cadence criterion | 28 of 29 windows overlapping the baseline |
| Trial periods | 21,889 |
| Preprocessing and BLS wall time | 1.03 s |
| CLI wall time including catalogue query and plots | 5.75 s |

The CLI timing starts with an already cached FITS and includes live catalogue retrieval. The [blind fit and cadence counts](blind-search.json) were saved before the live [catalogue comparison](catalogue-comparison.json). The reference row uses BJD-TDB. Its epoch was converted to BTJD and shifted by the nearest integer count of catalogue periods. The local [NASA snapshot](tap-reference.csv) links to [Cortés-Zuleta et al. (2020)](https://doi.org/10.1051/0004-6361/201936279).

![Detrended photometry, BLS spectrum, transit-centered fold and residuals](blind-search.png)

The folded points show the transit's rounded shape and the limits of a box approximation. The BLS width and depth are detection parameters. A physical light-curve model and a correlated-noise analysis would be needed for parameter inference. Peaks around integer multiples or fractions of the strongest period are consistent with harmonics. Event coverage counts cadences in the fitted windows. It does not classify the events independently.

## Verification and limitations

The result used one favorable star, one sector, and one SPOC cadence. It provides no estimate of weak-transit completeness or false-positive rate. The depth signal-to-noise in the JSON uses the formal fit errors and is not a false-alarm probability. No additional signals, injections, machine-learning evaluation, or pixel-level vetting were part of this run.

The offline replay from the cached FITS and archived NASA snapshot produced identical scientific JSON after removing runtime fields. Eight offline tests and one live archive integration test passed. The [quickstart](../../QUICKSTART.md) shows how to repeat the run. The [research method](../../docs/RESEARCH_METHOD.md) explains the settings and the [experiment plan](../../docs/EXPERIMENTS.md) describes the next benchmark.

Data were obtained from the TESS mission, archived at MAST at STScI, and compared using the NASA Exoplanet Archive. See [data attribution guidance](../../docs/DATA_SOURCES.md).
