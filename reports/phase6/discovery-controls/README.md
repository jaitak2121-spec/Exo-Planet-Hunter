# Discovery readiness · first published-planet replay

**ExoHunter recovered TOI-237 c in the two search sectors. Its forecast did not pass the repeat test in the reserved sector.** This is a development control for the planned discovery search. TOI-237 c was already discovered by Hidden Gems and validated using ground-based photometry. The search code received the published ephemeris for TOI-237 b for masking and no ephemeris for c. [Hidden Gems paper](https://doi.org/10.1093/mnras/stag710) · [Discovery strategy](../discovery-strategy/README.md)

## What we measured

| Data | Role | Result |
|---|---|---|
| TESS sector 2 | Independent search | Rank-one BLS period 1.745619 days, score 5.16 |
| TESS sector 29 | Independent search | Rank-one BLS period 1.744371 days, score 4.94 |
| Sectors 2 and 29 | Fit the only compatible pair | Frozen forecast period 1.744892107 days, 419 cycles between epoch anchors |
| Sector 69 | Evaluate the frozen clock | 883 ppm median dimming, contrast 0.60, rank 7/64 against common phase shifts, 11 measurable windows |
| Sector 69 | Evaluate the published clock as a diagnostic | 1,433 ppm median dimming, contrast 1.27, 10 measurable windows |

The published c period is **1.744861470 days**. The frozen period is **2.65 seconds longer**, and the predicted centers for the measured sector 69 windows fall **47.2–47.8 minutes late** relative to the published ephemeris. The frozen one-hour window is narrower than twice that error. Correcting the timing alone did not make the reserved contrast exceed 3. This separates initial signal detection from the practical task of predicting and measuring a transit long after the search baseline. Dropping the repeat threshold in response to this result would hide a meaningful limitation.

TOI-4336 A c remains a separate planned development control. The published search used custom apertures, and the initial archive listing for its sector 11 standard product at the target TIC was empty. We did not substitute a different cadence, sector, or aperture in the smoke test. [Original TOI-4336 A data and extraction](https://doi.org/10.1051/0004-6361/202347981)

## How this connects to recognition

The next technical milestone is a joint multi-event clock fit with forecast uncertainty and event-level, gap-aware diagnostics. Validate it on independently held-back known planets and noise or eclipsing-binary controls. Develop on these published examples and freeze the procedure before the fresh-star search. The next scientific milestone is a previously unreported candidate with independent evidence. For such a signal, preserve the time-stamped search output, exact transit schedule and pipeline version, check event-time matches in existing work, and bring a reproducible dossier to qualified observers. Validation, a paper or a documented follow-up contribution provides a basis for scientific credit. No new candidate or external submission came from this control.

## Reproduce

The [protocol and products](../../../experiments/phase6/discovery-controls) were sealed in commit `3986624` before flux search. The [search peaks and forecast](blind.json) were committed in `ebce49a` before revealing the c ephemeris and obtaining the sector 69 FITS. The [published parameters](references.csv) and [frozen evaluation](evaluation.json) are separately archived. The replay uses cached FITS and pinned catalogue rows.

~~~sh
python -m science.multiplanet.discovery_controls blind
python -m science.multiplanet.discovery_controls evaluate
shasum -a 256 -c reports/phase6/discovery-controls/replay.sha256
~~~
