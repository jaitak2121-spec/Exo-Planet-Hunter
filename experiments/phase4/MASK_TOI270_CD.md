# TOI-270 b residual search after masking c and d

Sector 3 is the original benchmark observation. Evaluate sector 4 separately and sectors 3+4 jointly as secondary comparisons. Use the same checksum-verified products, reflected sector-wise detrending, cadence weights, gap handling, full-grid BLS and highest-power selection as the c-only experiment.

Compare c alone with the union of the c and d masks. For each companion remove cadences within ±2 hours of the discovery ephemeris, after detrending. Use (period days, epoch BTJD) c (5.660172, 1463.08481) and d (11.38014, 1469.33834) from the [archived discovery ephemerides](DRIFT.md). Fix d's window to the same width as c's before viewing results. No timing refits or adjustments to windows. Count overlapping masks once. Split noise-estimation segments at all removed intervals.

Replay and verify the c-only controls against their archived peaks. Save all six winning peaks before reading b's evaluation reference. Use the original Phase 3 period, epoch, score and event-overlap criteria, including the duration fallback. Report failed criteria as well as recoveries. Follow-up uses previously examined data and known companion ephemerides. It does not revise the original blind benchmark.
