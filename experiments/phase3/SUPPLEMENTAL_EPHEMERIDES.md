# Supplemental ephemeris analysis

The frozen default-row analysis is archived unchanged. The default NASA rows revealed that some conjunction epochs use HJD-UTC, an unspecified BJD timescale or no epoch. This follow-up was specified after that metadata check. It is a sensitivity analysis of reference choice.

Keep default rows with a finite period and epoch explicitly marked BJD-TDB. For remaining targets select the most recent publication month among same-TIC NASA Planetary Systems rows with both valid period and epoch explicitly in BJD-TDB. Break ties by archive update date, then by reference label and ephemeris values in descending lexical order. Use the alternative row as a complete ephemeris, including its period. Retain unavailable epochs when no row qualifies. Apply the original blind results and recovery thresholds unchanged. Store the supplemental results and source snapshot beside the primary results.
