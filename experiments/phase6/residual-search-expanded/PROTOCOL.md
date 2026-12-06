# Brightness-ranked expansion of the residual transit search

The initial named pool produced zero eligible fresh hosts and no flux was searched. Retain the original search and validation criteria, including the four-host cap. Replace the named pool with the first 80 unique hosts ranked by increasing default NASA Exoplanet Archive TESS magnitude after excluding the initial named pool, all prior Phase 6 target manifests and FITS TICs present elsewhere in the project. Break ties by hostname then TIC. The attached NASA Archive query result requires at least two confirmed transiting planets on default rows with TIC and TESS magnitude. Record the full snapshot. Query full published references for the ranked roster to apply the original BJD-TDB clock requirement. Screen only metadata before fixing the training and reserved sectors. If fewer than four hosts qualify, run those available. This is a brightness-selected pilot in multi-planet systems, with no inference to the wider TESS sample.

Catalogue snapshot query

```sql
SELECT hostname,tic_id,MIN(sy_tmag) AS tmag,COUNT(*) AS transiting
FROM ps WHERE default_flag=1 AND tran_flag=1 AND tic_id IS NOT NULL AND sy_tmag IS NOT NULL
GROUP BY hostname,tic_id HAVING COUNT(*)>=2 ORDER BY MIN(sy_tmag),hostname,tic_id
```
