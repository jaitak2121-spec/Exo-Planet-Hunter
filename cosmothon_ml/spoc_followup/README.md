# Fresh-host vetting at SPOC trigger clocks

This external validation runs the pilot checkpoints and conventional vetting rule on unseen TESS hosts. [Protocol](PROTOCOL.md) · [Results](RESULTS.md) · [Machine-readable evaluation](evaluation.json)

From the repository root with the pinned [pilot environment](../requirements.txt):

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest cosmothon_ml.spoc_followup.test_contract
python -m cosmothon_ml.spoc_followup.evaluate evaluate
MPLBACKEND=Agg python -m cosmothon_ml.spoc_followup.figures
```

The command evaluates the archived feature table, checks the test-input lock and verifies each checkpoint hash. To replay feature extraction from public products, use a fresh copy and run `python -m cosmothon_ml.spoc_followup.acquire restore`, then `python -m cosmothon_ml.spoc_followup.evaluate features` before scoring. Restore verifies public files against the frozen receipts. It will fail if a frozen public product has been removed or if the archive bytes changed. The raw XML and FITS are local cache data.

The live inventory/selection steps were `python -m cosmothon_ml.spoc_followup.acquire shortlist`, `...acquire freeze`, and `...acquire download`. Replay from the archived records because these commands re-query live public inventory. All scientific result records are in this folder:

- `inventory.json` records the sector DV delivery list URLs and checksums.
- `linkage-ledger.json` records attempted target-sector XMLs, unlinked or ambiguous entries and retrieval failures.
- `matches.json` records the eligible per-host matches before quotas. `manifest.json` records the frozen cohort, actual TPS proposal, catalogue label/linkage diagnostics, product URLs and source digests.
- `fits-receipts.json`, `excluded.json` and `lock.json` record acquisition, attrition and frozen evaluation inputs.
- `features.csv`, `predictions.csv` and `evaluation.json` contain exact observed features, scores and paired comparisons.

The model never sees TOI labels, catalogue clocks, SPOC DV model fits, coordinates, sectors, or names. It sees only the pilot features computed from the same-sector SPOC light curve folded using the original TPS trigger fields. See Table 36 of the TESS data product manual for the definitions of `orbitalPeriodInDays`, `epochTjd` in TJD (TDB) and `trialTransitPulseDurationInHours`. [TESS data product manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf#page=70) · [MAST bulk deliveries](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html) · [NASA TOI dispositions](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html)
