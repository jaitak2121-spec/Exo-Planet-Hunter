# ExoHunter ML

Standalone CPU classifier for vetting a supplied transit signal using public TESS photometry. The code runs independently of the earlier ExoHunter transit search and does not use its detection scores, artifacts or source modules. The experiment was developed on 5 December 2026 for Cosmothon preparation, beginning from prior research commit `af939e3c19aa56826b3a0d34dee15773dad16308`. The prior work is credited separately. Event eligibility and AI assistance rules require organizer clarification.

Start with [the frozen protocol](PROTOCOL.md), [leakage audit](DATA_LEAKAGE_AUDIT.md), [held-out report](ML_EVALUATION.md), and [interactive case explorer](results/demo.html). The explorer is an offline view of actual FITS-to-checkpoint predictions. Use a browser to inspect both cases, or run the CLI to score a compatible FITS file.

## Reproduce the experiment

In the directory containing `cosmothon_ml/`, use Python 3.13.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r cosmothon_ml/requirements.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m cosmothon_ml.acquire download
python -m cosmothon_ml.features
python -m cosmothon_ml.train train
python -m cosmothon_ml.train evaluate
python -m cosmothon_ml.demo
MPLBACKEND=Agg python -m cosmothon_ml.figures
python -m cosmothon_ml.demo --toi 2604.01
```

Use a fresh copy when refitting. The feature step checks downloaded FITS digests against the receipts on disk. Compare downloaded receipts to the archived originals before treating a replay as the frozen experiment. Archive providers can reprocess products. Keep the original committed manifest and receipts for comparison. `acquire freeze` re-queries live catalogues and can produce a different cohort, so leave it out of a replay. Results can also be regenerated from the saved feature table and frozen model artifacts using only the `evaluate` stage. Use only trusted local Joblib checkpoint files.

For another public 120-second SPOC light curve, provide `--fits PATH --tic TIC --sector SECTOR --period DAYS --epoch BTJD --hours DURATION` to the demo module. Use a transit center in BTJD (BJD TDB minus 2,457,000). The inference stage checks the FITS identity, time basis and cadence. It reports missing feature values, scores, a review decision, signed score changes from single-feature median replacements and a follow-up checklist. Score changes are model behavior, with correlated features sharing evidence. The offline dashboard displays two measured examples. The CLI runs new inference.

## Dataset choice and scope

We matched NASA Exoplanet Archive TOI dispositions to the transiting confirmed-planet table and used public two-minute SPOC PDCSAP time series from MAST. The balanced acquisition quotas permit a small CPU comparison with confirmed planets, astrophysical false positives and false alarms shown separately. MAST and NASA are credited for the data products. [TOI schema and flags](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html) · [NASA Planetary Systems table](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) · [MAST TESS archive](https://archive.stsci.edu/missions-and-data/tess)

ExoMiner++ already vets TESS signals using richer mission products and deep models. Kepler DR25 provides an established cross-mission source of vetted signals, but has different instrument and sample properties. This experiment used neither for training or external evaluation. A direct ranking comparison with ExoMiner would need the same products, label mapping and independently specified holdout. [NASA ExoMiner](https://github.com/nasa/ExoMiner) · [Kepler DR25 catalogue](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_Data_KOI.html) · [Shallue & Vanderburg 2018](https://arxiv.org/abs/1712.05044)
