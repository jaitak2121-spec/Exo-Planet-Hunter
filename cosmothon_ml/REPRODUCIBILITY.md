# Verification record · 5 December 2026 IST

- Replayed the 143 cached public FITS products in an isolated temporary directory. Reproduced the feature CSV byte for byte, with 142 unique TICs and 142 distinct accepted input digests. The catalogue snapshot, feature table and checkpoint hashes are recorded.
- Refit with the pinned environment and one thread for BLAS and OpenMP. All six checkpoint SHA-256 hashes, feature columns, model selection and thresholds matched the frozen experiment. Fit duration is intentionally excluded from equality checks.
- Regenerated held-out prediction CSV and evaluation JSON byte for byte. Measured stage wall times on the same local machine were 2.33 s for FITS-to-features, 2.13 s for training and 24.25 s for evaluation including bootstrap. These include interpreter overhead and exclude download.
- Replayed actual FITS-to-checkpoint inference for both demo cases. The exporter checks agreement with the saved held-out score to 1e-12. Opened the dashboard, changed the case selector, and verified the displayed score, label, rule decision and missing information. Browser captures are in `results/screenshots/`.
- Prior ExoHunter suite executed locally with 30 passed and 1 deselected. Previous experiments and caches were preserved. Baseline `main` is pinned to `af939e3c19aa56826b3a0d34dee15773dad16308`.
- Original evidence archive SHA-256 was `73151f7b6d17f55356a00cdd1a79a334a7a0ca237b918737ff04a7e94719c99b`. The v2 package carries an exact copy under `prior-work/`.
