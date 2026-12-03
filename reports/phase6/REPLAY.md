# Reproduce Phase 6

Use a disposable checkout for replay. Science outputs go into its reports/phase6 directory; runtime metadata will differ. Keep a second copy of the published reports for comparison. The frozen search.json and withheld.json already contain the exact inputs. Regenerating a current NASA catalogue can change catalogue rows. The detector uses search.json only. The separate evaluator opens the withheld references after all discovery peaks have been saved.

Install the locked dependencies and acquire the public FITS products. Previously cached Phase 3 and 4 files are reused. For the six labelled controls, populate the Phase 3 cache first if it is absent. The Phase 3 acquisition output needs a new directory.

```sh
uv sync --locked --extra phase6 --python 3.13
uv run --locked --extra phase6 python -m science.benchmark.run acquire --out reports/runs/p6-control-inputs
uv run --locked --extra phase6 python -m science.multiplanet.acquire
```

After acquisition, run the experiment offline using the environment just installed:

```sh
.venv/bin/python -m science.multiplanet.search smoke
.venv/bin/python -m science.multiplanet.injections smoke
.venv/bin/python -m science.multiplanet.search remaining
.venv/bin/python -m science.multiplanet.injections remaining
.venv/bin/python -m science.multiplanet.controls
.venv/bin/python -m science.multiplanet.evaluate
.venv/bin/python -m science.multiplanet.summarize
.venv/bin/python -m science.multiplanet.verify
.venv/bin/python -m science.multiplanet.dashboard
.venv/bin/python -m pytest -q
```

Use the verification module's `--reference` argument with the path to the published reports/phase6 directory to compare scientific records and full arrays. Wall times and the digests of files containing timings can differ. The score lineage check verifies that each evaluation row references the local saved blind result. FITS input receipts contain retrievable URLs and SHA-256 hashes; the per-host series.npz includes complete time, normalized and detrended flux, subtraction residuals, cadence masks and measured periodograms.

Open research/index.html in a browser to explore measurements offline. Keep its relative repository directory layout for linked dossiers and other documents. The interface renders measured samples directly and requires no remote chart service.

## Verification on the published experiment

A second run in a fresh output directory using the cached observations reproduced the scientific peaks, complete search arrays, injection results, controls and evaluation outcomes. The offline test suite passed 21 tests; one live archive test was deselected. A direct comparison checked all embedded dashboard flux samples, masks and peak periods against the recorded measurements at their display precision. A headless browser exercised all 12 system selections and 70 available system/method combinations, including the missing-product state.
