# Reproduce the archived test

Use a disposable checkout and the locked Phase 6 environment. The committed manifest fixes all FITS filenames and partitions; rebuilding an inventory against a changing archive can select different products. The initial PS eligibility snapshot contains only identifiers. Offline training reads the two training products per host, without opening any test photometry. The later attribution stage uses a separately archived PS snapshot.

```sh
uv sync --locked --extra phase6 --python 3.13
.venv/bin/python -m science.multiplanet.fresh fetch-train
.venv/bin/python -m science.multiplanet.fresh train
.venv/bin/python -m science.multiplanet.fresh fetch-test
.venv/bin/python -m science.multiplanet.fresh test
.venv/bin/python -m science.multiplanet.fresh_attribution compare
.venv/bin/python -m science.multiplanet.fresh_summary
.venv/bin/python -m science.multiplanet.fresh_figure
shasum -a 256 -c reports/phase6/fresh/replay.sha256
.venv/bin/python -m pytest -q
```

The two fetch commands can use the network on a cold cache. Compare local FITS hashes to the published train and test receipts. The test result records its clock-file digest; the catalogue receipt records the digest of the test results that preceded the catalogue query. To examine every measured transit, see evaluation.json; periods and epochs are in days and BTJD (BJD-TDB minus 2,457,000), respectively. Replay checksums target deterministic scientific outputs and exclude retrieval timestamps.

**Timing of data access.** GitHub main advanced to commit 79dcd9e with the manifest, training receipts and all ten predictions before the holdout download command was issued. A local check at the time of that commit verified that all ten fits succeeded and no selected test product existed in the fresh cache. Host eligibility also excluded TICs represented in previous cached FITS and prior benchmark manifests. This is an archival holdout untouched by this workflow; all observations already existed publicly.

Verification matched all 20 training and 19 evaluation FITS digests. A second offline run reproduced all five scientific output checksums. The offline suite passed 22 tests, with one live archive test deselected.
