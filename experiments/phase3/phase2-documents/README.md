# ExoHunter

ExoHunter is a local-first research pipeline for investigating weak exoplanet transit signals in public archival photometry. Its research question is whether affordable AI-assisted methods can improve weak-transit recovery at a controlled false-positive rate. This first milestone establishes the conventional baseline against which future methods can be measured.

A blind Box Least Squares search of 120-second TESS SPOC photometry recovered the known transit signal of **WASP-18 b**. The strongest period was **0.94151541 days**, 5.46 seconds from the NASA Exoplanet Archive reference, and the fitted epoch was 3.02 minutes later than the reference propagated to the observing window. This is a single deliberately favorable smoke test. See the [run report](reports/wasp18-sector02/REPORT.md) for the measurements, limitations, and archived reference.

![Original SAP and PDCSAP flux from TESS Sector 2 for WASP-18](reports/wasp18-sector02/original-light-curve.png)

## Run locally
Tested on an Apple M2 with 16 GB RAM and Python 3.13.7. The lockfile resolves dependencies for Python 3.11–3.13. The workflow uses the CPU.

```sh
uv sync --locked --python 3.13
uv run --locked python -m science analyze --out reports/runs/wasp18-live
uv run --locked pytest
```

See the [quickstart](QUICKSTART.md) for raw-only plotting, offline replay, and the separate live integration test. See the [research method](docs/RESEARCH_METHOD.md), [architecture](docs/ARCHITECTURE.md), and [data sources](docs/DATA_SOURCES.md) for implementation and scientific context. The [next experiment design](docs/EXPERIMENTS.md) covers benchmark controls and injection recovery. ExoHunter is an independent project.

## Contributing
Keep raw products immutable, record data sources, and include a synthetic regression test for changes to scientific assumptions. See [CONTRIBUTING.md](CONTRIBUTING.md). The [MIT license](LICENSE) covers ExoHunter's original code.
