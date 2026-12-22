# ExoHunter

ExoHunter is a local-first research pipeline for investigating weak exoplanet transit signals in public archival photometry. Its research question is whether affordable AI-assisted methods can improve weak-transit recovery at a controlled false-positive rate. The current studies establish the conventional baseline against which future methods can be measured.

A blind Box Least Squares search of 120-second TESS SPOC photometry recovered the known transit signal of **WASP-18 b**. The strongest period was **0.94151541 days**, 5.46 seconds from the NASA Exoplanet Archive reference, and the fitted epoch was 3.02 minutes later than the reference propagated to the observing window. This is a single deliberately favorable smoke test. See the [run report](reports/wasp18-sector02/REPORT.md) for the measurements, limitations, and archived reference.

![Original SAP and PDCSAP flux from TESS Sector 2 for WASP-18](reports/wasp18-sector02/original-light-curve.png)

## Phase 3 evidence

We benchmarked four detrenders on 16 confirmed planets and tested them on 144 paired injections across six held-out TESS field-star light curves. Reflected padding matched 10/16 known planets with explicit supplemental BJD-TDB ephemerides and recovered 90/144 injections. It preserved depth near major gaps, where the original padding method preserved 61% on average. The paired overall recovery difference remains uncertain. Six published false-positive or false-alarm cases and six unlabelled field controls show the limits of threshold-only screening.

- [Claudestronomy evidence package](reports/phase3/CLAUDESTRONOMY_EVIDENCE.md)
- [Known-planet benchmark](reports/phase3/BENCHMARK.md), [injection recovery](reports/phase3/INJECTION_RECOVERY.md), and [preprocessing and controls](reports/phase3/PREPROCESSING.md)
- [Frozen protocol](experiments/phase3/PROTOCOL.md) and [target manifest](experiments/phase3/targets.json)

## Run locally
Tested on an Apple M2 with 16 GB RAM and Python 3.13.7. The lockfile resolves dependencies for Python 3.11–3.13. The workflow uses the CPU.

```sh
uv sync --locked --python 3.13
uv run --locked python -m science.reproduce_wasp18 --out reports/runs/wasp18-replay
uv run --locked pytest
```

See the [quickstart](QUICKSTART.md) for raw-only plotting, offline replay, and the separate live integration test. See the [research method](docs/RESEARCH_METHOD.md), [architecture](docs/ARCHITECTURE.md), and [data sources](docs/DATA_SOURCES.md) for implementation and scientific context. The [experiment history](docs/EXPERIMENTS.md) covers the completed studies and their limitations. ExoHunter is an independent project.

## Contributing
Keep raw products immutable, record data sources, and include a synthetic regression test for changes to scientific assumptions. See [CONTRIBUTING.md](CONTRIBUTING.md). The [MIT license](LICENSE) covers ExoHunter's original code.

## Phase 4 candidate vetting

The [vetting report and 22 dossiers](reports/phase4/VETTING.md) apply photometric, centroid and catalogue checks to the frozen benchmark. The [six-star audit](reports/phase4/AUDIT.md) measures paired depth preservation and host sensitivity. See the [preliminary grant evidence](reports/phase4/EVIDENCE.md) for findings and limitations.

The [independent observation supplement](reports/phase4/followup/README.md) adds frozen-ephemeris tests on 14 later TESS sectors, Gaia DR3 fields for all 22 targets and two pixel-level case studies. A known false positive and a confirmed planet both produced a dimming peak within one pixel of the target.

The [repeat timing audit](reports/phase4/timing/README.md) identifies the TOI-270 companion signal and tests accumulated period error in all 14 repeat observations.

The [TOI-270 companion-masking experiment](reports/phase4/toi270-mask/README.md) tests whether removing c reveals b in the blind search and reports which residual periods ranked first.

The [two-companion masking experiment](reports/phase4/toi270-mask-cd/README.md) recovered TOI-270 b in sector 3 and in the combined observations after masking c and d. Sector 4 alone missed b.

## Phase 6 multi-planet recovery

The [fixed benchmark](reports/phase6/REPORT.md) compares blind and masked BLS, iterative masking, box subtraction, biweight detrending and masked TLS. It includes paired injections into real multi-planet light curves and frozen later-sector predictions. [Grant evidence](reports/phase6/GRANT.md) · [Reproduce the experiment](reports/phase6/REPLAY.md)

Open [the research workstation](research/index.html) locally after cloning or downloading the repository. It includes interactive system and method selection, original and residual photometry, companion masks, periodograms, folded signals and injection results.
