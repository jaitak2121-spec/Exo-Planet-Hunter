# Quickstart

Run these commands from the project root with Python and uv available.

```sh
uv sync --locked --python 3.13
uv run --locked python -m science discover
uv run --locked python -m science observe --out reports/runs/wasp18-original
uv run --locked python -m science analyze --out reports/runs/wasp18-live
```

The discovery command lists matching MAST observations. The observation command downloads the exact pinned product and plots the finite timestamp/flux pairs. Analysis additionally produces the BLS periodogram, transit-centered fold, model residuals, and NASA comparison. Each output directory must be empty. The default FITS cache is `data/raw`. Use `--config` and `--cache` to select other local paths.

Once the FITS and its provenance sidecar are present, replay the shipped catalogue snapshot with networking disabled in the CLI:

```sh
uv run --locked python -m science analyze --offline \
  --reference-run reports/wasp18-sector02 --out reports/runs/wasp18-reproduction
```

For reproducibility checks and file definitions, see [REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

```sh
uv run --locked pytest
uv run --locked pytest -m network
```

The second command requires MAST and NASA connectivity and downloads a new copy to pytest's temporary cache.

## Phase 3 benchmark replay

The archived run includes the pinned product identifiers and catalogue metadata needed to verify an independently acquired cache. The stage commands create new output directories. Keep the archived run intact.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
REPLAY=reports/runs/phase3-replay
uv run --locked python -m science.benchmark.run acquire --out "$REPLAY/acquisition"
uv run --locked python -m science.benchmark.run blind --out "$REPLAY/blind"
uv run --locked python -m science.benchmark.run compare --blind "$REPLAY/blind" \
  --reference reports/phase3/catalogue --out "$REPLAY/catalogue"
uv run --locked python -m science.benchmark.supplemental --results "$REPLAY" \
  --snapshot reports/phase3/supplemental
uv run --locked python -m science.benchmark.run smoke --blind "$REPLAY/blind" --out "$REPLAY/smoke"
uv run --locked python -m science.benchmark.run heldout --blind "$REPLAY/blind" --out "$REPLAY/heldout"
uv run --locked python -m science.benchmark.figures --results "$REPLAY"
```

Only the first command needs MAST access. If the FITS files and sidecars are already in `data/phase3`, start at the blind stage. Numerical reference tables are reused only after checking their recorded SHA-256 digests. See [the frozen protocol](experiments/phase3/PROTOCOL.md) for the predeclared tests and [the benchmark report](reports/phase3/BENCHMARK.md) for interpretation.

To compare the replay against the archived scientific results on the same setup.

```sh
uv run --locked python -m experiments.phase3.verify --replay "$REPLAY"
```
