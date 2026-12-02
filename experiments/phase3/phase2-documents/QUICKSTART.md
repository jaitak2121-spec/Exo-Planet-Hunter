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
