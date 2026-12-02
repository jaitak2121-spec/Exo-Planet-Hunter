# Frozen Phase 3 design records

- `targets.json` lists the 30 selected targets and exact MAST products.
- `freeze.json` records when the protocol, manifest, and TOML configuration were hashed.
- `identities.csv` and `control-identities.csv` are the catalogue identity-only selection inputs. `inventory-sources.csv` records the MAST sector inventory URLs and hashes used by `select_targets.py`.
- `SUPPLEMENTAL_EPHEMERIDES.md` defines the separate reference-timing sensitivity analysis.
- `preserved-phase2.sha256` is the original local preservation inventory. It includes FITS cache entries and transient replay outputs retained on the research machine. Updated documents have pre-Phase 3 copies in `phase2-documents`.

The [reports directory](../../reports/phase3/) contains measured results and archive receipts. The [quickstart](../../QUICKSTART.md) shows how to rebuild the local FITS cache from MAST and compare the complete offline replay.
