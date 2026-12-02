# Reproducibility

Use the `uv.lock` environment and the commands in [the quickstart](../QUICKSTART.md). The first run used a single Apple M2 laptop (8 cores, 16 GB RAM) and Python 3.13.7. Exact versions and platform are in the [environment record](../reports/wasp18-sector02/environment.json).

| Artifact | Independent check |
| --- | --- |
| `observation.json` | Use its source URL and compare SHA-256 against the cached FITS with `shasum -a 256`. |
| `configuration.toml` | Run with this exact configuration using `--config`. |
| `blind-search.json` | Compare the best period, epoch, coverage, and preprocessing summary on offline replay. Runtime will vary. |
| `analysis-arrays.npz` | Open with NumPy. The periodogram arrays are indexed by trial period. The time, normalized flux, trend, detrended flux, uncertainty, phase, fitted model and residual arrays are indexed by retained cadence. |
| `tap-ps-schema.csv`, `tap-reference.csv` | Verify both hashes against `tap-provenance.json`. |
| `catalogue-comparison.json` | Recompute the period residual and the propagated epoch using the reference row. |

The archived scientific JSON matched the offline replay exactly after excluding runtime fields. The NumPy archive and both plots also matched byte for byte on the same machine. A fresh plot can differ in fonts across environments. The smoke test is deterministic and uses no random seed.
