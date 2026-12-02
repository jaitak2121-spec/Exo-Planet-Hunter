# Architecture

| Component | Responsibility |
| --- | --- |
| `science/__main__.py` | Discovery, observe-only, and analysis CLI entry points. Persists exact configuration, software environment, and failure records. |
| `science/data_access/tess.py` | Lightkurve/Astroquery discovery, pinned SPOC URL, FITS validation and immutable cache verification. |
| `science/preprocessing/photometry.py` | Quality filtering, uncertainty scaling, gap segmentation, and running median trends. |
| `science/detection/bls.py` | Weighted BLS, phase folding, event coverage, periodogram and fitted model arrays. |
| `science/catalogues/nasa.py` | TAP schema inspection, reference snapshot, epoch conversion and post-search match. |
| `science/reporting/plots.py` | Static scientific figures from recorded observations and analysis arrays. |

The path from FITS to BLS takes observation and search configuration. The catalogue request starts after the blind-search artifact and arrays are written. Scientific modules run independently of any backend or frontend. The observation product, fit, and known reference have separate machine-readable records.
