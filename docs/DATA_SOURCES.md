# Data sources and attribution

The smoke test uses one public SPOC target light-curve FITS delivered by MAST for TIC 100100827 and one confirmed-planet default row from the NASA Exoplanet Archive Planetary Systems table. The catalogue includes the time-system declaration and literature reference. See the [MAST archive](https://archive.stsci.edu/missions-and-data/tess), [SPOC FITS specifications](https://archive.stsci.edu/missions-and-data/tess/data-products), and [NASA TAP documentation](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html).

[Observation provenance](../reports/wasp18-sector02/observation.json) records the exact MAST file and its originating FITS headers. [TAP provenance](../reports/wasp18-sector02/tap-provenance.json) records the query, retrieved schema, snapshot hashes, and timestamp. A fresh retrieval can return updated catalogue values. Keep snapshots with analysis runs.

Raw FITS files are kept in the local cache. For scholarly use, follow the [MAST data-use and attribution guidance](https://archive.stsci.edu/publishing/data-attributions), including the applicable TESS data citation, and the [NASA Exoplanet Archive acknowledgment guidance](https://exoplanetarchive.ipac.caltech.edu/docs/acknowledge.html).

The project license applies to the original source code. Dependency publishers retain their own license terms. The installed primary libraries declare BSD-family licenses for Astropy, Astroquery, NumPy and SciPy, MIT for Lightkurve, Apache-2.0 for Requests, and a PSF-style license for Matplotlib.
