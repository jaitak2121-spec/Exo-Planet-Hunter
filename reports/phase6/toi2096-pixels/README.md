# Pixel localization of the TOI-2096 residual

**The sector 53 and 60 pixel data leave the source unresolved.** At the frozen timing-variation clock, sector 60's strongest decrement fell near a faint Gaia neighbor, while sector 53's fell nearer TOI-2096. Neither sector had its strongest aperture dimming at the frozen phase. The strongest pixel changed position across event resamples.

| Sector | Clock | Measurable windows | Aperture decrement (e⁻/s) | Aperture phase rank | Brightest decrement phase rank | Peak to target (pixels) |
|---|---|---:|---:|---:|---:|---:|
| 53 | Linear | 62 | −0.016 | 19/32 | 19/32 | 1.90 |
| 53 | Timing variation | 66 | +0.114 | 4/32 | 28/32 | 0.90 |
| 60 | Linear | 43 | +0.016 | 16/32 | 30/32 | 1.73 |
| 60 | Timing variation | 43 | +0.308 | 3/32 | 2/32 | 2.07 |
| 53 | Known planet c | 4 | +2.466 | 1/32 | 1/32 | 0.17 |
| 60 | Known planet c | 3 | +2.126 | 1/32 | 2/32 | 0.73 |

![Difference images for both frozen residual clocks and known planet c](difference-images.png)

The sector 60 timing-variation peak was about 0.89 pixels from Gaia DR3 1126422935075485184 (G = 20.42), a star projected 1.27 pixels from the target. That peak recurred in 199 of 500 event resamples, with 14 distinct peak pixels overall. In sector 53 the timing-variation peak was closest to the target's Gaia counterpart, and the resamples returned 19 distinct peak pixels. Nearest-star associations therefore disagree between sectors. The dwarf's Gaia counterpart lies within 0.10 pixel of the FITS target coordinates in both stamps. The known-c control had its largest aperture decrement at the published phase in both sectors and its peak pixel lay nearer that counterpart than to any other catalogue source. Sector 60's known-c peak was less stable than sector 53's, with only three covered transits. The positive control shows sensitivity to a stronger on-target source, with limited precision in sector 60.

The adopted procedure uses a peak-pixel diagnostic. It does not fit a pixel response function or set a formal exclusion radius for neighbors. The evidence leaves open a weak target signal, unresolved contamination, and instrumental or photometric structure. The residual remains unclassified.

## How to interpret the detector maps

Each image shows differential flux in electrons per second. Positive values mean that a pixel was fainter inside the predicted window than in the two local sidebands. Each event contributes one image; the sector image is the median over events. The black contour is the SPOC photometric aperture. Green crosses mark TOI-2096's FITS sky position, gray circles mark Gaia DR3 sources, and gold crosses mark the largest positive decrement inside the aperture or its one-pixel halo. Scales vary by panel. The WCS uses zero-based stamp coordinates. Catalogue positions with measured proper motions are advanced from epoch 2016.0 to the observing epoch.

The pixel analysis uses calibrated background-subtracted flux, local temporal sidebands and common quality-zero light-curve cadences. It is a spatial diagnostic independent of the choice of SAP or PDCSAP detrending. There is no per-pixel PDCSAP product in these files. The earlier sector 60 threshold crossing depended on how the light curve was detrended. Subtracting local pixel baselines and stacking images need not reproduce that contrast exactly. [Prior photometric robustness check](../toi2096-flux/README.md)

For each clock, the planet b and c masks apply both to predicted events and to all shifted controls, including the sidebands. Rank 1 means the zero-phase measurement was the largest of 32 offsets including zero, with ties counted against it. The peak statistic searches the whole aperture and halo at each offset. Bootstrap counts describe how often an event resample placed the dimmest pixel at each location. They are sensitive to correlated noise, finite sampling, pointing and optical blending. A single decrement peak or a first-place phase rank is insufficient for source identification.

The known-c control uses the catalogue clock and duration of TOI-2096 c, masking b only. The published follow-up supports the origins of the known planets; the 0.354-day residual requires its own localization. [Pozuelos et al. (2023)](https://doi.org/10.1051/0004-6361/202245440)

## Reproduction

From the project environment with the archived light curves for sectors 53 and 60 in their original caches:

~~~sh
python -m science.multiplanet.toi2096_pixel_sources
python -m science.multiplanet.toi2096_pixels
shasum -a 256 -c reports/phase6/toi2096-pixels/replay.sha256
~~~

The first command retrieves the public TESS pixel files and Gaia field. The second uses the cache offline. The [input receipt](../../../experiments/phase6/toi2096-pixels/sources.json) records the source URLs, catalogue query and SHA-256 digests. The [diagnostics](diagnostics.json) include difference images, aperture masks, source positions, bootstrap counts and every phase-control measurement. [Frozen protocol](../../../experiments/phase6/toi2096-pixels/PROTOCOL.md)
