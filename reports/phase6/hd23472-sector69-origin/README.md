# HD 23472 sector 69 dip and pixel origin

**The weak dip appears in both SAP and PDCSAP, and its source is unresolved.** Both reductions show dimming over the same four windows at the six-sector clock. The largest pixel deficit lies in a pixel that contains both HD 23472 and a fainter Gaia source. The aperture and peak-pixel deficits are common enough at other phases that the localization screen fails. The nine-sector non-recovery is preserved. [Frozen six-sector test](../hd23472-six-sector/README.md) · [Diagnostic protocol](../../../experiments/phase6/hd23472-sector69-origin/PROTOCOL.md)

## Matched photometry

The analysis used the frozen 6.556477486-day period, 1328.670270230 BTJD epoch and 1.75-hour duration. It reproduced all 128 archived native PDCSAP scores before comparing the separately detrended products. Both products shared 14,882 quality-filtered cadences. Masking the five known planets removed 2,550 of them. The four on-clock events had the same sign in both reductions, with three showing dimming. Removing any one event left the median positive in both reductions.

| Product | Median dimming | Contrast | Phase rank | Leave-one-window-out range |
| --- | ---: | ---: | ---: | ---: |
| SAP | 73.6 ppm | 1.64 | 10/68 | 70.8 to 76.5 ppm |
| PDCSAP | 78.3 ppm | 1.27 | 14/68 | 54.1 to 102.5 ppm |
| Raw target-pixel aperture sum | 72.7 ppm | 1.51 | 11/68 | — |

The matched reductions share exposures. Neither passes the strong photometric threshold. The raw pixel sum matches the delivered SAP flux to 0.04 ppm RMS of median flux, confirming that the pixel and light-curve apertures and cadence times align. [Per-event photometry and phase controls](photometry.json)

## Pixel localization

![Sector 69 difference images and peak stability](difference-images.png)

The out-of-transit minus in-transit image peaks at cutout pixel (6, 5), which is 0.31 pixels from HD 23472 and 0.36 pixels from Gaia DR3 4674216245427964672. The two sources are 0.46 pixels apart and both lie inside that pixel. That pixel was the brightest deficit in 371 of 500 event resamples. Every resample placed the peak within one pixel of both sources. The result shows that the peak position persists near their shared pixel, while the resamples cannot distinguish the stars.

The median aperture deficit ranked **28/68** and the strongest pixel ranked **8/68** under identical phase shifts. Only 68 phases had enough usable windows, below the 96-phase localization threshold. Known planet f gave a stronger aperture deficit (rank 2/59) and peaked in the same pixel, illustrating the positional ambiguity. Known planets b and c each had just one usable window and gave no control image. The d and e controls had enough windows but gave weaker phase ranks. The Gaia overlay uses positions propagated to the observing epoch. No calibrated pixel response fit or independent observation enters this source check. [Pixel measurements, resamples and known-planet controls](pixels.json) · [MAST target-pixel products](https://archive.stsci.edu/missions-and-data/tess/data-products)

## Replay

Cache the pinned [light-curve FITS](../hd23472-frozen-repeat/README.md) and [target-pixel FITS](pixel-receipt.json). The download stage uses the archived Gaia snapshot when present. From the checkout root:

```sh
python -m science.multiplanet.hd23472_sector69_origin download
python -m science.multiplanet.hd23472_sector69_origin pixels
python -m science.multiplanet.hd23472_sector69_figure
shasum -a 256 -c reports/phase6/hd23472-sector69-origin/replay.sha256
```
