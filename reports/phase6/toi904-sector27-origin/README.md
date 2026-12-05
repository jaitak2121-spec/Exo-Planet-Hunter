# TOI-904 sector 27 photometry and pixel origin

**The dip survives in both SAP and PDCSAP after masking the known planets. The pixel data do not establish its origin.** The strongest residual pixel is close to TOI-904 and is also close to a faint Gaia neighbour. The residual image contains mixed brightening and dimming, and its strongest deficit is unremarkable relative to the shifted-phase images.

## SAP and PDCSAP

We used the archived 2.543012784787149-day period, epoch BTJD 1631.4800840277576, and 45-minute width. SAP is the aperture-summed flux. PDCSAP applies the pipeline's systematic corrections. Both products use the same exposures. We independently detrended them using the same reflected method, matched 14,927 cadences, then removed 823 cadences by masking the published transits of TOI-904 b and c. The original masked PDCSAP result matched exactly. [Frozen protocol](../../../experiments/phase6/toi904-sector27-origin/PROTOCOL.md) · [MAST TESS data](https://archive.stsci.edu/missions-and-data/tess)

| Treatment | Windows | Median dimming (ppm) | Contrast | Rank among 64 phases |
|---|---:|---:|---:|---:|
| Masked SAP | 7 | 526.4 | 2.41 | 1 |
| Masked PDCSAP | 7 | 440.9 | 2.88 | 2 |
| Unmasked SAP | 8 | 252.7 | 1.23 | 7 |
| Unmasked PDCSAP | 8 | 218.2 | 1.47 | 8 |

Four of the seven masked windows dimmed and three brightened in both products. Leaving out any one masked window gave median depths of 253–618 ppm (SAP) and 218–460 ppm (PDCSAP). Both masked contrasts remained below the original threshold of 3. The mask removes one brightening window as well as changing which events contribute at control phases. The agreement indicates the residual is present in the shared exposures and survives both processing paths.

As a post-result cross-check, we summed the raw TESS pixels within the aperture before measuring any transit statistic. The resulting time series reproduced raw SAP to 0.039 ppm RMS and gave a 519.2 ppm dimming at the frozen clock, rank 1/64. This explains why the light-curve result can coexist with a weak difference image. Summing pixels before taking a temporal median differs from taking each pixel's median first and then summing. The two statistics answer different questions, and the aperture-summed light curve contains no direct information about which pixel drove the sum.

## Pixel origin

The matching two-minute target-pixel cube supplied all 14,927 common cadences. We measured the difference between local sidebands and the central window per pixel, stacked the seven event images, and compared against the same 63 phase shifts. Positive difference means dimming.

| Image | Usable windows | Median aperture deficit (e⁻/s) | Aperture rank | Maximum-pixel deficit (e⁻/s) | Peak rank |
|---|---:|---:|---:|---:|---:|
| 2.543-day residual | 7 | −0.522 | 39/64 | +0.996 | 18/64 |
| Known TOI-904 b control | 2 | +6.138 | 1/52 | +1.921 | 2/52 |

Both images peak at cutout pixel (5, 6). For the residual this is 0.31 pixel from the target Gaia source (4620844400530949376) and 0.95 pixel from Gaia DR3 4620844400530954624, a roughly 6.7-magnitude fainter neighbour in Gaia G. Event resampling put 69.4% of residual peaks within one pixel of the target and 63.8% within one pixel of that neighbour. The regions overlap, so these are proximity counts rather than source probabilities. Neither reaches the 80% criterion, and neither residual pixel statistic reaches the top 5% of its phase controls. The known-b control has a coherent positive image and a much higher aperture rank. Its peak lies within one pixel of both sources, which illustrates a spatial limit even for a known on-target transit.

The residual provides insufficient pixel evidence to assign it to TOI-904 or a nearby star. This is a difference-image analysis at TESS pixel resolution. It did not fit a calibrated pixel response or inject signals to measure source-discrimination sensitivity. The earlier failed sector 38 repeat stands.

![Sector 27 difference image and known TOI-904 b control](difference-images.png)

The two panels use distinct flux scales. The outlined region is the SPOC aperture, the cross is the target and open circles are Gaia neighbours.

## Reproduce

The [pixel receipt](pixel-receipt.json) identifies the public file and Gaia snapshot by SHA-256. [Photometry measurements](photometry.json) and [pixel controls](pixels.json) retain the signed data and phase comparisons. Offline replay reproduced the experiment JSON byte for byte. Prior repeat and timing checksums passed. The test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_origin download
python -m science.multiplanet.toi904_origin pixels
MPLBACKEND=Agg python -m science.multiplanet.toi904_origin_figure
shasum -a 256 -c reports/phase6/toi904-sector27-origin/replay.sha256
~~~
