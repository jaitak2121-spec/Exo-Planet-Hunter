# TOI-904 sector 93 at the refined clock

**The sector 93 dip survives both photometry products, but the pixels do not identify its source.** The calibrated PRF favours the Gaia neighbour by raw fit score, while the largest deficit pixel is closer to TOI-904. Neither result is unusual compared with shifted phases.

## SAP and PDCSAP

We used the archived clock fitted only on sectors 12, 13 and 27: period **2.5429867431204825 days**, epoch **BTJD 1631.4801621527577**, and **45-minute** duration. Sector 93 was selected because it contributed strongly to the refined stack, so this is a retrospective diagnostic. SAP is aperture-summed photometry. PDCSAP adds corrections for systematics. We detrended both independently, matched all 15,101 usable cadences, and masked 683 around known b/c transits. The original refined PDCSAP phase grid reproduced exactly. [Frozen protocol](../../../experiments/phase6/toi904-sector93-origin/PROTOCOL.md) · [Prior refined stack](../toi904-refined-stack/README.md) · [MAST data products](https://archive.stsci.edu/missions-and-data/tess/data-products)

| Product | Windows | Median dimming (ppm) | Contrast | Rank of predicted phase | Leave-one-window-out depth (ppm) |
|---|---:|---:|---:|---:|---:|
| Masked SAP | 9 | 287.3 | 1.18 | 7/64 | 243–303 |
| Masked PDCSAP | 9 | 311.0 | 1.43 | 6/64 | 279–339 |
| Unmasked SAP | 9 | 287.3 | 1.18 | 6/64 | 243–303 |
| Unmasked PDCSAP | 9 | 311.0 | 1.43 | 5/64 | 279–339 |

Six windows showed dimming and three showed brightening in both products. The known-transit mask left the nine on-clock measurements unchanged and affected the shifted controls. Both contrasts remained below the repeat threshold of 3. Summing the calibrated TESS aperture pixels reproduced raw SAP to 0.039 ppm RMS and returned 251 ppm dimming at rank 9/64 before detrending. The two pipeline products and direct pixel sum share exposures.

## Pixel origin

The matching target-pixel cube supplied all 15,101 timestamps. The median difference image's brightest deficit was 0.85 pixel from TOI-904 (Gaia DR3 4620844400530949376) and 2.06 pixels from the faint Gaia neighbour (4620844400530954624). The aperture deficit ranked **24/64** and the maximum deficit **42/64**. In the event-resampling test, 76.8% of peaks were within one pixel of TOI-904, versus 2.6% for the neighbour. Neither phase statistic supports the peak as an unusual on-clock deficit.

The two calibrated PRFs used four MAST files for camera 3, CCD 4, interpolated at detector column 71, row 1083. The fit compared each fixed source position against a uniform-background model on 34 pixels. Improvement is the drop in weighted image residuals. Each model has its own fitted amplitude, so the model with the larger amplitude need not fit the pixel pattern better. [MAST PRF calibration documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview)

| Clock | Target amplitude (e⁻/s) | Neighbour amplitude (e⁻/s) | Fit improvement, target / neighbour | Best-fit phase rank | Absolute fit-difference rank | 95% resampling interval, target minus neighbour |
|---|---:|---:|---:|---:|---:|---:|
| Weak refined clock (9 events) | 1.184 | 0.843 | 0.342 / 1.621 | 12/64 | 11/64 | −4.86 to +1.41 |
| Known TOI-904 b (2 events) | 8.002 | 0.000 | 3.860 / 0.000 | 5/57 | 5/57 | +1.76 to +6.62 |

The weak-signal fit favours the neighbour on its raw score, but both phase ranks miss the top-5% requirement and the resampling interval crosses zero. The known-b control had a coherent aperture deficit ranked 1/57 and a higher target PRF score in every event resample. It still missed the phase-rank gates for source assignment. This limits the confidence we can place in the weaker residual. The ranks are descriptive and the shifts share photometry. The source remains unresolved, and the prior eight-sector non-recovery stands.

![Sector 93 difference image and calibrated phase controls](pixel-diagnostics.png)

## Reproduce

The [pixel receipt](pixel-receipt.json), [calibration receipt](../../../experiments/phase6/toi904-sector93-origin/calibrations.json), [photometry](photometry.json) and [pixel results](pixels.json) retain the data and diagnostics. Offline replay reproduced both new JSON results byte for byte. The original stacks and earlier sector 27 results passed their checksums. The test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_sector93_origin download
python -m science.multiplanet.toi904_sector93_origin pixels
MPLBACKEND=Agg python -m science.multiplanet.toi904_sector93_figure
shasum -a 256 -c reports/phase6/toi904-sector93-origin/replay.sha256
~~~
