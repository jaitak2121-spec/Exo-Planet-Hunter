# HD 23472 sector 69 fixed-position pixel-response fit

**The calibrated fit leaves the source unresolved.** At the frozen six-sector clock, the Gaia neighbor gave a slightly higher fit score than HD 23472. The score gap ranked 39th among 68 usable phases. Resampling the four events or omitting one at a time changed which template fit better. The sector 69 photometric diagnostics and nine-sector non-recovery remain intact. [Frozen photometry and difference images](../hd23472-sector69-origin/README.md) · [Six-sector repeat test](../hd23472-six-sector/README.md)

## Fixed-position fit and controls

The two Gaia positions are 0.46 TESS pixels apart. The run interpolated four MAST calibration images enclosing the sector 69 cutout on camera 3, CCD 4. The templates were fixed at the two epoch-propagated Gaia positions. Each model fitted a nonnegative deficit amplitude and a free constant background over the same 51 pixels, with weights estimated from the off-phase stacks. Weighted template correlation was 0.834 in the residual test. The archive images and phase window counts reproduced exactly. [Frozen protocol](../../../experiments/phase6/hd23472-sector69-prf/PROTOCOL.md) · [Calibration files and checksums](../../../experiments/phase6/hd23472-sector69-prf/calibrations.json) · [MAST PRF calibration documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview)

| Metric | 6.556-day residual | Known planet f diagnostic |
| --- | ---: | ---: |
| Usable events at phase zero | 4 | 2 |
| HD 23472 fit improvement | 0.506 | 0.051 |
| Gaia neighbor fit improvement | 0.558 | 27.355 |
| Best model score rank | 20/68 | 1/59 |
| Absolute source-score gap rank | 39/68 | 1/59 |
| Target-minus-neighbor score gap | −0.052 | −27.304 |
| Central 95% event resampling range | −1.804 to +0.666 | −109.039 to +0.046 |

At the residual clock, the target scored higher in 256 of 500 resamples. Omitting cycles 283, 284, 285 and 286 in turn gave signed gaps of −0.235, +0.618, +0.023 and −0.787. Positive gaps favor the target. These are sensitivity checks based on a few observed events. The phase ranks count ties against the forecast and use overlapping windows of the same sector.

The known-f stack nominally favored the Gaia neighbor even though the signal is from a confirmed planet of HD 23472. Its two-event resampling range crosses zero. The control shows that a large fit advantage at one phase can be misleading here. The experiment does not isolate the cause of the known-f mismatch or quantify sensitivity to subpixel calibration errors. Neither residual model merits source attribution under the frozen criteria. [All fits, phases and resampling results](results.json) · [NASA Exoplanet Archive system record](https://exoplanetarchive.ipac.caltech.edu/overview/HD%2023472)

## Replay

Cache the sector 69 light curve and target-pixel FITS listed in the [origin audit](../hd23472-sector69-origin/README.md). The download step verifies the existing calibration receipt when obtaining public PRFs.

```sh
python -m science.multiplanet.hd23472_sector69_prf download
python -m science.multiplanet.hd23472_sector69_prf fit
shasum -a 256 -c reports/phase6/hd23472-sector69-prf/replay.sha256
```
