# HD 23472 sector 69 measured-depth pixel injection test

**The frozen PRF fit rarely identified the injected star with support from its phase controls.** At the measured depth, it picked HD 23472 correctly in 26 of 67 shifted trials (39%) and the Gaia neighbor correctly in 38 of 67 (57%). Only one neighbor injection passed the full attribution rule. No target injection or uninjected control passed it.

| Added signal | Nominal HD 23472 picks | Nominal neighbor picks | Ties | Supported HD 23472 picks | Supported neighbor picks |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 19 | 26 | 22 | 0 | 0 |
| At HD 23472 | 26 | 27 | 14 | 0 | 0 |
| At the Gaia neighbor | 20 | 38 | 9 | 0 | 1 |

## How the test works

The dose matched the measured **72.73 ppm** raw aperture dip. Each injected source removed **3.55 electrons/s** from the blended TESS aperture during a 1.75-hour box. The total cutout losses were 3.73 electrons/s for HD 23472 and 3.76 for the neighbor, accounting for their slight difference in aperture throughput. We subtracted the corresponding calibrated PRF from the actual pixel samples in each usable event core before taking the medians, leaving the sidebands, exposure times, existing flux variations and five-planet mask in place. This dose describes the blended aperture. It does not estimate either star's intrinsic eclipse depth. [Frozen protocol](../../../experiments/phase6/hd23472-sector69-prf-injection/PROTOCOL.md) · [Archived raw aperture measurements](../hd23472-sector69-origin/README.md) · [MAST PRF archive documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview)

The 128-phase grid supplied 68 placements with at least three usable events. The table omits the actual forecast phase. The other 67 each had an uninjected run and two paired source injections. The nominal pick is the fixed-position template with the larger fit improvement. A supported pick requires the best score and absolute score gap each to rank in the top 5% against the other 67 uninjected phase stacks and the central 95% range of 500 event resamples to exclude a tie. The original forecast-phase fit, ranks and resampling range reproduced before the injections were interpreted.

At the exact frozen phase, each added signal made its own template the nominal winner. Neither passed the attribution rule. This overlay includes the existing dimming and is separate from the shifted-phase fractions. The trials reuse one sector and overlapping windows. The same calibrated templates generated and fitted the injections, so the fractions describe recovery under matched PRFs and do not account for calibration mismatch. The observed dip remains unlocalized, and the nine-sector non-recovery is preserved. [Paired trials and control scores](trials.csv) · [Summary and frozen overlays](summary.json) · [Original PRF fit](../hd23472-sector69-prf/README.md)

## Replay

Use the sector 69 light curve and pixel products pinned in the [origin audit](../hd23472-sector69-origin/README.md) and the calibration files pinned in the [PRF comparison](../hd23472-sector69-prf/README.md).

```sh
python -m science.multiplanet.hd23472_sector69_prf_injection
shasum -a 256 -c reports/phase6/hd23472-sector69-prf-injection/replay.sha256
```
