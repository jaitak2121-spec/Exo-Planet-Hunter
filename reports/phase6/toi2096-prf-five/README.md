# Five-sector source comparison for the TOI-2096 residual

The same Gaia neighbor did not win consistently across all five TESS sectors. At the timing-variation clock the neighbor fit better in sectors 40, 47 and 60, TOI-2096 fit better in sector 41, and sector 53 was nearly tied. At the linear clock the neighbor had the higher score in three sectors, TOI-2096 in one, and sector 41 tied at zero fitted dimming. All ten residual intervals included zero.

| Sector | Linear fit difference | Timing-variation fit difference | Neighbor phase rank at timing-variation clock |
|---|---:|---:|---:|
| 40 | +0.02 | −2.14 | 4/32 |
| 41 | 0.00 | +0.36 | 32/32 |
| 47 | −0.27 | −2.27 | 3/32 |
| 53 | −0.66 | +0.06 | 13/32 |
| 60 | −0.03 | −2.46 | 3/32 |

The fit difference is the target's improvement over a flat background minus the neighbor's improvement over the same background, in weighted squared residual units. Negative values favor Gaia DR3 1126422935075485184. Phase rank compares the frozen prediction with 31 shifts, counting ties against the frozen phase. Both residual fits were below first place in every sector for both source positions. The fitted positions came from the same proper-motion-adjusted Gaia field used in the original two-sector analysis.

![Fixed-position fit differences and descriptive 95% event-bootstrap intervals](source-comparison.png)

The known planet c control favored TOI-2096 in all five sectors. Its descriptive intervals excluded zero in every sector, and its target phase ranked first in four sectors and second in sector 41. The control used only three or four covered events per sector and is stronger than the residual. A signed fit preference in the residual can reflect noise or correlated structure. The sector 60 neighbor remains plausible, with insufficient evidence for a common origin across observations. The fits compare two fixed positions, use diagonal pixel weights and hold the known-planet masks fixed. The residual remains unclassified.

## Reproduction

Sectors 40, 41 and 47 were fitted with their own calibrated TESS pixel response functions and the same phase controls, event resampling, b+c mask and frozen clocks used for sectors 53 and 60. The five-sector table reads the original two fits directly. The [new fit records](fits.json) include all tested phases and both amplitudes. The [comparison table](comparison.csv) includes interval bounds, phase ranks and event counts. [Protocol and input receipts](../../../experiments/phase6/toi2096-prf-five) · [Original two-sector fits](../toi2096-prf/README.md)

Run with the project environment and the original TOI-2096 light-curve and Gaia cache inputs. The first command acquires the new target-pixel and calibration FITS files if missing.

~~~sh
python -m science.multiplanet.toi2096_prf_five_sources
python -m science.multiplanet.toi2096_prf_five
shasum -a 256 -c reports/phase6/toi2096-prf-five/replay.sha256
~~~

The numeric results reproduced byte for byte. The previous two-sector fit reproduced independently to a temporary directory. Both prior PRF and pixel diagnostic checksums verified, and the test suite recorded 30 passed and one deselected.
