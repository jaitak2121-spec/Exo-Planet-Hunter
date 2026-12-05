# Did the strongest weak archival peaks repeat?

**Neither peak repeated at its frozen clock across both later sectors.** The 2.543013-day TOI-904 signal showed dimming in sector 27, but sector 38 showed a small brightening at the same predicted transit phase. The 1.042178-day TOI-1266 signal showed weak, opposite-signed depths in sectors 21 and 22.

This separate exploratory follow-up tested the highest-ranked early peak for each host. Both failed the original early advancement rule. The protocol, archived clock values and product IDs were frozen in commit `849093a`, before the four previously reserved light curves were downloaded. We retained the original results and used the original reflected PDCSAP detrending, companion-transit mask and local sideband measurements. No clock parameter was adjusted. [Frozen protocol and clocks](../../../experiments/phase6/archival-weak-repeat) · [MAST TESS archive](https://archive.stsci.edu/missions-and-data/tess)

| Host | Frozen period (days) | Epoch (BTJD) | Duration (hr) |
|---|---:|---:|---:|
| TOI-1266 | 1.042178372833329 | 1684.2058004110231 | 5.00 |
| TOI-904 | 2.543012784787149 | 1631.4800840277576 | 0.75 |

| Host | Later sector | Retained cadences | Measurable windows | Median depth (ppm) | Contrast | Frozen-phase rank |
|---|---:|---:|---:|---:|---:|---:|
| TOI-1266 | 21 | 18,048 | 25 | −60.2 | −0.80 | 53/64 |
| TOI-1266 | 22 | 13,635 | 18 | +66.8 | +0.83 | 14/64 |
| TOI-904 | 27 | 14,104 | 7 | +440.9 | +2.88 | 2/64 |
| TOI-904 | 38 | 17,006 | 10 | −150.1 | −0.71 | 45/64 |

Positive depth denotes dimming. Contrast measures the median event depth relative to scatter between measurable events. Rank 1 is the largest dimming statistic. All four sectors had enough windows to evaluate the clock. Every phase shift had at least three measurable windows in each sector.

Each control moved the epoch by a fixed fraction of the period and measured the same transit windows on the same photometry. The joint statistic sums the two sector medians. TOI-1266 had **+6.5 ppm** jointly and ranked **30/64** (46.9% of offsets were at least as deep). TOI-904 had **+290.8 ppm**, ranked **9/64** (14.1%), and fell short of the required contrast of 3 in both sectors. The apparent transit in sector 27 alone came close to the contrast threshold and ranked second, but combining it with the independent sector did not support the forecast. The phase controls share observations and overlap, so the ranks are descriptive and do not measure a calibrated false-alarm probability.

The test addresses the two exact linear clocks under the original photometric treatment. It leaves the cause of the sector 27 dip unresolved, with timing drift, other periods and weaker signals outside the scope. Neither signal has evidence for a repeating transit or planet at its tested clock.

![Measured sector and joint phase controls](phase-controls.png)

## Reproduce

The [receipts](receipts.json) store the verified FITS identities, archive URLs and checksums. The [results](results.json) contain every phase window's signed depths, contrasts and counts. With the frozen products in the local cache, use:

~~~sh
python -m science.multiplanet.archival_weak_repeat evaluate
MPLBACKEND=Agg python -m science.multiplanet.archival_weak_repeat_figure
shasum -a 256 -c reports/phase6/archival-weak-repeat/replay.sha256
shasum -a 256 -c reports/phase6/archival-pilot/replay.sha256
~~~

The offline result replay matched byte for byte. The original pilot and sensitivity files passed their recorded checksums. The test suite reported 30 passed and one deselected.
