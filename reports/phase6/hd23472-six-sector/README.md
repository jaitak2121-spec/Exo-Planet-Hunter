# HD 23472 six-sector ephemeris refit

**The six-sector clock did not recover the 6.556-day repeat.** Its predicted phase showed 8.3 ppm of median dimming across eight qualifying later sectors and ranked 49th among 128 phases. The repeat screen required a rank in the top 5%, dimming in a majority of qualifying sectors, and contrast of at least 1 in two sectors. The new fit met the majority condition and reached contrast 1 in one sector.

## Training and forecast

Only sectors 1–4, 11 and 29 supplied flux to the fit. A local grid fitted one linear period and epoch, kept the 1.75-hour duration fixed, and used the same masked two-minute SPOC PDCSAP photometry as the previous experiments. The six-sector fit chose a period of **6.556477486 days** and epoch **1328.670270230 BTJD**, about 54 seconds longer per orbit than the original. The fitted shifts were −15 minutes in sector 1 and +90 minutes in sector 29, both inside the predefined search bounds. The six training sectors supplied 4, 4, 2, 2, 3 and 3 measurable events, respectively. Sector 29 showed net brightening even at the selected training clock. [Frozen protocol](../../../experiments/phase6/hd23472-six-sector/PROTOCOL.md) · [MAST TESS products](https://archive.stsci.edu/missions-and-data/tess/data-products)

The new prediction shifts about 94 minutes later in sector 30 and 344 minutes later in sector 97. Depending on which single training sector was omitted, the sector 97 shift ranged from about 49 minutes earlier to 344 minutes later than the original. This shows sensitivity to the training sample and carries no assigned confidence level. [Training and omission fits](training.json) · [Full grid](grid.csv)

## Later-sector comparison

All three clocks used sectors 30, 31, 34, 64, 68, 69 and 95–97. Eligibility at each phase depends on each clock's coverage. Negative signed depth denotes net brightening.

| Clock | Qualifying sectors | Usable events in those sectors | Median signed depth | Phase rank | Sectors with contrast ≥1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 9 | 32 | −27.6 ppm | 99/128 | 2 |
| Three-sector refit | 4 | 13 | −32.6 ppm | 102/123 | 0 |
| Six-sector refit | 8 | 31 | +8.3 ppm | 49/128 | 1 |

Sector 69 was the only qualifying sector above contrast 1 at the six-sector clock, with 78.3 ppm of dimming. Sector 68 supplied only two usable events and remained below the eligibility minimum. The rank and sector contrasts give no support for the tested linear timing correction as an explanation for the missed repeat. The comparison is retrospective because those later data were scored previously at the original and three-sector clocks. The six-sector forecast was sealed before scoring the same data at that new clock. [Per-sector results and phase controls](evaluation.json) · [Original frozen repeat](../hd23472-frozen-repeat/README.md) · [Prior timing fit](../hd23472-timing/README.md)

## Replay

Use the manifest-pinned products in the [original weak follow-up](../residual-search-weak/README.md), [discovery search](../residual-search-expanded/README.md) and [frozen nine-sector test](../hd23472-frozen-repeat/README.md). The evaluator reproduces both archived clocks before writing the new results.

```sh
python -m science.multiplanet.hd23472_six_sector fit
python -m science.multiplanet.hd23472_six_sector evaluate
shasum -a 256 -c reports/phase6/hd23472-six-sector/replay.sha256
```
