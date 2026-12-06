# TOI-237 c sector 69 photometry and window noise

**The dip survives in SAP and PDCSAP at the frozen joint-fit clock. Removing the two noisiest windows did not restore repeat-level contrast.** The matched medians were 946 ppm and 1,192 ppm across ten covered windows.

We kept the 1.7448622742234527-day period, BTJD epoch 1367.8018512433875 and one-hour window. Each flux product used the same reflected preprocessing independently. SAP and PDCSAP shared 15,036 good cadences, of which 304 were removed by the known-b mask. The 64 native PDCSAP scores reproduced the original sector 69 test exactly. [Frozen protocol](../../../experiments/phase6/toi237-sector69-flux/PROTOCOL.md) · [Original joint timing check](../toi237-joint-timing/README.md)

| Treatment | Flux product | Usable windows | Median dimming (ppm) | Window-to-window scatter (ppm) | Contrast | Rank out of 64 phases |
|---|---|---:|---:|---:|---:|---:|
| All usable windows | SAP | 10 | 946 | 2,863 | 0.83 | 4 |
| All usable windows | PDCSAP | 10 | 1,192 | 2,827 | 1.06 | 5 |
| Two largest sideband scatters omitted | SAP | 8 | 667 | 2,525 | 0.60 | 5 |
| Two largest sideband scatters omitted | PDCSAP | 8 | 1,162 | 2,482 | 1.06 | 4 |

Eight windows dimmed and two brightened in both products. Individual signed measurements ranged from −2,435 to +6,811 ppm in SAP and −2,559 to +6,808 ppm in PDCSAP. Sideband scatter was measured independently of the in-window depth. The largest pooled sideband scatter occurred at cycle 1046, which also had only 21 post-event sideband cadences versus 41 pre-event cadences. That window and cycle 1042 were omitted by the diagnostic filter. The filter selected the two noisiest windows separately at each shifted phase using the same two-product rule. Rank 1 means the largest apparent dimming. The phase ranks are descriptive because they share photometry.

The diagnostic reduced window-to-window scatter by about 12% in each product. Contrast barely changed in PDCSAP and decreased in SAP. Omitting any single event gave a best contrast of **1.08 in SAP** (cycle 1048 omitted) and **1.22 in PDCSAP** (cycle 1046 omitted), both below the frozen repeat threshold of 3. Window-to-window scatter directly lowers contrast in the original statistic. The audit shows that the low contrast cannot be explained away by removing a single window or the two windows with the noisiest sidebands. It does not identify the instrument or astrophysical cause of the scatter.

SAP and PDCSAP are derived from the same exposures. Their agreement demonstrates that the observed dip survives both processing paths. The original sector 69 non-recovery stands, and the already known planet is unchanged by this test.

## Replay

[Per-event depths and noise diagnostics](windows.csv) · [Measurements and all phase controls](audit.json)

~~~sh
python -m science.multiplanet.toi237_sector69_flux
shasum -a 256 -c reports/phase6/toi237-sector69-flux/replay.sha256
shasum -a 256 -c reports/phase6/toi237-joint-timing/replay.sha256
~~~

Offline replay reproduced the audit JSON and event CSV byte for byte. The original results passed their checksums. The test suite reported 30 passed and one deselected.
