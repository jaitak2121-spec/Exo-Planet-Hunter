# Blind known-planet benchmark

## Design

The frozen sample contains 16 different confirmed transiting systems observed at 120-second cadence with TESS SPOC. Exact products were selected from MAST inventories before any Phase 3 detections. Each system was searched in one sector with each of four locked preprocessing methods. The code saved the highest-likelihood BLS peak and event coverage before requesting NASA reference periods or epochs. All 16 products were retained. [Target manifest](../../experiments/phase3/targets.json) · [Protocol](../../experiments/phase3/PROTOCOL.md) · [Frozen hashes](../../experiments/phase3/freeze.json)

The sample covers TESS magnitudes 4.63–11.92. Reference periods range from 0.463 to 37.42 days. Where the supplemental rows report a depth, values span 263–20,770 ppm. Retained sampling coverage was 80.3–92.8% of the nominal cadence grid, the largest gap per target ranged from 1.13 to 2.73 d, and the robust point-scatter estimates span 111–3,213 ppm. The sample was intentionally assembled to exercise diverse failure modes.

## Results

| Method | Default-row period match | Full match with default row | Full match with supplemental ephemerides |
| --- | ---: | ---: | ---: |
| Nearest | 9/16 | 1/16 | 9/16 |
| Reflected | 10/16 | 1/16 | 10/16 |
| Truncated | 9/16 | 1/16 | 9/16 |
| Biweight | 10/16 | 1/16 | 10/16 |

The primary default-row test could evaluate epochs for three targets. Thirteen default rows gave an unspecified BJD scale, HJD-UTC, or a missing epoch. The absence of a verified epoch does not establish a recovery failure. The separately specified sensitivity analysis selected the most recent same-TIC NASA alternative with an explicit BJD-TDB epoch for those 13 targets. A lower-level period match uses only the ±0.5% criterion. A full match additionally requires the epoch, overlap, observed events and score criteria from the protocol. [Default rows and comparisons](catalogue/observations.csv) · [Supplemental selection rule](../../experiments/phase3/SUPPLEMENTAL_EPHEMERIDES.md) · [Supplemental comparisons](supplemental/observations.csv)

![Known-planet benchmark, detected vs. reference periods and recovery fractions with Wilson intervals](figures/known-planet-benchmark.png)

With reflected padding and the supplemental timing references, 10/16 targets met the full criteria (95% Wilson interval 39–82%). Five returned a different period. TOI-700 d was outside the 10-day study grid and only one predicted window had five valid observations. The 10 in-scope matches had absolute epoch residuals between 0.17 and 7.89 min. The figures and counts include TOI-700 d in the all-target denominator.

| Target | Reference (d) | Highest BLS peak (d) | Covered expected windows | Reflected outcome |
| --- | ---: | ---: | ---: | --- |
| HD 15337 b | 4.75642 | 4.75980 | 4 | Recovered |
| HD 21749 c | 7.78979 | 7.89193 | 3 | Period outside tolerance |
| HD 219134 b | 3.09293 | 3.09393 | 8 | Recovered |
| L 98-59 b | 2.25312 | 3.69206 | 11 | Different period |
| LHS 3844 b | 0.46293 | 0.46291 | 57 | Recovered |
| LTT 1445 A b | 5.35876 | 1.39194 | 4 | Different period |
| TOI-178 b | 1.91456 | 6.55525 | 13 | Different period |
| TOI-270 b | 3.36016 | 5.65698 | 6 | Different period |
| TOI-700 d | 37.42396 | 8.71143 | 1 | Outside search grid |
| WASP-121 b | 1.27492 | 1.27500 | 18 | Recovered |
| WASP-19 b | 0.78884 | 0.78888 | 29 | Recovered |
| WASP-4 b | 1.33823 | 1.33809 | 18 | Recovered |
| WASP-43 b | 0.81347 | 0.81340 | 26 | Recovered |
| WASP-62 b | 4.41194 | 4.41012 | 6 | Recovered |
| WASP-96 b | 3.42526 | 3.42481 | 7 | Recovered |
| pi Men c | 6.26783 | 6.26625 | 5 | Recovered |

A peak at a different period means the selected candidate missed the designated planet. Its cause remains unadjudicated. A search over multiple peaks or multiple sectors would answer a different question. The recorded one-peak strategy and purposive sample limit generalization. The wall time for all 120 blind analyses of the 30 observations, including control groups, was 20.94 s on the local Apple M2. [Blind JSON records](blind/) · [Acquisition receipts](acquisition.json)
