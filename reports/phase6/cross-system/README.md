# Does the TOI-1130 timing result transfer to other systems?

The clear advantage of the linear clock in TOI-1130 sector 104 did not recur in the one other system that met the blind comparison rules. In HD 260655 sector 72, the linear clock missed three measured transit centers by 44.85 minutes on average, and the sinusoidal clock missed them by 43.93 minutes. The difference was less than one two-minute TESS cadence. Neither forecast passed the photometric repeat screen.

Ten systems contributed 30 training sectors and 13 later sectors. Each host's first three sectors in the frozen cache formed its training set. We committed the sample and rules before fitting and the clock coefficients before scoring later observations. The later photometry had been used in prior archival work, so this is a retrospective forecasting exercise. No published planetary periods, epochs or companion masks entered the comparison. [Protocol and complete product manifest](../../../experiments/phase6/cross-system)

## Blind comparison

Each sector had an independent broad period search. We masked the strongest signal and measured the residual signal. Both peaks had to remain consistent and each training sector needed at least two usable residual transit centers. Only HD 260655 qualified. Its three independent residual periods were 5.705, 5.701 and 5.708 days. Both models selected four and five orbits across the adjacent training gaps. One evaluable host cannot establish a population-level preference.

Nine hosts failed the primary training requirements.

- HD 63935 and TOI-1238 had inconsistent blind periods. HD 63433, TOI-2076 and TOI-776 also had fewer than two usable centers in at least one training sector.
- At TOI-1749 (sectors 14 and 15), TOI-2096 (14), TOI-451 (4) and TOI-561 (45), the first-pass period was 0.35–0.445 days with a six-hour fitted duration. The inherited mask extends one fitted duration on either side of each center. Its 12-hour span covered the entire fitted cycle, leaving zero samples for the residual search.

The missing training fits account for every unscored primary sector. These outcomes measure the limits of this extraction procedure and do not imply an absence of transits.

## Period-guided comparison

The secondary method searched within 2% of each host's first-sector photometric periods and fitted the epoch afresh in every sector. Four hosts supplied six test sectors. The table gives mean absolute timing error in minutes. Each sector receives equal weight within a host. Event counts are accepted timing measurements in each sector.

| Host | Test sector(s) | Timed events | Linear | Sinusoidal |
|---|---|---:|---:|---:|
| HD 260655 | 72 | 3 | 51.90 | 49.33 |
| HD 63935 | 88 | 25 | 153.20 | 150.46 |
| TOI-1238 | 76 | 17 | 153.93 | 154.29 |
| TOI-776 | 90, 100, 101 | 21, 18, 13 | 165.12 | 169.69 |

Each clock had lower host-average error in two systems. At TOI-776 the linear clock had lower error in sectors 90 and 100 and the sinusoid had lower error in 101. Neither clock passed the contrast threshold in any of the six scored sectors. HD 260655 appears in both comparisons using the same photometry. The guided arm cannot independently confirm the residual period because that period constrained its search. Weak or unrelated dips can yield a fitted center. The event counts therefore give measurement coverage, not independent planetary confirmations.

The clocks forecast residual dips of unknown identity. For HD 260655 the stronger photometric period was about 2.77 days and the residual period about 5.70 days. Their ordering reverses the inner-residual, outer-companion interpretation used to motivate the TOI-1130 modulation frequency. We retained the fixed model across the cohort, so the sinusoid here is an empirical comparator. These data cannot determine whether a system-specific dynamical model would forecast better.

## Evidence and offline replay

The [host table](hosts.csv) includes all exclusions. Each host directory has a training record with sector peaks, accepted and rejected events, and model selection results. Its test record contains measured timings, nearest forecasts, signed residuals in minutes, individual depths and contrast scores. A reported zero passes for an unscored host reflects zero tested clocks. The [code](../../../science/multiplanet/cross_system.py) uses the original two-pass center extraction and near-resonant timing fit.

From the repository root in the project environment, the following commands use cached products and verify the output. On a fresh checkout, the manifest supplies the product identity, expected digest and cache path for each input; the project's science.data_access.tess.fetch function retrieves the public products into those paths.

~~~sh
python -m science.multiplanet.cross_system train
python -m science.multiplanet.cross_system test
shasum -a 256 -c reports/phase6/cross-system/replay.sha256
python -m pytest -q
~~~

A full offline replay reproduced all 21 result files byte for byte. An independent calculation from the sealed coefficients reproduced every scored nearest-center assignment and mean absolute error. All ten checksums from the preceding TOI-1130 cycle-count and timing-model studies verified. The repository suite recorded 26 passed and one deselected.
