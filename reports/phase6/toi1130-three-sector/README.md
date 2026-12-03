# TOI-1130 b timing forecast after adding sector 94

The linear clock predicted five independently measured sector 104 transit centers with a mean absolute error of 5.6 minutes. The sinusoidal timing-variation model averaged 138.8 minutes. Both used the same twelve training centers, four each from sectors 27, 67 and 94. Neither fit used published clocks. The forecasts were saved before scoring. The project had previously examined sector 104, so this comparison is retrospective.

| Model | Orbit counts across the two gaps | Training leave-one-event-out RMS, min | Sector 104 mean absolute error, min | Repeat contrast across six measurable windows |
|---|---|---:|---:|---:|
| Linear | 267, 180 | 73.1 | 5.6 | 9.88, passed |
| Linear plus sinusoid | 264, 178 | 77.6 | 138.8 | −0.26, below threshold |

Signed offsets in minutes are observed time minus forecast. The five linear offsets were +0.2, −0.9, −7.1, −10.2 and −9.3. The five sinusoidal offsets were −277.9, −214.3, −108.8, −66.2 and −27.1. The separate repeat screen tested flux in all measurable forecast windows, including one without a usable independent center fit. Its threshold was contrast ≥3 with at least three usable windows.

## Why the third sector matters

The two-sector fits had preferred 268 orbits across the first gap for the linear model and 265 for the sinusoid. Adding the four sector 94 timings gives a third set of events against which to check those integer counts. The three-sector linear model selected 267 orbits across the first gap and 180 across the second, giving a fitted period of 4.078929 days. Its sector 104 error fell from 59.6 to 5.6 minutes. The modulated forecast also improved from 254.4 to 138.8 minutes. The three-sector comparison used a common leave-one-event-out selection rule for both models. The earlier linear study ranked fits by training RMS. These historical comparisons also span a shorter extrapolation interval once sector 94 is available.

For each model we tested 81 possible pairs of gap counts. All linear fits and 76 sinusoidal fits met the monotonicity rule across the full and leave-one-out fits. The sinusoid’s preferred first count reached the lower edge of the prespecified grid. Its fitted amplitude was about 35 hours, showing how far the timing curve can swing between short clusters of observations. The selected models also use different orbit counts, so the performance gap reflects the complete fit and selection procedure. A good sector 104 forecast alone cannot settle the physical orbit count or establish that the underlying orbit has a constant period. All five test transits belong to one sector of one system.

## Evidence and replay

The [protocol](../../../experiments/phase6/toi1130-three-sector/PROTOCOL.md) fixes the data split, model rules, search range and endpoints. The [training record](training.json) contains the measured centers, scores and coefficients for every count pair. The [sealed forecasts](forecasts.csv) give predicted transit times in BTJD (BJD TDB minus 2457000). The [sector 104 measurements](sector104.json) pair observed and predicted times and record every measured depth.

From the repository root, with the Phase 6 environment and cached FITS products:

~~~sh
python -m science.multiplanet.toi1130_three_sector train
python -m science.multiplanet.toi1130_three_sector test
shasum -a 256 -c reports/phase6/toi1130-three-sector/replay.sha256
~~~

Offline replay reproduced all three outputs byte for byte, and sector 94 extraction matched the archived event measurements exactly. All seven prior cycle-count and modulation checksums verified. The test suite recorded 24 passed and one deselected.
