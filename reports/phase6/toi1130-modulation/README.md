# Does a training-only timing modulation predict TOI-1130 b?

The sinusoidal clock selected using sectors 27 and 67 increased the mean absolute forecast error in both later sectors. The original linear clock also missed the repeat threshold in both. This is a retrospective comparison on previously examined sectors.

| Sector | Independently measured centers | Frozen linear, 268 cycles (min) | Selected sinusoid, 265 cycles (min) | Sinusoid at fixed 268 cycles (min) |
|---|---:|---:|---:|---:|
| 94 | 4 | 1672.8 | 2107.9 | 1746.6 |
| 104 | 5 | 59.6 | 254.4 | 52.7 |

Each entry measures the average absolute distance to the nearest scheduled transit. This measures whether forecasts land near the dips, even if the absolute orbit number is wrong. In sector 104 the sinusoid at 268 cycles gained seven minutes on average, but lost 74 minutes in sector 94. At 265 cycles the corresponding linear errors were 1896.8 and 456.5 minutes. Switching on the sinusoid at that count also had opposite effects across sectors. None of the nine modulated schedules passed the photometric repeat screen in either sector. The selected model had five measurable forecast windows in each, with contrast scores of −0.59 and −1.43 (threshold 3). Measurable forecast windows and independently timed transits are separate samples.

## What the model learned

We used the strongest signal in each training sector as the outer companion proxy and the residual transit times as the inner signal. We modeled timing offsets with one sine wave whose frequency came from how far the two photometric periods lay from a 2:1 ratio. For each possible count, we fitted the linear trend, amplitude and phase with a fixed penalty on amplitude. The lowest leave-one-event-out timing error selected 265 orbits, a roughly 277-day modulation and a 641-minute amplitude. The 2.15-minute training cross-validation error measures interpolation among four transits per sector with fixed frequency and cycle labels. Every omitted event still has neighbors from its own sector. It gives no independent measure of long-baseline accuracy.

Eight timings in two clusters provide little leverage on the shape of a timing wave over the intervening years. Different assumed orbit counts also change the inferred modulation frequency. The later errors show the risk of extrapolating this empirical model. There are too few independent sectors to estimate general performance or calibrate prediction intervals. The earlier [published-model audit](../toi1130-ttv/README.md) addressed physical timing variations with external data. Here the question is how much forecasting power the two training sectors alone provide.

## Reproduction

The [protocol](../../../experiments/phase6/toi1130-modulation/PROTOCOL.md) preceded fitting. The [training fits](fit.json) and [five-year forecasts in BTJD](predictions.csv) were committed before scoring. The [evaluation](evaluation.json) contains every sector/count pairing, signed timing errors per transit, forecast centers, and individual measurable depths. Inputs are the [frozen cycle experiment](../toi1130-cycles/README.md) and its two cached later-sector FITS products. Run from the repository root in the project environment.

~~~sh
python -m science.multiplanet.toi1130_modulation train
python -m science.multiplanet.toi1130_modulation test
shasum -a 256 -c reports/phase6/toi1130-modulation/replay.sha256
shasum -a 256 -c reports/phase6/toi1130-cycles/replay.sha256
~~~

Offline replay reproduced all three new outputs byte for byte. The four frozen baseline checksums also verified. The repository test suite recorded 24 passed and one deselected.
