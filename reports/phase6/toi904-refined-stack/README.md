# TOI-904 eight-sector stack at the refined clock

**The saved three-sector clock did not recover a coherent repeat.** The stack changed from **59.9 ppm of brightening** at the original clock to **8.2 ppm of dimming** at the refined clock. The refined phase ranked **26th of 64** against common phase shifts and did not pass the repeat criteria.

We used the previously sealed best linear clock trained only on sectors 12, 13 and 27. Its period was **2.5429867431204825 days**, its epoch **BTJD 1631.4801621527577** and its width **45 minutes**. We applied it to exactly the same eight two-minute SPOC observations used for the original stack. No period or phase was selected using the eight sectors. This is a retrospective evaluation because their results at the original clock were already available. [Frozen protocol](../../../experiments/phase6/toi904-refined-stack/PROTOCOL.md) · [Earlier training run](../toi904-timing/README.md)

| Clock | Transit windows | Sectors with dimming | Sector-balanced depth (ppm) | 95% sector-resampling interval (ppm) | Common phase rank | Independent phase tail fraction |
|---|---:|---:|---:|---:|---:|---:|
| Original | 64 | 4/8 | −59.9 | −227.3 to +106.1 | 56/64 | 0.8158 |
| Refined | 64 | 5/8 | +8.2 | −108.1 to +129.3 | 26/64 | 0.4268 |

Both analyses retained the same cadences. The 64 forecast windows were usable at each clock's zero phase, although they sampled different times. Phase ranks compare the equal-sector mean of median event depths against 63 shifted phases. The independent control uses the same 9,999 seeded schedules as the previous run. Control ranks and intervals are descriptive because sectors are few and the shifts share photometry. [Original stack](../toi904-stack/README.md)

| Sector | Refined forecast shift (minutes) | Original depth (ppm) | Refined depth (ppm) |
|---|---:|---:|---:|
| 39 | −10.9 | −205.3 | −125.5 |
| 61 | −19.7 | +291.8 | +140.9 |
| 65 | −21.3 | +96.5 | +49.3 |
| 66 | −21.7 | +52.6 | +68.5 |
| 67 | −22.1 | +192.2 | +9.6 |
| 88 | −30.5 | −204.6 | −94.2 |
| 93 | −32.5 | −460.3 | +311.0 |
| 94 | −32.9 | −242.2 | −294.2 |

The refined minus original change was **+68.1 ppm**, with a paired sector-resampling interval of **−88.4 to +290.8 ppm**. The change was sensitive to sector 93. Omitting that sector gave 35.1 ppm of brightening at the refined clock. The stack still provides no evidence of a coherent transit at the tested clock. Other timing models and the origin of the isolated sector 27 dip remain unresolved.

![Paired sector depths and common phase controls](phase-comparison.png)

## Verification

Offline replay reproduced the original stack and its 512 sector-phase measurements exactly, then regenerated the refined JSON and CSV byte for byte. The frozen clock and original stack checksums passed. The test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_refined_stack
MPLBACKEND=Agg python -m science.multiplanet.toi904_refined_stack_figure
shasum -a 256 -c reports/phase6/toi904-refined-stack/replay.sha256
~~~

[Results and provenance](results.json) · [Refined phase measurements](sector-phases.csv)
