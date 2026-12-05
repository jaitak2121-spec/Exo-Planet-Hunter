# TOI-904 sector 27 PRF calibration mismatch

**Calibration mismatch changed which star had the higher fit score. At the measured 1.137 e⁻/s PRF depth it did not improve supported source recovery.** Every tested mismatch still yielded **0/63** supported target injections and **2/63** supported neighbour injections. Neither position was supported at the exact frozen phase.

We used the same real sector 27 pixels, 2.543013-day clock, 45-minute width, source locations, companion masks and phase schedules as the [matched-template study](../toi904-sector27-prf-injection/README.md). The only change was to the injected pixel-response shape. We shifted it by up to 0.25 pixel along or across the source separation and rescaled its width by up to 20%. The recovery models continued to use the nominal calibrated templates. The total cutout loss was fixed for the PRF dose. For the 441 ppm aperture-equivalent dose we renormalized the loss in the SPOC aperture to 2.798 e⁻/s after each perturbation. [Frozen protocol](../../../experiments/phase6/toi904-sector27-prf-mismatch/PROTOCOL.md)

| Injected dose and source | Correct higher score, nominal → mismatch range | Correct supported, nominal → mismatch range | Direct star swaps versus nominal |
|---|---:|---:|---:|
| PRF dose · TOI-904 | 35 → 31–38 | 0 → 0 | 0–3 |
| PRF dose · Gaia neighbour | 44 → 35–49 | 2 → 2 | 0–6 |
| Aperture dose · TOI-904 | 54 → 44–56 | 1 → 0–3 | 0–10 |
| Aperture dose · Gaia neighbour | 62 → 56–63 | 24 → 5–42 | 0–6 |

Counts are out of **63 paired shifted-phase schedules per scenario**. A direct swap means that one fit had the higher score under the nominal injection and the other fit had the higher score after perturbation. Changes involving ties are retained in the trial file. A supported assignment must also pass the phase controls and event-resampling check. No scenario supported the wrong source. The 63 uninjected controls also produced zero supported assignments. These schedules reuse one sector, so the observed counts do not estimate independent trial probabilities.

The aperture-equivalent Gaia injections were particularly sensitive to calibration mismatch. Shifting the injection 0.25 pixel away from TOI-904 gave 42 supported assignments. Shifting it toward TOI-904 by the same amount while widening the response by 20% gave only five. At the exact frozen phase, the latter perturbation also switched the raw winner from the injected neighbour to TOI-904. That result still failed the support requirements. At the smaller measured PRF loss, all 12 Gaia-neighbour overlays at the frozen phase still gave TOI-904 the higher raw score. Neither set of overlays supports an origin for the observed dip.

The perturbations are stress tests. Their magnitude and direction are not measured calibration errors for this sector. The fits also compare only the two fixed star positions. The original localization and sector 38 non-recovery remain intact.

![Source recovery under shifted and rescaled injection responses](mismatch-recovery.png)

## Verification

The run checked all **3,328** cadence-level injections against the expected change in their difference images. All **320** paired nominal and uninjected rows reproduced their archived fit statistics and classifications. An offline replay matched the trial, recovery and summary outputs byte for byte. The prior injection, pixel fit and timing checksums passed, and the test suite reported 30 passed and one deselected.

~~~sh
python -m science.multiplanet.toi904_prf_mismatch
MPLBACKEND=Agg python -m science.multiplanet.toi904_prf_mismatch_figure
shasum -a 256 -c reports/phase6/toi904-sector27-prf-mismatch/replay.sha256
~~~

[Scenario totals](recovery.csv) · [Paired trials](trials.csv) · [Frozen-phase overlays and provenance](summary.json)
