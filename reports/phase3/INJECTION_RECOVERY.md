# Injection recovery on observed TESS light curves

The development run paired 16 synthetic transits with two field-star backgrounds. Each method recovered 8/16, covering all 5,400 ppm injections. The 200 ppm injections all returned a different primary BLS period. The scale check verified identical injected epochs, parameters, and durations across methods. Six disjoint field-star backgrounds then supported **144 held-out injections and 576 method searches**. The held-out runs completed in 84.47 s on the local Apple M2.

| Method | 200 ppm | 600 ppm | 1,800 ppm | 5,400 ppm | All trials | 95% host-bootstrap interval |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Nearest | 8/36 | 17/36 | 28/36 | 32/36 | 85/144 | 37.5–79.2% |
| Reflected | 6/36 | 23/36 | 29/36 | 32/36 | 90/144 | 39.6–81.9% |
| Truncated | 6/36 | 22/36 | 29/36 | 32/36 | 89/144 | 38.9–81.9% |
| Biweight | 6/36 | 22/36 | 29/36 | 32/36 | 89/144 | 38.9–81.9% |

![Recovery versus depth and actual proximity to the nearest observed gap edge, with host-cluster intervals](figures/injection-recovery-curves.png)

The experiments add exposure-integrated transit signals to delivered PDCSAP before ExoHunter detrending. Timestamps, gaps, reported errors, quality flags and existing additive variability stay attached to the same cadences. Injected periods were 0.72, 2.35 and 5.60 d. Model durations ranged from 1.20 to 4.22 h and background point scatter ranged from about 61 to 1,756 ppm. The occultation geometry ties duration to the period, radius ratio, density and impact parameter. The stars' densities were drawn from templates and the model assumes uniform surface brightness.

![Held-out detection completeness per method and per period-depth cell, with counts](figures/period-depth-completeness.png)

For reflected padding, 53/80 trials with an observed transit center within two hours of a major gap recovered. Beyond 24 hours, 14/25 recovered. Near and far bins differ in which periods and stars can contribute, so those aggregate rates do not isolate a causal gap effect. The paired placement arms yielded 47/72 targeted near an edge and 43/72 targeted in the interior. Periodic repetition can bring additional events close to a gap in either arm. The host-bootstrap intervals are wide with only six independent backgrounds.

The reflected run had 48 incorrect primary periods, five injections with insufficient truth coverage, and one harmonic. The other configurations retained their own failure outcomes, including one biweight fit that aligned with the injection but fell below the score threshold. No uninjected peak independently fulfilled the recovery rule for any injected truth. Even at 5,400 ppm, four trials per method were missed. The rates characterize this pipeline on delivered SPOC products. Pixel-level processing, host selection effects, occurrence rates, and transit populations require a separate design.

[Smoke trial CSV](smoke/trials.csv) · [Held-out CSV](heldout/trials.csv) · [Held-out JSON](heldout/trials.json) · [Cell counts and intervals](injection-rates.csv)
