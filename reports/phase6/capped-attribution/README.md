# What produced the capped-mask residual signals?

The saved period-guided signals in TOI-1749 and TOI-2096 remain unclassified. Both have periods close to integer divisions of published orbits. Neither matches a known planet at its orbital period, and removing predicted planet transits or the surviving parts of the fitted primary dips leaves a positive residual box depth in all eight sectors. The later measurements support a failure of consistent dimming at the scheduled times. A unique astrophysical or instrumental cause cannot be assigned from these data.

## Known planets and harmonics

We compared the saved peaks with all five confirmed planets in the two systems. We used the ExoFOP period, epoch and duration solution listed by the Archive for TOI-1749 and the Pozuelos et al. solution for TOI-2096. For TOI-1749 the catalogue gives BJD without an explicit time scale; the audit approximates it as BJD TDB. The windows include twice the propagated ephemeris uncertainty and the nominal half-duration. They omit period–epoch covariance, duration uncertainty and possible timing variations. [TOI-1749 catalogue](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-1749) · [TOI-2096 catalogue](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-2096) · [Pozuelos et al.](https://doi.org/10.1051/0004-6361/202245440)

| Host | Saved guided residual periods | Period coincidences within 2% | Accepted centers inside any known-planet window |
|---|---|---|---|
| TOI-1749 | 0.4693–0.4734 d | b/5 and d/19 in all four sectors | 4/43 (three c, one b) |
| TOI-2096 | 0.3531–0.3597 d | c/18 in all four sectors; b/9 in sector 14 only | 1/58 (c) |

For example, sector 60 lies just 0.13% from TOI-2096 c's period divided by 18, yet zero of its seven accepted centers fell in either known planet's predicted transit window. Many integer divisions were tested, and the later period search was constrained to within 2% of the first-sector residual period. The four period coincidences for a host are therefore dependent. A harmonic can itself predict many empty transits. To test whether the known events actually supplied the dip, we also removed their cadences at the saved residual phase. Sector 60's depth went from 1,037 to 1,019 ppm. Sector 86 of TOI-1749 went from 320 to 301 ppm. Positive depths survived this excision in all six training sectors as well. [Every tested period ratio](periods.csv) · [Event-level overlaps](events.csv)

## Did the width cap leave part of the first dip behind?

We compared the mean flux outside and inside the saved residual transit box. We repeated the measurement after removing surviving samples inside the first-pass BLS transit box. This test holds the residual period and phase fixed. The box describes the fitted primary signal; stellar variations or instrumental features can extend beyond it.

- In TOI-1749, removing the primary wings increased the residual depths from 421, 352 and 284 ppm to 575, 537 and 358 ppm in training sectors 14, 15 and 16. Sector 86 had no surviving primary-wing samples and still had a 320 ppm residual.
- In TOI-2096, excision changed the three training depths from 889, 567 and 571 ppm to 711, 711 and 486 ppm. In sector 60 it increased the depth from 1,037 to 1,630 ppm. Primary-wing samples made up 51.6% of the residual in-box samples there and 50.9% of all retained samples.

These fixed-box measurements show that the fitted primary wings alone cannot account for the measured depth. They average the same data used to select the local box, so a positive depth can survive even for noise. Removing phase-selected cadences also changes sampling. The raw depths are distinct from repeat-screen depths, which use local sidebands, separate events and original unmasked flux. [Counts, flux depths and input checksums](audit.json)

## Why the repeats missed

| Later sector | Clock | Accepted centers inside forecast half-duration | Measurable forecast windows | Median dimming (ppm) | Contrast (pass ≥3) |
|---|---|---:|---:|---:|---:|
| TOI-1749, 86 | Linear | 10/12 | 38 | 179 | 1.33 |
| | Sinusoidal | 7/12 | 41 | −152 | −1.01 |
| TOI-2096, 60 | Linear | 5/7 | 47 | 42 | 0.10 |
| | Sinusoidal | 5/7 | 45 | 769 | 2.17 |

These windows are broad: their half-durations are 161 and 170 minutes, respectively. A substantial fraction of the locally selected centers overlapped a forecast, while the full set of scheduled events showed weak or inconsistent dimming. Sector 86's *own* fitted period and epoch gave contrast −0.51 across 39 measurable windows with the same training width. Sector 60's gave 2.17 across 47. Allowing local phase and period to change consequently did not rescue either repeat. Timing error affected some windows; a simple clock correction to the local solution was insufficient. The 2.17 result still allows a weak underlying signal. The small selected sample cannot distinguish noise, variability, other aliases or residual systematics.

## Replay

From the repository root with the Phase 6 environment and cached light curves:

~~~sh
python -m science.multiplanet.capped_attribution
shasum -a 256 -c reports/phase6/capped-attribution/replay.sha256
shasum -a 256 -c reports/phase6/capped-mask/replay.sha256
python -m pytest -q
~~~

All three audit outputs reproduced byte for byte. All ten frozen capped-mask output checksums verified. The repository suite recorded 28 passed and one deselected. [Audit protocol and catalogue inputs](../../../experiments/phase6/capped-attribution)
