# Predicting repeats in a fresh multi-planet cohort

Ten multi-planet hosts were selected using identities and observation coverage before opening the light curves. We published all ten two-sector periods and epochs on GitHub before downloading any of the 19 reserved observations. Three of ten refined clocks passed in the primary test, compared with two of ten single-sector clocks. The only new primary pass was attributed to the companion TOI-1130 c. This experiment measures how well the strongest blind peak predicts later dimming. Selecting planet b by name at design time does not force the blind peak to come from b.

| Host | Training sectors | First test sector | Seed → refined | Latest additional sector | Seed → refined |
|---|---|---:|---|---:|---|
| AU Mic | 1, 27 | 95 | Below → below | — | — |
| HD 63433 | 20, 44 | 45 | Insufficient → insufficient | 72 | Below → below |
| HD 63935 | 7, 34 | 71 | Below → insufficient | 88 | Insufficient → pass |
| HD 260655 | 43, 44 | 45 | Pass → pass | 72 | Below → pass |
| TOI-1130 | 27, 67 | 94 | Insufficient → pass | 104 | Insufficient → pass |
| TOI-1238 | 14, 15 | 21 | Pass → pass | 76 | Below → below |
| TOI-1749 | 14, 15 | 16 | Below → below | 86 | Below → below |
| TOI-2096 | 14, 20 | 21 | Below → below | 60 | Below → below |
| TOI-2076 | 16, 23 | 50 | Insufficient → insufficient | 77 | Insufficient → insufficient |
| TOI-451 | 4, 5 | 31 | Below → below | 107 | Below → below |

![Repeat outcomes by host, clock and sector](holdouts.png)

## What changed

On the primary test one host gained a pass, none lost a pass, two passed with both clocks and seven passed with neither. This is one discordant pair across ten hosts, insufficient evidence for a general improvement. On the secondary test the refined clocks passed for HD 63935, HD 260655 and TOI-1130 (3/9); the seeds passed for none. AU Mic had only three eligible sectors. The primary and secondary observations share clocks and hosts. Combining them into a single success rate would count some hosts twice.

Published references were fetched after saving the repeat results. TOI-1130's blind clock at 8.33952 days refined to 8.34952 days and agreed with the period and phase of TOI-1130 c. There were three measurable events in each of its two holdouts. The other three hosts with any positive refined repeat (HD 63935, HD 260655 and TOI-1238) lacked eligible BJD-TDB timing rows for their designated targets. Their signals remain unclassified under the frozen attribution rule. No refined peak met the rule for b; only six of ten hosts had an eligible b clock. Missing timing metadata cannot establish that a signal is unrelated to a known planet. [All source rows and comparisons](attribution.json)

## Experimental scope

The cohort came from a fixed ordered pool, requiring multiple confirmed transiting planets and at least three 120-second SPOC sectors. This purposive selection favors repeatedly observed systems. Unlike the earlier three-host exercise, these hosts were new to the project and were selected without requiring a successful prior recovery. Training used the strongest unmasked BLS peak in the first sector even at low score. Its period, grid spacing and width seeded the existing two-sector estimator. TOI-1749 and TOI-451 reached a refinement search boundary; those fits were retained. Stellar variability, aliases, stronger companions and sparse event coverage can affect the result. The data here do not assign a unique cause to each miss.

The unchanged repeat screen required at least three locally measurable events and depth contrast ≥3. “Insufficient” means the contrast could not be estimated under the frozen rule. This statistic assumes independent event depths and has no calibrated false-alarm probability. No published planet or companion timing parameters entered training or holdout scoring. These are previously unopened archival observations for this project; they were already publicly available. The previous discovery gate remains unchanged.

[Selection protocol](../../../experiments/phase6/fresh/PROTOCOL.md) · [Screened pool and assigned sectors](../../../experiments/phase6/fresh/manifest.json) · [Fitted clocks](clocks.json) · [All event depths](evaluation.json) · [Per-host periods and missing references](hosts.csv) · [Reproduction instructions](REPLAY.md)
