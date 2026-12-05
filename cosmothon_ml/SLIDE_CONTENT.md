# Seven-slide recommendations for Cosmothon

Use the organizer template once eligibility is clarified. These are draft content recommendations. Credit NASA, TESS/SPOC and MAST on the slides where their data appears.

| Official heading | Recommended message | Evidence asset |
|---|---|---|
| COSMOTHON 2026 | **ExoHunter ML · Transparent vetting for TESS transit signals.** Introduce the independently runnable module and identify the earlier ExoHunter research as prior work. | Crop from the case explorer |
| The problem | Follow-up time is limited. A repeating dip can come from a planet, binary or instrumental effect. Vetting asks which already-triggered signals merit further checks. | `heldout-cases.png` |
| Our solution | A laptop CPU model scores real two-minute SPOC light curves and reports the contributions and missing evidence. Walk through one confirmed case and one high-scoring false alarm. | `heldout-confirmed.jpg` and `heldout-error.jpg` |
| How it works | Fold by supplied TOI ephemeris, extract 11 photometric features, fit transformations on 83 training hosts, select on 29 validation hosts, and test on 30 unseen hosts. | `ml-architecture.svg` and `host-splits.svg` |
| Tech stack | Python, Astropy, NumPy, SciPy, scikit-learn and an offline HTML viewer. Show the three fitted models and the frozen logistic checkpoint. Disclose AI-assisted implementation and review. | Standalone README and checkpoint |
| Impact | All 10 confirmed cases flagged, with 10 false flags among 20 negatives. The rule’s AP was 0.745 versus 0.493 for the selected model. Explain what this comparison tells us about the limits of the pilot. | `model-comparison.svg` and `confusion-matrix.svg` |
| Conclusion | The experiment established a reproducible vetting workflow. The next scientific question is whether it adds value on a larger prospective cohort with original trigger clocks and pixel checks. Supply the independent code link and prior-work disclosure. | `precision-recall.svg` or a reproducibility link |

## Suggested disclosure

“The earlier ExoHunter transit-search pipeline, archival experiments and evidence package are prior research. The new standalone ML module and this evaluation were developed 5 December 2026 with AI coding assistance. Training used public NASA Exoplanet Archive and MAST TESS/SPOC data. This is a pilot classification benchmark with supplied ephemerides. Organizer confirmation of project eligibility and the applicable AI-assistance rules is pending.”
