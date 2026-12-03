# Prior work and scope of the experiment

| System or study | Established result | Implication for ExoHunter |
|---|---|---|
| [Hippke & Heller, TLS](https://doi.org/10.1051/0004-6361/201834672) | A transit-shaped template accounts for ingress and limb darkening. Their iterative K2 TRAPPIST-1 demonstration retrieved six planets. | TLS and iterative multi-planet recovery are established baselines. Our ten-minute TLS binning and assumed stellar properties limit comparisons with two-minute BLS. |
| [SHERLOCK TESS search](https://doi.org/10.1051/0004-6361/202243554) | Multiple detrending windows, transit-template search and repeated masking already operate on archival TESS data. | Prior art covers both iterative masking and archival searches. The fixed host-level comparison is the research question here. |
| [Schmitt et al., lost planets](https://arxiv.org/abs/1703.09229) | Measured loss of transit opportunities from Kepler masks, and examined transit-subtracted data for additional signals. | Track lost in-transit cadences explicitly. A fitted box leaves ingress/egress residuals, and overlapping signals can bias its fitted depth. |
| [Zink et al., multiplicity and incompleteness](https://academic.oup.com/mnras/article/483/4/4479/5256653) | Detection efficiency depends on search order in Kepler multi-planet systems. | Retain ranks and count systems individually. This small TESS sample cannot estimate occurrence rates. |
| [Dragomir et al., TESS ephemerides](https://doi.org/10.3847/1538-3881/ab845d) | Uncertainty in transit time grows as periods are propagated. | Widen companion masks using published parameter errors. A linear clock and a grid-resolution sensitivity cannot capture transit timing variations. |
| [Wōtan](https://arxiv.org/abs/1906.00966) | Benchmarks robust stellar trends and discusses boundary conditions. | Use the existing segment-wise biweight implementation; it is a method comparison rather than an exact Wōtan reproduction. |
| [NASA ExoMiner and ExoMiner++](https://github.com/nasa/ExoMiner) | Learned classifiers vet threshold-crossing events, including TESS two-minute products. | Classification operates after signal selection. ExoHunter uses statistical period searches and records AI's role in implementation. |
| [RAVEN](https://doi.org/10.1093/rasti/rzag080) | Models planet and false-positive hypotheses using simulation-trained classifiers and a Bayesian framework. | A high search score or a repeat event alone cannot provide a validation probability. |

The specific empirical question is how a published-companion mask trades lost target coverage against reduced competition for the strongest peak on a fixed group of TESS hosts. The selection, first-sector baseline, imperfect clocks and small number of independent hosts limit its scope.
