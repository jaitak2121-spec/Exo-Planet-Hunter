# TOI-237 c sector 69 sensitivity at the published depth

The frozen repeat check recovered a 3,140 ppm synthetic transit at 34 of 63 shifted phases in SAP (54.0%) and 31 of 63 in PDCSAP (49.2%). Both products passed at 24 of the same 63 phases (38.1%). Sector 69's original repeat check remains a non-recovery. Its sensitivity was limited even when the test used the injected signal's exact period and epoch.

| Photometry | Injections recovered | Recovered and in top 5% of phase controls | Uninjected phases passing | Median depth added to the measured statistic |
| --- | ---: | ---: | ---: | ---: |
| SAP | 34/63 | 34/63 | 0/63 | 2,520 ppm |
| PDCSAP | 31/63 | 31/63 | 0/63 | 2,379 ppm |

For each trial, the injection used the sealed 1.744862274-day period and shifted the epoch by a fixed fraction of the period. We injected into the calibrated two-minute sector 69 flux before detrending, retaining the original flux variations, sampling and gaps. The uniform-disc model approximated the published 3,140 ppm depth, 0.827 h duration and 0.25 impact parameter. The model averages over the exposure and omits limb darkening. The recovery check used the original one-hour window, known-b transit mask, minimum three measurable windows and contrast threshold of 3. Each trial provided 10–13 measurable windows. We also ranked the depth at the injected phase against 63 shifted phases of that trial's light curve. The runner checks all 64 uninjected phase measurements against the archived photometric audit before interpreting any injection. [Published transit parameters, Table 4](https://pure-oai.bham.ac.uk/ws/files/306515465/TimmermansM2026Hidden.pdf#page=10) · [Frozen protocol](../../../experiments/phase6/toi237-sector69-injection/PROTOCOL.md)

| Exact frozen phase | Uninjected depth | Uninjected contrast | Depth with added transit | Contrast with added transit | Rank with added transit |
| --- | ---: | ---: | ---: | ---: | ---: |
| SAP | 946 ppm | 0.83 | 3,754 ppm | 3.38 | 1/64 |
| PDCSAP | 1,192 ppm | 1.06 | 4,222 ppm | 4.00 | 1/64 |

The exact-phase trial adds a synthetic transit on top of the original light curve’s existing dimming. It is excluded from the recovery fractions. The shifted trials reuse one sector, overlap in some transit windows and can overlap the real planet signal. SAP and PDCSAP share exposures. These are descriptive sensitivity results for this observing sector and check. Zero threshold crossings in the shared uninjected controls do not estimate a survey-wide false-positive rate. The experiment shows that a single-sector miss at an accurately forecast phase can occur at the published depth. It leaves the cause of the shallow observed signal unresolved.

## Replay

From the repository root, populate the sector 69 cache if needed and run the replay. The fetch uses the product pinned in the original discovery-control manifest. It leaves the original reports untouched.

```sh
python - <<'PYTHON'
from science.data_access.tess import fetch
from science.multiplanet.discovery_controls import CACHE
from science.multiplanet.toi237_joint_timing import inputs

host, _ = inputs()
fetch(host["products"][2], CACHE)
PYTHON
python -m science.multiplanet.toi237_sector69_injection
shasum -a 256 -c reports/phase6/toi237-sector69-injection/replay.sha256
shasum -a 256 -c reports/phase6/toi237-sector69-flux/replay.sha256
shasum -a 256 -c reports/phase6/toi237-joint-timing/replay.sha256
```

[Per-phase measurements and paired controls](trials.csv) · [Summary and input hashes](summary.json)
