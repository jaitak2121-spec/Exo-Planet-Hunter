# Fresh TESS search of thirteen archive-verified systems

The search screened all 13 hosts and 85 two-minute SPOC deliveries from the earlier archive-only feasibility check. The manifest froze two discovery sectors and three separate later sectors for each eligible star before any flux was scored. Eight hosts lacked a complete confirmed-planet masking clock with an explicitly BJD-TDB epoch. LHS 3844 had prior project photometry, TOI-2136 lacked the required compact discovery pair with three later deliveries, and TOI-1231 fell below the discovery crowding threshold. The archive census does not restrict the search to the precursor trigger's period. [Selection and validation protocol](../../../experiments/phase6/verified-host-search/PROTOCOL.md) · [Frozen cohort and reasons](../../../experiments/phase6/verified-host-search/manifest.json) · [MAST public data](https://archive.stsci.edu/tess/bulk_downloads.html)

| Host | Discovery sectors | Reserved sectors |
| --- | --- | --- |
| GJ 3470 | 44, 45 | 46, 71, 72 |
| LHS 1478 | 18, 19 | 25, 26, 52 |

## Sealed forecasts and later tests

Neither residual passed the reserved-sector check. The discovery search kept three peaks per star. The 0.561378-day GJ 3470 peak matched a harmonic of the known planet. LHS 1478's strongest peak at 7.310970 days had only two usable events in its second discovery sector. The 5.648083-day peak met the discovery floor but was below the chosen 1.612643-day peak in power order. The protocol advances one forecast per host. [All peaks and exact sealed clocks](forecasts.json)

| Host | Forecast period | Discovery score | Later usable windows by sector | Later median signed depth | Phase rank | Outcome |
| --- | ---: | ---: | --- | ---: | ---: | --- |
| GJ 3470 | 8.736828 d | 5.13 | 2, 2, 2 | — | — | Inconclusive |
| LHS 1478 | 1.612643 d | 6.20 | 15, 15, 14 | −20.2 ppm | 184/256 | Failed repeat screen |

GJ 3470 had just two measurable events in each later sector, all with median brightening, but none met the three-event minimum. Only 67 of 256 placements met the joint coverage cut, below the required 192. The study classifies this clock as undercovered. LHS 1478 had adequate coverage at every phase and yielded signed sector depths of −454, −20 and +48 ppm, where negative denotes brightening. Neither host warranted candidate promotion. The two-host pilot cannot estimate survey completeness. The later sectors were unused by ExoHunter before the forecasts were sealed. Earlier literature already examined GJ 3470 for additional planets. [Full later measurements and phase controls](validation.json) · [Prior GJ 3470 study](https://arxiv.org/abs/2305.02551)

## Replay

The frozen manifest and receipts supply product identities and hashes. From the repository root, populate only those products and rerun without regenerating receipts or catalogue files.

```sh
python - <<'PYTHON'
from science.multiplanet.verified_host_search import CACHE, MANIFEST, RECEIPTS, fetch, read

for host in read(MANIFEST)["hosts"]:
    if host["status"] == "selected":
        for spec in host["training_specs"]:
            fetch(spec, CACHE)
        reserved = {r["product"] for r in read(RECEIPTS)["products"] if "error" not in r}
        for spec in host["reserved_specs"]:
            if spec["product"] in reserved:
                fetch(spec, CACHE)
PYTHON
python -m science.multiplanet.verified_host_search search
python -m science.multiplanet.verified_host_search evaluate
shasum -a 256 -c reports/phase6/verified-host-search/replay.sha256
```
