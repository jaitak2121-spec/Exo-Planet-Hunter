"""Known-planet-masked stacks using paired SAP and PDCSAP phases."""
import csv
from pathlib import Path

import numpy as np

from science.benchmark.run import write_table
from science.multiplanet import toi2096_flux as flux
from science.multiplanet.toi1749_stack import analyze, inputs, sector_grid
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-masked-stack")


def main():
    source = flux.source
    specs = inputs(source, "TOI-2096", 5)
    sectors = [s["sector"] for s in specs]
    if sectors != [40, 41, 47, 53, 60]:
        raise ValueError("Unexpected sector roster")
    fit = source.read(source.FIT)["tracked"]
    prior = source.read(flux.OUT/"measurements.json")
    if digest(flux.REFS) != prior["ephemerides_sha256"]:
        raise ValueError("Planet ephemerides changed")
    with flux.REFS.open() as stream:
        refs = [r for r in csv.DictReader(stream) if r["planet"] in {"TOI-2096 b","TOI-2096 c"}]
    coverage, rows = {}, []
    for spec in specs:
        curves = {}
        _, detail = flux.audit(spec, refs, fit, collect=curves)
        sector = str(spec["sector"])
        if sector in prior["sectors"] and detail != prior["sectors"][sector]:
            raise ValueError("Frozen two-sector flux audit differs")
        depths = detail.pop("depths_ppm")
        coverage[sector] = detail
        for (stage, product), lc in curves.items():
            if stage == "unmasked":
                continue
            ref = dict(spec, depths_ppm=depths[stage][product])
            grid = sector_grid(ref, fit, prepared=lc)
            rows.extend(dict(stage=stage, product=product, **r) for r in grid)
    summaries, table = {}, []
    for stage in ("mask_after_trend","mask_before_trend"):
        summaries[stage] = {}
        draws = []
        for product in ("SAP","PDCSAP"):
            group = [r for r in rows if r["stage"]==stage and r["product"]==product]
            simulated = {}
            summaries[stage][product] = analyze(group, sectors, paired_draws=simulated)
            draws.extend(simulated.values())
        maximum = np.maximum.reduce(draws)
        for product, clocks in summaries[stage].items():
            for clock, stats in clocks.items():
                p = (1 + np.count_nonzero(maximum >= stats["stack_ppm"])) / (len(maximum)+1)
                stats["four_way_p"] = p
                table.append(dict(stage=stage,product=product,clock=clock,windows=stats["event_windows"],
                    depth_ppm=stats["stack_ppm"],bootstrap_low=stats["bootstrap95_ppm"][0],
                    bootstrap_high=stats["bootstrap95_ppm"][1],rank=stats["common_rank"],
                    single_p=stats["random_phase_p"],two_clock_p=stats["paired_max_p"],four_way_p=p))
    write_table(OUT/"sector-phases.csv",rows)
    write_table(OUT/"stacks.csv",table)
    write_json(OUT/"summary.json",dict(fit_sha256=source.FIT_HASH,ephemerides_sha256=digest(flux.REFS),
                                      coverage=coverage,stacks=summaries))


if __name__ == "__main__":
    main()
