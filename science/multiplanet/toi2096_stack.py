"""Apply the frozen phase-stack protocol to TOI-2096's five evaluation sectors."""
import argparse
from pathlib import Path

from science.benchmark.run import write_table
from science.multiplanet import toi2096_repeat as source
from science.multiplanet.toi1749_stack import analyze, inputs, plot, sector_grid
from science.storage import write_json

OUT = Path("reports/phase6/toi2096-stack")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    specs = inputs(source, "TOI-2096", 5)
    sectors = [s["sector"] for s in specs]
    if sectors != [40, 41, 47, 53, 60]:
        raise ValueError("Evaluation sectors differ from the frozen protocol")
    fit = source.read(source.FIT)["tracked"]
    if args.smoke:
        print(len(sector_grid(specs[0], fit)), "sector/clock/phase rows verified")
    else:
        rows = [r for spec in specs for r in sector_grid(spec, fit)]
        summary = analyze(rows, sectors)
        write_table(OUT/"sector-phases.csv", rows)
        write_json(OUT/"summary.json", dict(sectors=sectors, fit_sha256=source.FIT_HASH, clocks=summary))
        plot(summary, OUT, "TOI-2096 · Five post-training TESS sectors")
