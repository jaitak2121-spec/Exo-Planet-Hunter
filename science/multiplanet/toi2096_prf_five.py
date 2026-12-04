"""Extend the frozen two-position PRF comparison to all five sectors."""
import csv
from pathlib import Path

from science.benchmark.run import write_table
from science.multiplanet import toi2096_prf as prf
from science.multiplanet.toi2096_prf_five_sources import BASE, SECTORS
from science.storage import digest, write_json

OUT = Path("reports/phase6/toi2096-prf-five")


def plot(rows):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.3, 4.1), layout="constrained")
    for clock, offset, color in (("linear", -.13, "#255d83"), ("modulated", .13, "#a74d2e")):
        group = [r for r in rows if r["clock"] == clock]
        positions = [i + offset for i in range(len(group))]
        ax.hlines(positions,[r["lower"] for r in group],[r["upper"] for r in group],color=color)
        ax.scatter([r["delta"] for r in group],positions,color=color,
                   label="Timing variation" if clock == "modulated" else "Linear",zorder=3)
    ax.axvline(0,color="gray",linestyle="--",linewidth=.8)
    ax.set(yticks=range(5),yticklabels=[40,41,47,53,60],ylabel="TESS sector",
           xlabel="Fit improvement difference (target minus neighbor)",
           title="TOI-2096 · Fixed-position pixel-response fits")
    ax.invert_yaxis()
    ax.legend(loc="upper left", frameon=False)
    fig.savefig(OUT/"source-comparison.png",dpi=180)
    plt.close(fig)


def main():
    pixels = prf.pixels
    source = pixels.audit.source
    gaia = source.read(pixels.BASE/"sources.json")
    if digest(pixels.BASE/"gaia.csv") != gaia["gaia_sha256"]:
        raise ValueError("Gaia table differs")
    earlier = prf.OUT/"fits.json"
    previous = source.read(earlier)
    if previous["source_ids"] != prf.SOURCES or set(previous["sectors"]) != {"53","60"}:
        raise ValueError("Unexpected prior hypotheses or sectors")
    fit = source.read(source.FIT)["tracked"]
    with pixels.audit.REFS.open() as file:
        refs = [r for r in csv.DictReader(file) if r["planet"] in {"TOI-2096 b","TOI-2096 c"}]
    receipts = source.read(BASE/"pixels.json")
    calibrations = source.read(BASE/"calibrations.json")
    results = {}
    for spec in pixels.inputs(source,"TOI-2096",5):
        sector = spec["sector"]
        if sector in SECTORS:
            receipt = next(r for r in receipts if r["sector"] == sector)
            brackets = [r for r in calibrations if r["sector"] == sector]
            results[str(sector)] = prf.fit_sector(spec,receipt,brackets,fit,refs)
    rows = []
    for sector, groups in (results | previous["sectors"]).items():
        for clock, r in groups.items():
            rows.append(dict(sector=sector,clock=clock,events=r["events"],delta=r["delta"],
                             lower=r["delta95"][0],upper=r["delta95"][1],
                             target_rank=r["target"]["rank"],neighbor_rank=r["neighbor"]["rank"]))
    write_table(OUT/"comparison.csv",rows)
    write_json(OUT/"fits.json",dict(sectors=results,source_ids=prf.SOURCES,
                                  original_fits_sha256=digest(earlier),clock_sha256=source.FIT_HASH,
                                  pixel_receipts_sha256=digest(BASE/"pixels.json"),
                                  calibration_sha256=digest(BASE/"calibrations.json")))
    plot(rows)


if __name__ == "__main__":
    main()
