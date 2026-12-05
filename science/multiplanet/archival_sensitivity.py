"""Test the frozen archival search with synthetic transits in early observations only."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from science.benchmark.injections import Transit, inject, transit_drop
from science.benchmark.run import preprocess
from science.data_access.tess import fetch
from science.multiplanet.archival_search import (
    CACHE, COHORT, PEAKS, combined, harmonics, prepared, scan, score,
)
from science.multiplanet.search import CADENCE, companion_windows, subset
from science.multiplanet.two_sector import read
from science.storage import digest, write_json
from science.vetting.phase4 import CONF

OUT = Path("reports/phase6/archival-sensitivity")


def clock_match(peak, truth, centers):
    p, e = peak["period_days"], peak["epoch_btjd"]
    ref_p, ref_e = truth["period"], truth["epoch"]
    if abs(p / ref_p - 1) > .01:
        return False
    for center in centers:
        expected = ref_e + round((center - ref_e) / ref_p) * ref_p
        residual = (expected - e + p / 2) % p - p / 2
        if abs(residual) > truth["duration_days"] / 2:
            return False
    return True


def search():
    trials = []
    for host in read(COHORT)["hosts"]:
        if host["status"] != "selected":
            continue
        early = host["products"][:2]
        original = [fetch(spec, CACHE, offline=True)[0] for spec in early]
        baselines = [preprocess(obs, CONF, "reflect")[0] for obs in original]
        prior = [prepared(host, spec)[1] for spec in early]
        for period, depth in product((1.73, 4.31), (300, 700, 1500)):
            rng = np.random.default_rng(int(host["tic"]) + round(period * 100))
            epoch = float(original[0].time[np.isfinite(original[0].time)][0] + rng.uniform(0, period))
            transit = Transit(period, epoch, depth, 1.4, .4)
            curves, removed, centers = [], [], []
            for obs, baseline in zip(original, baselines, strict=True):
                continuum = baseline.summary["normalization_electrons_per_second"]
                injected = inject(obs, "PDCSAP_FLUX", transit, continuum, CADENCE, 5)
                curve, _ = preprocess(injected, CONF, "reflect")
                if not np.array_equal(curve.time, baseline.time):
                    raise ValueError("Injection altered cadence selection")
                keep, _, _ = companion_windows(curve.time, host)
                inside = transit_drop(curve.time, transit, CADENCE, 5) > 0
                removed.append(dict(total=int(inside.sum()), removed=int((inside & ~keep).sum())))
                curves.append(subset(curve, keep))
                centers.append(float(np.median(curves[-1].time)))
            peaks, grid = scan(combined(curves))
            forecast = None
            for i, peak in enumerate(peaks):
                diagnostics = [score(curve, peak) for curve in curves]
                known = harmonics(host, peak["period_days"])
                passes = bool(peak["score"] >= 7 and all(r["passes"] for r in diagnostics) and not known)
                peak.update(early=diagnostics, known_matches=known, passes=passes)
                if forecast is None and passes:
                    forecast = i
            trials.append(dict(host=host["host"], sectors=prior, centers=centers, period=period, epoch=epoch,
                               duration_days=transit.duration_days, depth_ppm=depth, mask=removed,
                               grid_count=grid, peaks=peaks, forecast_index=forecast))
            print(host["host"], period, depth, flush=True)
    write_json(OUT / "trials.json", dict(pilot_sha256=digest(PEAKS), cohort_sha256=digest(COHORT), trials=trials))


def evaluate():
    sealed = read(OUT / "trials.json")
    if sealed["pilot_sha256"] != digest(PEAKS) or sealed["cohort_sha256"] != digest(COHORT):
        raise ValueError("Archival pilot differs from the frozen inputs")
    results = []
    for row in sealed["trials"]:
        matching = [i for i, peak in enumerate(row["peaks"]) if clock_match(peak, row, row["centers"])]
        selection = row["forecast_index"]
        results.append(dict(host=row["host"], period=row["period"], depth_ppm=row["depth_ppm"],
                            matching_ranks=[i + 1 for i in matching],
                            forecast_rank=None if selection is None else selection + 1,
                            advanced_match=selection in matching,
                            wrong_forecast=selection is not None and selection not in matching,
                            mask=row["mask"]))
    write_json(OUT / "results.json", dict(trials_sha256=digest(OUT / "trials.json"), results=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("search", "evaluate"))
    {"search": search, "evaluate": evaluate}[parser.parse_args().stage]()
