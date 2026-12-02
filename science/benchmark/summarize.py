"""Summarize paired experiments with host-cluster uncertainty."""

from collections import Counter, defaultdict
from pathlib import Path
import csv
import tomllib

import numpy as np

from science.benchmark.run import CONFIG, read_json, write_table
from science.storage import write_json


def host_interval(observations, seed, draws):
    groups = defaultdict(list)
    for tic, value in observations:
        groups[tic].append(value)
    means = [sum(values) for values in groups.values()]
    sizes = [len(values) for values in groups.values()]
    value = sum(means) / sum(sizes) if sizes else None
    lower = upper = None
    if len(groups) >= 2:
        rng = np.random.default_rng(seed)
        index = rng.integers(len(groups), size=(draws, len(groups)))
        resamples = np.array(means)[index].sum(axis=1) / np.array(sizes)[index].sum(axis=1)
        lower, upper = np.quantile(resamples, [0.025, 0.975]).tolist()
    return dict(estimate=value, lower=lower, upper=upper, n=sum(sizes), hosts=len(groups))


def wilson(k, n):
    if n == 0:
        return dict(estimate=None, lower=None, upper=None, n=0, k=0)
    z = 1.95996398454
    rate = k / n
    denom = 1 + z**2 / n
    center = (rate + z**2 / (2*n)) / denom
    half = z * np.sqrt(rate * (1-rate) / n + z**2 / (4*n**2)) / denom
    return dict(estimate=rate, lower=max(0, center - half), upper=min(1, center + half), n=n, k=k)


def elapsed(rows, key):
    values = [r[key] for r in rows if key in r]
    return dict(n=len(values), median=float(np.median(values)),
                q25=float(np.quantile(values, 0.25)), q75=float(np.quantile(values, 0.75)))


def summarize(root):
    conf = tomllib.loads(CONFIG.read_text())
    inj = conf["injections"]
    evaluator = conf["evaluation"]
    methods = evaluator["methods"]
    obs = read_json(root / "catalogue/observations.json")
    supplement = read_json(root / "supplemental/observations.json")
    smoke = read_json(root / "smoke/trials.json")
    held = read_json(root / "heldout/trials.json")
    with (root / "heldout/depth-events.csv").open() as stream:
        events = list(csv.DictReader(stream))
    rates, depth_rows, thresholds = [], [], []
    summary = {"methods": methods, "benchmark": {}, "injections": {}, "depth_preservation": {},
               "durations_hours": [min(r["injected_duration_hours"] for r in held),
                                  max(r["injected_duration_hours"] for r in held)],
               "point_noise_ppm": [min(r["point_noise_ppm"] for r in held), max(r["point_noise_ppm"] for r in held)],
               "benchmark_elapsed_seconds": read_json(root / "blind/timing.json")["elapsed_seconds"],
               "heldout_elapsed_seconds": read_json(root / "heldout/timing.json")["elapsed_seconds"]}
    seed, draws = inj["seed"], inj["bootstrap_draws"]
    edge = evaluator["edge_distance_hours"]

    def fraction(rows, success=lambda row: row["outcome"] == "recovered"):
        data = [(r["tic"], int(success(r))) for r in rows]
        return {"k": sum(x[1] for x in data), **host_interval(data, seed, draws)}

    for method in methods:
        primary = [r for r in obs if r["method"] == method and r["role"] == "confirmed"]
        alternate = [r for r in supplement if r["method"] == method]
        trials = [r for r in held if r["method"] == method]
        dev_trials = [r for r in smoke if r["method"] == method]
        summary["benchmark"][method] = {
            "period_only_default": wilson(sum(r.get("direct_period_match", False) for r in primary), len(primary)),
            "full_default": wilson(sum(r["outcome"] == "recovered" for r in primary), len(primary)),
            "full_supplemental": wilson(sum(r["outcome"] == "recovered" for r in alternate), len(alternate)),
            "default_outcomes": dict(Counter(r["outcome"] for r in primary)),
            "supplemental_outcomes": dict(Counter(r["outcome"] for r in alternate)),
            "median_runtime": elapsed(primary, "total_seconds"),
        }
        summaries = summary["injections"][method] = {
            "smoke": fraction(dev_trials), "held_out": fraction(trials),
            "held_out_outcomes": dict(Counter(r["outcome"] for r in trials)),
            "matched_uninjected_peak": sum(r.get("control_already_matches", False) for r in trials),
            "runtime": elapsed(trials, "total_seconds"), "preprocessing_runtime": elapsed(trials, "preprocessing_seconds"),
        }
        nearest = {r["trial_id"]: r["outcome"] == "recovered" for r in held if r["method"] == "nearest"}
        summaries["paired_difference_vs_nearest"] = host_interval(
            [(r["tic"], int(r["outcome"] == "recovered") - int(nearest[r["trial_id"]])) for r in trials],
            seed, draws,
        )
        for depth in inj["depths_ppm"]:
            subsample = [r for r in trials if r["injected_depth_ppm"] == depth]
            rates.append(dict(method=method, factor="depth_ppm", group=depth, **fraction(subsample)))
            for period in inj["periods_days"]:
                selected = [r for r in subsample if r["injected_period_days"] == period]
                rates.append(dict(method=method, factor="depth_period", group=depth, period_days=period, **fraction(selected)))
        for low, high, label in ((0, edge, "0–2"), (edge, 6, "2–6"), (6, 24, "6–24"), (24, np.inf, "24+")):
            selected = [r for r in trials if r.get("nearest_gap_hours") is not None
                        and low <= r["nearest_gap_hours"] < high]
            rates.append(dict(method=method, factor="nearest_gap_hours", group=label, **fraction(selected)))
        for placement in ("edge", "interior"):
            selected = [r for r in trials if r["placement"] == placement]
            rates.append(dict(method=method, factor="placement", group=placement, **fraction(selected)))
        summary["depth_preservation"][method] = {}
        for group in ("near", "far"):
            selected = [r for r in events if r["method"] == method and r["gap_distance_hours"]
                        and (float(r["gap_distance_hours"]) < edge) == (group == "near")]
            trial_groups = defaultdict(list)
            for event in selected:
                trial_groups[(int(event["tic"]), event["trial_id"])].append(float(event["preservation"]))
            medians = [(tic, float(np.median(values))) for (tic, _), values in trial_groups.items()]
            cell = {**host_interval(medians, seed, draws), "events": len(selected)}
            summary["depth_preservation"][method][group] = cell
            depth_rows.append(dict(method=method, group=group, **cell))
        for threshold in evaluator["score_sweep"]:
            for role in ("held_out", "catalogue_control", "development"):
                group = [r for r in obs if r["method"] == method and r["role"] == role]
                k = sum(r.get("passes_event_coverage", False) and r["score"] >= threshold for r in group)
                match = sum(r.get("passes_event_coverage", False) and r["score"] >= threshold
                            and r.get("direct_period_match") is True and r.get("published_disposition") == "FP"
                            for r in group)
                thresholds.append(dict(method=method, threshold=threshold, group=role,
                                       known_fp_period_matches=match, **wilson(k, len(group))))
            thresholds.append(dict(method=method, threshold=threshold, group="injected",
                                   **fraction(trials, lambda r: r.get("aligns", False) and r["score"] >= threshold)))
    write_json(root / "summary.json", summary)
    write_table(root / "injection-rates.csv", rates)
    write_table(root / "depth-preservation.csv", depth_rows)
    write_table(root / "thresholds.csv", thresholds)
    return summary, rates, thresholds, supplement, held


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("reports/phase3"))
    summarize(parser.parse_args().results)
