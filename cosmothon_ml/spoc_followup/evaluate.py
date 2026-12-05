"""Evaluate the unchanged pilot models on paired, fresh-host TPS features."""
import argparse
import csv
import json
from collections import Counter

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, brier_score_loss

from cosmothon_ml.acquire import DATA as PILOT_DATA
from cosmothon_ml.acquire import digest, write
from cosmothon_ml.features import FEATURES, features
from cosmothon_ml.spoc_followup.acquire import CACHE, HERE, QUOTAS, tps_fields
from cosmothon_ml.train import FULL, MODELS, OUT, metrics, score

METHODS = ("majority", "snr", "rules", *FULL)
FROZEN_INPUTS = ("inventory.json", "matches.json", "linkage-ledger.json", "manifest.json",
                 "fits-receipts.json", "features.csv", "excluded.json")


def read(path):
    return json.loads(path.read_text())


def verify_clock(row):
    path = CACHE / "xml" / row["dv"]
    if digest(path) != row["dv_sha256"]:
        raise ValueError("DV XML digest mismatch")
    tce = [t for t in tps_fields(path, row["tic"]) if t["tce"] == row["tce"]]
    if len(tce) != 1 or any(tce[0][k] != row[k] for k in ("period", "epoch", "hours")):
        raise ValueError("Manifest clock differs from archived TPS detection")


def build_features():
    manifest = read(HERE / "manifest.json")
    receipts = {r["tic"]: r for r in read(HERE / "fits-receipts.json")}
    seen = {r["sha256"] for r in read(PILOT_DATA / "receipts.json") if "sha256" in r}
    pilot = {r["tic"] for r in read(PILOT_DATA / "manifest.json")["rows"]}
    tics = [r["tic"] for r in manifest]
    if pilot.intersection(tics) or len(set(tics)) != len(tics):
        raise ValueError("Fresh dataset violates host holdout")
    output, excluded = [], []
    for row in manifest:
        receipt = receipts[row["tic"]]
        try:
            if "error" in receipt:
                raise ValueError(receipt["error"])
            verify_clock(row)
            name = row["product"]
            path = CACHE / "fits" / name
            sha = digest(path)
            if sha in seen or sha != receipt["sha256"]:
                raise ValueError("Repeated or changed FITS bytes")
            seen.add(sha)
            x, _, _ = features(path, {k: row[k] for k in ("tic", "sector", "period", "epoch", "hours")})
            if not np.isfinite(x["snr"]):
                raise ValueError("Insufficient cadence scatter estimate")
            output.append(dict(tic=row["tic"], sector=row["sector"], tce=row["tce"], toi=row["toi"],
                               label=row["label"], sha256=sha, **x))
        except (ValueError, OSError) as exc:
            excluded.append(dict(tic=row["tic"], label=row["label"], sector=row["sector"], reason=str(exc)))
    if not output:
        raise ValueError("No usable observations")
    with (HERE / "features.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    write(HERE / "excluded.json", excluded)
    write(HERE / "lock.json", dict(source_files={name: digest(HERE / name) for name in FROZEN_INPUTS},
                                 pilot_models=digest(OUT / "frozen.json")))
    print("Usable", Counter(r["label"] for r in output), "excluded", len(excluded), flush=True)


def bootstrap(y, strata, scores):
    rng = np.random.default_rng(2026)
    draws = []
    for label in QUOTAS:
        cohort = np.flatnonzero(strata == label)
        if len(cohort):
            draws.append(rng.choice(cohort, size=(2000, len(cohort)), replace=True))
    samples = np.hstack(draws)
    rule_ap = np.array([average_precision_score(y[i], scores["rules"][i]) for i in samples])
    effects = {}
    for name in FULL:
        ap = average_precision_score(y, scores[name])
        estimates = np.array([average_precision_score(y[i], scores[name][i]) for i in samples])
        differences = estimates - rule_ap
        effects[name] = {
            "delta_average_precision": ap - average_precision_score(y, scores["rules"]),
            "paired_95": np.percentile(differences, [2.5, 97.5]).tolist(),
            "model_ap_95": np.percentile(estimates, [2.5, 97.5]).tolist(),
        }
        if name != "logistic":
            effects[name]["secondary_bonferroni_95"] = np.percentile(differences, [1.25, 98.75]).tolist()
    return effects


def evaluate():
    lock = read(HERE / "lock.json")
    if set(lock["source_files"]) != set(FROZEN_INPUTS) or any(
        digest(HERE / name) != sha for name, sha in lock["source_files"].items()
    ) or digest(OUT / "frozen.json") != lock["pilot_models"]:
        raise ValueError("Frozen benchmark input changed")
    frame = pd.read_csv(HERE / "features.csv")
    if not (frame.tic.is_unique and frame.sha256.is_unique):
        raise ValueError("Fresh benchmark has duplicate observations")
    labels = frame.label.to_numpy()
    y = (labels == "confirmed").astype(int)
    if len(set(y)) != 2:
        raise ValueError("Need both evaluated binary classes")
    protocol = read(OUT / "frozen.json")
    if protocol["selected"] != "logistic":
        raise ValueError("Primary pilot model changed")
    input_frame = frame[list(FEATURES)]
    reports, scores = {}, {}
    for name in METHODS:
        entry = protocol["models"][name]
        if "checkpoint" in entry and digest(MODELS / entry["checkpoint"]) != entry["sha256"]:
            raise ValueError(f"Checkpoint digest changed: {name}")
        values = np.asarray(score(name, input_frame, entry), dtype=float)
        selected = values >= entry["threshold"]
        frame[name + "_score"] = values
        frame[name + "_pred"] = selected
        r = metrics(y, values, selected)
        r["threshold"] = entry["threshold"]
        if name not in ("rules", "snr"):
            r["brier"] = brier_score_loss(y, values)
        masks = {label: labels == label for label in QUOTAS}
        masks["weak"] = frame.depth_ppm.abs().to_numpy() < 1000
        masks["near_gap"] = frame.near_gap_fraction.to_numpy() > 0
        r["slices"] = {key: dict(n=int(mask.sum()), positives=int(y[mask].sum()),
                                 true_flags=int((selected[mask] & (y[mask] == 1)).sum()),
                                 false_flags=int((selected[mask] & (y[mask] == 0)).sum()))
                       for key, mask in masks.items()}
        scores[name] = values
        reports[name] = r
    differences = bootstrap(y, labels, scores)
    margin = protocol["abstention_margin"]
    resolved = abs(scores["logistic"] - reports["logistic"]["threshold"]) > margin
    write(HERE / "evaluation.json", dict(n=len(y), class_counts=dict(Counter(labels)),
          sectors=int(frame.sector.nunique()), reports=reports, primary="logistic",
          bootstrap_draws=2000, paired_differences=differences, logistic_abstained=int((~resolved).sum()),
          logistic_resolved_correct=int((frame.logistic_pred.to_numpy()[resolved] == y[resolved]).sum())))
    frame.to_csv(HERE / "predictions.csv", index=False, lineterminator="\n")
    print("Held-out", len(y), "paired AP effects", differences, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("features", "evaluate"))
    {"features": build_features, "evaluate": evaluate}[parser.parse_args().stage]()
