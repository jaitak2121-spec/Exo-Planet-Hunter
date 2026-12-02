"""Verify archived fits, references, pairing, and an optional complete offline replay."""

from collections import Counter
from datetime import datetime
import argparse
from pathlib import Path

from science.benchmark.run import read_json
from science.storage import digest

RUNTIME_FIELDS = {"preprocessing_seconds", "bls_seconds", "total_seconds"}


def scientific(rows):
    return [{k: v for k, v in row.items() if k not in RUNTIME_FIELDS} for row in rows]


def check(path, sha):
    if digest(path) != sha:
        raise ValueError(f"Checksum mismatch for {path}")


def test_results(results, cache):
    freeze = read_json(Path("experiments/phase3/freeze.json"))
    for path, sha in freeze["sha256"].items():
        check(Path(path), sha)
    manifest = read_json(Path("experiments/phase3/targets.json"))
    sources = read_json(results / "acquisition.json")
    if {row["tic"] for row in manifest} != {row["tic"] for row in sources}:
        raise ValueError("Acquisition and target manifests differ")
    for row in sources:
        check(cache / row["product"], row["sha256"])
    ids = [row["tic"] for row in manifest]
    if len(set(ids)) != len(ids):
        raise ValueError("At least one TIC appears in multiple target roles")
    roles = Counter(row["role"] for row in manifest)
    if roles != Counter(confirmed=16, catalogue_control=6, development=2, held_out=6):
        raise ValueError(f"Unexpected cohort membership: {roles}")
    blind_run = read_json(results / "blind/run.json")
    blind_started = datetime.fromisoformat(blind_run["started_at"])
    blind_done = datetime.fromisoformat(read_json(results / "blind/timing.json")["finished_at"])
    if blind_run["freeze"] != freeze or datetime.fromisoformat(freeze["frozen_at_utc"]) >= blind_started:
        raise ValueError("Freeze record does not precede the blind run")
    smoke_done = datetime.fromisoformat(read_json(results / "smoke/timing.json")["finished_at"])
    heldout_started = datetime.fromisoformat(read_json(results / "heldout/run.json")["started_at"])
    if smoke_done >= heldout_started:
        raise ValueError("Held-out searches must start after the smoke run finishes")
    for name, sha in read_json(results / "catalogue/blind-inputs.json").items():
        check(results / "blind" / name, sha)
    for stem in ("ps-schema", "ps-snapshot", "toi-schema", "toi-snapshot"):
        provenance = read_json(results / f"catalogue/{stem}.json")
        check(results / f"catalogue/{stem}.csv", provenance["sha256"])
        if datetime.fromisoformat(provenance["retrieved_at"]) < blind_done:
            raise ValueError("Numerical reference retrieved before the blind stage finished")
    for prefix, expected, expected_role in (("smoke", 16, "development"), ("heldout", 144, "held_out")):
        rows = read_json(results / f"{prefix}/trials.json")
        plans = {r["trial_id"] for r in rows}
        if len(rows) != expected * 4 or len(plans) != expected:
            raise ValueError(f"Incorrect sample counts for {prefix}")
        for trial in plans:
            group = [r for r in rows if r["trial_id"] == trial]
            if {r["method"] for r in group} != {"nearest", "reflect", "truncated", "biweight"}:
                raise ValueError(f"Missing method for {trial}")
            if any(r["role"] != expected_role or r.get("error") for r in group):
                raise ValueError(f"Unexpected analysis error or role for {trial}")
            geometry = [{k: v for k, v in row.items() if k.startswith("injected_")} for row in group]
            if not all(candidate == geometry[0] for candidate in geometry):
                raise ValueError(f"Injection changed across methods for {trial}")
    return roles


def compare_replay(results, replay):
    for filename in ("catalogue/observations.json", "supplemental/observations.json",
                     "smoke/trials.json", "heldout/trials.json"):
        if scientific(read_json(results / filename)) != scientific(read_json(replay / filename)):
            raise ValueError(f"Replay changed scientific results in {filename}")
    for filename in ("smoke/depth-events.csv", "heldout/depth-events.csv", "injection-rates.csv",
                     "depth-preservation.csv", "thresholds.csv"):
        if digest(results / filename) != digest(replay / filename):
            raise ValueError(f"Replay changed {filename}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=Path("reports/phase3"))
    p.add_argument("--cache", type=Path, default=Path("data/phase3"))
    p.add_argument("--replay", type=Path)
    args = p.parse_args()
    roles = test_results(args.results, args.cache)
    print(f"Verified {sum(roles.values())} cached products, disjoint cohorts and paired injections.")
    if args.replay:
        compare_replay(args.results, args.replay)
        print("Replay reproduced all scientific rows and interval tables; runtimes excluded.")


if __name__ == "__main__":
    main()
