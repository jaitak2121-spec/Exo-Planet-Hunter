"""Reproduce the pinned WASP-18 b result with verified public archive inputs."""
import argparse
import json
from math import isclose
from pathlib import Path
import subprocess
import sys
import tomllib

from requests import RequestException

from science.data_access.tess import fetch, product_url
from science.storage import digest, write_json

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "reports" / "wasp18-sector02"
LOCK = ROOT / "experiments" / "wasp18-replay" / "inputs.json"
INPUT_FILES = {
    "configuration.toml", "observation.json", "tap-provenance.json", "tap-ps-schema.csv",
    "tap-reference.csv", "blind-search.json", "catalogue-comparison.json",
}
# Absolute tolerances are for numerical replay, rather than planet matching.
TOLERANCES = {
    "period_days": 1e-8,
    "epoch_btjd": 1e-7,
    "duration_hours": 1e-7,
    "depth_fraction": 1e-7,
}
COVERAGE_FIELDS = (
    "expected_events_overlapping_baseline", "observed_events", "passes_event_coverage", "trial_period_count",
)


def read(path):
    return json.loads(path.read_text())


def verify_inputs(archive=ARCHIVE, lock=LOCK):
    checksums = read(lock)["sha256"]
    if set(checksums) != INPUT_FILES:
        raise ValueError("Pinned input manifest does not list the complete archived inputs")
    for name, expected in checksums.items():
        path = archive / name
        if digest(path) != expected:
            raise ValueError(f"Archived input checksum mismatch for {path}")
    spec = tomllib.loads((archive / "configuration.toml").read_text())["observation"]
    observation = read(archive / "observation.json")
    if (observation["source_url"] != product_url(spec["tic"], spec["sector"], spec["product"])
            or observation["product"] != spec["product"]):
        raise ValueError("Archived FITS identity disagrees with the pinned configuration")
    return spec, observation["sha256"]


def compare_replay(result, reference, expected_fits):
    observed = read(result / "blind-search.json")
    archived = read(reference / "blind-search.json")
    if (read(result / "observation.json")["sha256"] != expected_fits
            or observed["input_sha256"] != expected_fits
            or archived["input_sha256"] != expected_fits
            or observed["time_system"] != archived["time_system"]):
        raise ValueError("Replay FITS identity or time system differs from the archive")
    actual, expected = (item["candidate"] for item in (observed, archived))
    values = {}
    for key, tolerance in TOLERANCES.items():
        if not isclose(actual[key], expected[key], abs_tol=tolerance, rel_tol=0):
            raise ValueError(f"{key} differs from the archive: {actual[key]} vs {expected[key]}")
        values[key] = dict(replayed=actual[key], archived=expected[key], absolute_tolerance=tolerance)
    coverage = {key: actual[key] for key in COVERAGE_FIELDS}
    if coverage != {key: expected[key] for key in COVERAGE_FIELDS}:
        raise ValueError("Replay event coverage or search grid count differs from the archive")
    actual_events = actual["events"]
    expected_events = expected["events"]
    for left, right in zip(actual_events, expected_events, strict=True):
        if (left["cycle"] != right["cycle"]
                or left["in_transit_cadences"] != right["in_transit_cadences"]
                or not isclose(left["center_btjd"], right["center_btjd"],
                               abs_tol=TOLERANCES["epoch_btjd"] + abs(left["cycle"]) * TOLERANCES["period_days"],
                               rel_tol=0)):
            raise ValueError("Replay transit window differs from the archive")
    catalogue = read(result / "catalogue-comparison.json")
    if catalogue["planet"] != "WASP-18 b" or catalogue["meets_smoke_test_recovery_criteria"] is not True:
        raise ValueError("Replay failed the archived catalogue recovery criteria")
    return dict(fits_sha256=expected_fits, measurements=values, coverage=coverage,
                catalogue_classification=catalogue["classification"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / "data" / "raw")
    parser.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    parser.add_argument("--offline", action="store_true", help="Require a previously verified cache")
    args = parser.parse_args()
    try:
        if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
            raise ValueError("--out must be a new or empty directory")
        spec, expected_fits = verify_inputs()
        fetch(spec, args.cache, offline=args.offline, expected_sha256=expected_fits)
        subprocess.run([sys.executable, "-m", "science", "analyze", "--offline",
                        "--config", str(ARCHIVE / "configuration.toml"), "--reference-run", str(ARCHIVE),
                        "--cache", str(args.cache.resolve()), "--out", str(args.out.resolve())],
                       cwd=ROOT, check=True)
        report = compare_replay(args.out, ARCHIVE, expected_fits)
        write_json(args.out / "reproduction-check.json", report)
    except (OSError, ValueError, RequestException, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"WASP-18 b replay failed: {exc}\n")
    print(f"Verified the pinned WASP-18 b replay | {args.out / 'reproduction-check.json'}")


if __name__ == "__main__":
    main()
