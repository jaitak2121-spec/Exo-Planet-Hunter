"""Run the TESS smoke test independently of any web service."""

import argparse
from importlib.metadata import version
from pathlib import Path
from time import perf_counter
import json
import platform
import shutil
import tomllib

import numpy as np

from science.catalogues.nasa import compare, get_reference, read_csv
from science.data_access.tess import discover, fetch
from science.detection.bls import search
from science.preprocessing.photometry import prepare
from science.storage import digest, utc_now, write_bytes, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("discover", "observe", "analyze"))
    parser.add_argument("--config", type=Path, default=Path("configs/wasp18-sector02.toml"))
    parser.add_argument("--cache", type=Path, default=Path("data/raw"))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--reference-run", type=Path, help="Reuse verified TAP artifacts from a prior run")
    args = parser.parse_args()
    config_bytes = args.config.read_bytes()
    config = tomllib.loads(config_bytes.decode())
    spec = config["observation"]
    if args.command == "discover":
        if args.offline:
            parser.error("Discovery requires network access")
        products = discover(spec["tic"], spec["sector"], spec["cadence_seconds"])
        if len(products) == 0:
            print("No matching public SPOC light curves.")
            return
        columns = ["mission", "target_name", "author", "exptime", "size", "productFilename"]
        products[columns].pprint_all()
        return
    if args.out is None:
        parser.error("--out is required for observe and analyze")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        parser.error("--out must be an empty directory")
    from science.reporting.plots import detection_plot, raw_plot

    started = perf_counter()
    write_bytes(args.out / "configuration.toml", config_bytes)
    write_json(args.out / "environment.json", {
        "started_at_utc": utc_now(), "platform": platform.platform(),
        "python": platform.python_version(),
        "packages": {name: version(name) for name in (
            "numpy", "scipy", "astropy", "astroquery", "lightkurve", "matplotlib", "requests",
        )},
    })
    try:
        obs, meta = fetch(spec, args.cache, offline=args.offline)
        write_json(args.out / "observation.json", meta)
        raw_plot(obs, args.out / "original-light-curve.png")
        if args.command == "observe":
            print(f"{len(obs.time):,} original rows | {meta['size_bytes']:,} bytes | {args.out}")
            return

        analysis_started = perf_counter()
        prepared = prepare(obs, config["search"])
        candidate, arrays = search(prepared, config["search"])
        artifact = {
            "input_sha256": meta["sha256"], "time_system": "BTJD (BJD TDB − 2457000)",
            "preprocessing": prepared.summary, "candidate": candidate,
            "preprocessing_and_search_seconds": perf_counter() - analysis_started,
        }
        write_json(args.out / "blind-search.json", artifact)
        np.savez_compressed(
            args.out / "analysis-arrays.npz", time_btjd=prepared.time, flux=prepared.flux,
            flux_uncertainty=prepared.error, normalized_flux=prepared.normalized,
            trend=prepared.trend, residual=prepared.flux - arrays["model_flux"], **arrays,
        )
        detection_plot(prepared, candidate, arrays, args.out / "blind-search.png")
        if args.reference_run is not None:
            provenance_path = args.reference_run / "tap-provenance.json"
            provenance = json.loads(provenance_path.read_text())
            for filename, key in (("tap-reference.csv", "snapshot_sha256"), ("tap-ps-schema.csv", "schema_sha256")):
                path = args.reference_run / filename
                if digest(path) != provenance[key]:
                    raise ValueError(f"Reference checksum mismatch: {path}")
                shutil.copyfile(path, args.out / filename)
            shutil.copyfile(provenance_path, args.out / provenance_path.name)
            ref, = read_csv((args.out / "tap-reference.csv").read_bytes())
            if ref["pl_name"] != config["reference"]["planet"] or ref["tic_id"] != f"TIC {spec['tic']}":
                raise ValueError("Archived reference does not match the configured planet and TIC")
        elif args.offline:
            print(f"Blind period {candidate['period_days']:.8f} days | {args.out}")
            return
        else:
            ref, _ = get_reference(config["reference"]["planet"], spec["tic"], args.out)
        result = compare(candidate, ref, config["reference"])
        result["meets_smoke_test_recovery_criteria"] = bool(
            result["period_match"] and result["epoch_match"] and candidate["passes_event_coverage"]
        )
        result["elapsed_seconds_including_archive_and_plots"] = perf_counter() - started
        write_json(args.out / "catalogue-comparison.json", result)
        print(f"Blind period {candidate['period_days']:.8f} days | {result['classification']} | {args.out}")
    except Exception as exc:
        write_json(args.out / "failure.json", {"error": type(exc).__name__, "message": str(exc)})
        raise


if __name__ == "__main__":
    main()
