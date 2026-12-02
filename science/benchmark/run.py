"""Staged Phase 3 CLI with persisted blind searches before catalogue lookup."""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import csv
from dataclasses import asdict
from importlib.metadata import version
import io
import json
from pathlib import Path
import platform
from time import perf_counter
import tomllib

import numpy as np

from science.benchmark.injections import inject, plans, preservation
from science.benchmark.metrics import mad_sigma, match_peak, peak_score
from science.catalogues.nasa import COLUMNS, read_csv, tap
from science.data_access.tess import BTJD_OFFSET, fetch
from science.detection.bls import search
from science.preprocessing.photometry import prepare
from science.storage import digest, utc_now, write_bytes, write_json

CONFIG = Path("configs/phase3.toml")
DESIGN = Path("experiments/phase3")


def read_json(path):
    return json.loads(path.read_text())


def write_table(path, records):
    columns = list(dict.fromkeys(key for row in records for key in row))
    stream = io.StringIO()
    table = csv.DictWriter(stream, columns, lineterminator="\n")
    table.writeheader()
    table.writerows(records)
    write_bytes(path, stream.getvalue().encode())


def measure(prepared, conf, cadence_days, preprocessing_seconds):
    start = perf_counter()
    candidate, arrays = search(prepared, conf["search"])
    bls_seconds = perf_counter() - start
    candidate["score"], candidate["block_scatter"], candidate["noise_blocks"] = peak_score(
        prepared, candidate, arrays, cadence_days)
    candidate.update(preprocessing_seconds=preprocessing_seconds,
                     bls_seconds=bls_seconds, total_seconds=preprocessing_seconds + perf_counter() - start)
    return candidate


def preprocess(obs, conf, method):
    started = perf_counter()
    prepared = prepare(obs, {**conf["preprocessing"], "trend_edge_mode": method})
    return prepared, perf_counter() - started


def metrics_for(candidate):
    return {k: v for k, v in candidate.items() if k not in {"events", "signal_type"}}


def cadence_info(prepared, cadence_days):
    adjacent = np.diff(prepared.time) <= cadence_days * 1.5
    diffs = np.diff(prepared.normalized)[adjacent]
    return {
        "usable_cadences": prepared.summary["retained_rows"],
        "baseline_days": prepared.summary["baseline_days"],
        "sampling_coverage": prepared.summary["retained_cadences_over_nominal_grid"],
        "max_gap_days": max((g["duration_days"] for g in prepared.summary["gaps"]), default=0.0),
        "point_noise_ppm": 1e6 * mad_sigma(diffs) / np.sqrt(2) if diffs.size else None,
    }


def acquisition(args):
    target, cache = args
    try:
        obs, meta = fetch(target, cache)
        return {"target": target, "rows": len(obs.time), **meta}
    except Exception as exc:
        return {"target": target, "error": f"{type(exc).__name__}: {exc}"}


def blind_target(args):
    target, cache, conf = args
    result = {"target": target, "methods": {}}
    try:
        obs, meta = fetch(target, cache, offline=True)
    except Exception as exc:
        return {**result, "error": f"{type(exc).__name__}: {exc}"}
    cadence = obs.headers["nominal_cadence_seconds"] / 86400
    result["input_sha256"] = meta["sha256"]
    for method in conf["evaluation"]["methods"]:
        try:
            prepared, prep_seconds = preprocess(obs, conf, method)
            result["methods"][method] = measure(prepared, conf, cadence, prep_seconds)
            result["observation"] = cadence_info(prepared, cadence)
            result["original_cadences"] = len(obs.time)
        except Exception as exc:
            result["methods"][method] = {"error": f"{type(exc).__name__}: {exc}"}
    return result


def snapshots(out, targets, reuse):
    confirmed = [target for target in targets if target["role"] == "confirmed"]
    controls = [target for target in targets if target["role"] == "catalogue_control"]
    quotes = ",".join("'" + t["name"].replace("'", "''") + "'" for t in confirmed)
    toi_ids = ",".join(t["toi"] for t in controls)
    columns = {"ps": (*COLUMNS, "sy_tmag"), "toi": ("toi", "tid", "tfopwg_disp", "pl_orbper")}
    clauses = {"ps": f"pl_name IN ({quotes}) AND default_flag=1 AND tran_flag=1",
               "toi": f"toi IN ({toi_ids})"}
    tables = {}
    for table, schema_columns in columns.items():
        for kind, query in (
            ("schema", f"SELECT column_name,unit FROM TAP_SCHEMA.columns WHERE table_name='{table}'"),
            ("snapshot", f"SELECT {','.join(schema_columns)} FROM {table} WHERE {clauses[table]}"),
        ):
            stem = f"{table}-{kind}"
            csv_path = out / f"{stem}.csv"
            meta_path = out / f"{stem}.json"
            if reuse:
                meta = read_json(reuse / meta_path.name)
                source = reuse / csv_path.name
                if digest(source) != meta["sha256"] or meta["query"] != query:
                    raise ValueError(f"Reference provenance mismatch for {stem}")
                content = source.read_bytes()
            else:
                content, url = tap(query)
                meta = {"query": query, "source": url, "retrieved_at": utc_now()}
            write_bytes(csv_path, content)
            write_json(meta_path, {**meta, "sha256": digest(csv_path)})
            rows = read_csv(content)
            if kind == "schema":
                missing = set(schema_columns) - {row["column_name"].lower() for row in rows}
                if missing:
                    raise ValueError(f"{table} lacks {sorted(missing)}")
            else:
                tables[table] = rows
    return tables


def target_row(target):
    return {key: target[key] for key in ("tic", "name", "role", "sector", "product")}


def compare_confirmed(row, time, candidate, reference, conf):
    if reference is None or reference["tic_id"] != f"TIC {row['tic']}" or not reference["pl_orbper"]:
        return {**row, "outcome": "reference_unavailable"}
    period = float(reference["pl_orbper"])
    system = reference["pl_tsystemref"]
    row.update(reference_period_days=period, reference_depth_ppm=(
        float(reference["pl_trandep"]) * 1e4 if reference["pl_trandep"] else None),
        tmag=float(reference["sy_tmag"]) if reference["sy_tmag"] else None, reference_time_system=system)
    if system.upper().replace("-", "").replace(" ", "").replace("_", "") != "BJDTDB" or not reference["pl_tranmid"]:
        ratio = candidate["period_days"] / period
        tol = conf["evaluation"]["period_relative_tolerance"]
        row.update(outcome="epoch_unavailable", direct_period_match=abs(ratio - 1) <= tol,
                   period_relative_error=abs(ratio - 1),
                   harmonic_factor=next((f for f in conf["evaluation"]["harmonics"]
                                         if abs(ratio / f - 1) <= tol), None))
        return row
    epoch = float(reference["pl_tranmid"]) - BTJD_OFFSET
    duration = float(reference["pl_trandur"] or candidate["duration_hours"])
    return {**row, "reference_epoch_btjd": epoch, "reference_duration_hours": duration,
            "duration_fallback": not reference["pl_trandur"],
            **match_peak(time, candidate, period, epoch, duration / 24, conf["search"], conf["evaluation"])}


def comparison(targets, blind_dir, output, cache, conf, reuse):
    paths = [blind_dir / f"{target['tic']}.json" for target in targets]
    blind = [read_json(path) for path in paths]
    if [item["target"] for item in blind] != targets:
        raise ValueError("Blind target records do not match the frozen manifest")
    write_json(output / "blind-inputs.json", {path.name: digest(path) for path in paths})
    references = snapshots(output, targets, reuse)
    planets = {r["pl_name"]: r for r in references["ps"]}
    controls = {(r["toi"], int(r["tid"])): r for r in references["toi"]}
    summary = []
    for target, record in zip(targets, blind):
        time = None
        if target["role"] == "confirmed" and any("period_days" in c for c in record["methods"].values()):
            obs, meta = fetch(target, cache, offline=True)
            if meta["sha256"] != record["input_sha256"]:
                raise ValueError(f"Cached photometry changed for {target['tic']}")
            time = preprocess(obs, conf, "reflect")[0].time
        for method in conf["evaluation"]["methods"]:
            peak = record["methods"].get(method, {})
            row = {**target_row(target), "method": method, **record.get("observation", {})}
            if "period_days" not in peak:
                summary.append({**row, "outcome": "analysis_failed",
                                "error": record.get("error", peak.get("error", "missing search result"))})
                continue
            row.update(metrics_for(peak))
            row["threshold_crossing"] = (peak["passes_event_coverage"]
                                         and peak["score"] >= conf["evaluation"]["score_threshold"])
            if target["role"] == "confirmed":
                row = compare_confirmed(row, time, peak, planets.get(target["name"]), conf)
            elif target["role"] == "catalogue_control":
                ref = controls.get((target["toi"], target["tic"]), {})
                per = float(ref["pl_orbper"]) if ref.get("pl_orbper") else None
                aligned = None if per is None else abs(peak["period_days"] / per - 1) <= conf["evaluation"]["period_relative_tolerance"]
                row.update(reference_period_days=per, published_disposition=ref.get("tfopwg_disp"),
                           selection_disposition=target["selection_disposition"], direct_period_match=aligned)
            summary.append(row)
    write_json(output / "observations.json", summary)
    write_table(output / "observations.csv", summary)


def plan_identity(target, trial_id, placement, transit, method):
    return {**target_row(target), "trial_id": trial_id, "placement": placement,
            "method": method, **{f"injected_{key}": value for key, value in asdict(transit).items()}}


def injection_target(args):
    target, cache, conf, mode, blind_dir = args
    methods = conf["evaluation"]["methods"]
    record = read_json(blind_dir / f"{target['tic']}.json")
    if target != record["target"]:
        raise ValueError("Injection target does not match archived control")
    obs, provenance = fetch(target, cache, offline=True)
    if provenance["sha256"] != record["input_sha256"]:
        raise ValueError("Injection input does not match the archived control")
    control = {method: preprocess(obs, conf, method)[0] for method in methods}
    baseline = control["reflect"]
    continuum = baseline.summary["normalization_electrons_per_second"]
    cadence = obs.headers["nominal_cadence_seconds"] / 86400
    subsamples = conf["injections"]["exposure_subsamples"]
    obs_info = cadence_info(baseline, cadence)
    rows = []
    depth_rows = []
    for trial_id, arm, transit, edges in plans(baseline, target, conf, mode):
        if transit.epoch_btjd is None:
            rows.extend({**plan_identity(target, trial_id, arm, transit, method), "outcome": "no_eligible_anchor"}
                        for method in methods)
            continue
        changed = inject(obs, conf["preprocessing"]["flux"], transit, continuum, cadence, subsamples)
        duration = transit.duration_days
        for method in methods:
            row = {**plan_identity(target, trial_id, arm, transit, method), **obs_info,
                   "injected_duration_hours": duration * 24}
            try:
                prepared, prep_seconds = preprocess(changed, conf, method)
                candidate = measure(prepared, conf, cadence, prep_seconds)
                template = (prepared.time, transit.period_days, transit.epoch_btjd, duration,
                            conf["search"], conf["evaluation"])
                match = match_peak(template[0], candidate, *template[1:])
                existing = match_peak(template[0], record["methods"][method], *template[1:])
                events, closest = preservation(control[method], prepared, transit, edges, conf["search"],
                                               cadence, subsamples)
                depth_rows.extend({**plan_identity(target, trial_id, arm, transit, method), **event}
                                  for event in events)
                rows.append({**row, **metrics_for(candidate), **match,
                             "nearest_gap_hours": closest, "control_already_matches": existing["outcome"] == "recovered",
                             "n_depth_events": len(events)})
            except Exception as exc:
                rows.append({**row, "outcome": "analysis_failed", "error": f"{type(exc).__name__}: {exc}"})
    return {"target": target, "trials": rows, "depth_events": depth_rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("acquire", "blind", "compare", "smoke", "heldout"))
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--cache", type=Path, default=Path("data/phase3"))
    parser.add_argument("--blind", type=Path, help="Directory containing previously saved blind results")
    parser.add_argument("--reference", type=Path, help="Optional previous reference snapshot directory")
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=3)
    args = parser.parse_args()
    freeze = read_json(DESIGN / "freeze.json")
    if any(digest(Path(path)) != checksum for path, checksum in freeze["sha256"].items()):
        raise ValueError("Manifest, protocol or configuration changed since freeze")
    conf = tomllib.loads(CONFIG.read_text())
    targets = read_json(DESIGN / "targets.json")
    if args.stage in {"compare", "smoke", "heldout"} and args.blind is None:
        parser.error("--blind is required for this stage")
    args.out.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    write_json(args.out / "run.json", {
        "stage": args.stage, "started_at": utc_now(), "freeze": freeze,
        "platform": platform.platform(), "python": platform.python_version(),
        "versions": {p: version(p) for p in ("astropy", "numpy", "scipy")},
        "science_code_sha256": {str(p): digest(p) for p in sorted(Path("science").rglob("*.py"))},
        "workers": args.workers,
    })
    if args.stage == "acquire":
        with ThreadPoolExecutor(args.workers) as pool:
            rows = list(pool.map(acquisition, [(t, args.cache) for t in targets]))
        write_json(args.out / "products.json", rows)
    elif args.stage == "blind":
        with ProcessPoolExecutor(args.workers) as pool:
            for row in pool.map(blind_target, [(t, args.cache, conf) for t in targets]):
                target = row["target"]
                write_json(args.out / f"{target['tic']}.json", row)
                print(target["name"], flush=True)
    elif args.stage == "compare":
        comparison(targets, args.blind, args.out, args.cache, conf, args.reference)
    else:
        role = "development" if args.stage == "smoke" else "held_out"
        cohort = [t for t in targets if t["role"] == role]
        trials, events = [], []
        with ProcessPoolExecutor(args.workers) as pool:
            inputs = [(t, args.cache, conf, args.stage, args.blind) for t in cohort]
            for row in pool.map(injection_target, inputs):
                tic = row["target"]["tic"]
                write_json(args.out / f"host-{tic}.json", row)
                trials.extend(row["trials"])
                events.extend(row["depth_events"])
                print(f"TIC {tic}: {len(row['trials'])} searches", flush=True)
        write_json(args.out / "trials.json", trials)
        write_table(args.out / "trials.csv", trials)
        write_table(args.out / "depth-events.csv", events)
    write_json(args.out / "timing.json", {"elapsed_seconds": perf_counter() - start, "finished_at": utc_now()})


if __name__ == "__main__":
    main()
