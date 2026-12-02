"""Score saved blind peaks against a supplemental, explicit BJD-TDB ephemeris."""

import argparse
from pathlib import Path
import tomllib

from science.benchmark.run import (CONFIG, DESIGN, compare_confirmed, preprocess,
                                   read_json, write_table)
from science.catalogues.nasa import COLUMNS, read_csv, tap
from science.data_access.tess import fetch
from science.storage import digest, utc_now, write_bytes, write_json


def explicit_epoch(row):
    return (row["pl_tsystemref"].upper().replace("-", "").replace(" ", "").replace("_", "") == "BJDTDB"
            and bool(row["pl_orbper"]) and bool(row["pl_tranmid"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=Path("reports/phase3"))
    p.add_argument("--cache", type=Path, default=Path("data/phase3"))
    p.add_argument("--snapshot", type=Path, help="Verified archive from a previous supplemental run")
    args = p.parse_args()
    out = args.results / "supplemental"
    out.mkdir(exist_ok=False)
    targets = read_json(DESIGN / "targets.json")
    confirmed = {t["tic"]: t for t in targets if t["role"] == "confirmed"}
    primary = args.results / "catalogue"
    previous = read_csv((primary / "ps-snapshot.csv").read_bytes())
    default = {r["pl_name"]: r for r in previous}
    quoted = ",".join("'" + t["name"].replace("'", "''") + "'" for t in confirmed.values())
    columns = (*COLUMNS, "sy_tmag", "pl_pubdate", "rowupdate")
    actual_columns = {row["column_name"].lower() for row in read_csv((primary / "ps-schema.csv").read_bytes())}
    if set(columns) - actual_columns:
        raise ValueError("Supplemental columns missing from archived schema")
    query = f"SELECT {','.join(columns)} FROM ps WHERE pl_name IN ({quoted}) AND tran_flag=1"
    if args.snapshot is None:
        content, url = tap(query)
        provenance = {"query": query, "source": url, "retrieved_at": utc_now()}
    else:
        provenance = read_json(args.snapshot / "provenance.json")
        source = args.snapshot / "ps-alternatives.csv"
        if digest(source) != provenance["sha256"] or provenance["query"] != query:
            raise ValueError("Supplemental reference checksum or query mismatch")
        content = source.read_bytes()
    path = out / "ps-alternatives.csv"
    write_bytes(path, content)
    write_json(out / "provenance.json", {**provenance, "sha256": digest(path),
                                        "primary_snapshot_sha256": digest(primary / "ps-snapshot.csv"),
                                        "protocol_sha256": digest(DESIGN / "SUPPLEMENTAL_EPHEMERIDES.md")})
    alternatives = read_csv(content)
    conf = tomllib.loads(CONFIG.read_text())
    rows = read_json(primary / "observations.json")
    output = []
    for tic, target in confirmed.items():
        name = target["name"]
        base = default.get(name)
        candidates = [r for r in alternatives if r["pl_name"] == name and r["tic_id"] == f"TIC {tic}"
                      and explicit_epoch(r)]
        ref = base if base and explicit_epoch(base) else max(
            candidates, key=lambda r: (r["pl_pubdate"], r["rowupdate"], r["pl_refname"],
                                       r["pl_orbper"], r["pl_tranmid"]), default=None)
        original_rows = [r for r in rows if r["tic"] == tic]
        if ref is None or not any("period_days" in r for r in original_rows):
            output.extend({**r, "ephemeris_choice": "unavailable"} for r in original_rows)
            continue
        obs, meta = fetch(target, args.cache, offline=True)
        record = read_json(args.results / "blind" / f"{tic}.json")
        if meta["sha256"] != record["input_sha256"]:
            raise ValueError(f"Observation changed for TIC {tic}")
        time = preprocess(obs, conf, "reflect")[0].time
        for primary_row in original_rows:
            row = dict(primary_row)
            if "period_days" in row:
                row = compare_confirmed(row, time, row, ref, conf)
            row.update(ephemeris_choice="default" if ref is base else "explicit_alternate",
                       primary_outcome=primary_row["outcome"], ephemeris_reference=ref["pl_refname"])
            output.append(row)
    write_json(out / "observations.json", output)
    write_table(out / "observations.csv", output)


if __name__ == "__main__":
    main()
