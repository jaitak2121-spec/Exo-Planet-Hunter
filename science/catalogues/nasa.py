"""Timestamped NASA Exoplanet Archive snapshots and post-search comparison."""

import csv

from science.data_access.tess import BTJD_OFFSET
from science.storage import digest, get_public, utc_now, write_bytes, write_json

TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
COLUMNS = (
    "pl_name", "tic_id", "default_flag", "tran_flag", "pl_orbper", "pl_tranmid",
    "pl_tsystemref", "pl_trandur", "pl_trandep", "pl_refname",
)
SCHEMA = "SELECT column_name,unit FROM TAP_SCHEMA.columns WHERE table_name='ps'"


def tap(query):
    return get_public(TAP, params={"query": query, "format": "csv"}, limit=1024**2)


def read_csv(content):
    return list(csv.DictReader(content.decode("utf-8-sig").splitlines()))


def get_reference(planet, tic, out):
    schema, schema_url = tap(SCHEMA)
    if missing := set(COLUMNS) - {row["column_name"].lower() for row in read_csv(schema)}:
        raise ValueError(f"Required TAP columns are unavailable: {sorted(missing)}")
    literal = planet.replace("'", "''")
    query = (f"SELECT {','.join(COLUMNS)} FROM ps WHERE pl_name='{literal}' "
             "AND default_flag=1 AND tran_flag=1")
    content, url = tap(query)
    schema_path = out / "tap-ps-schema.csv"
    table_path = out / "tap-reference.csv"
    write_bytes(schema_path, schema)
    write_bytes(table_path, content)
    metadata = {
        "retrieved_at_utc": utc_now(), "tap_url": TAP, "query": query,
        "source_url": url, "schema_query": SCHEMA, "schema_url": schema_url,
        "schema_sha256": digest(schema_path), "snapshot_sha256": digest(table_path),
    }
    write_json(out / "tap-provenance.json", metadata)
    rows = read_csv(content)
    if len(rows) != 1 or rows[0]["tic_id"] != f"TIC {tic}":
        raise ValueError("Expected exactly one confirmed transiting default row for the configured TIC")
    return rows[0], metadata


def compare(candidate, reference, config):
    period = float(reference["pl_orbper"])
    relative_error = abs(candidate["period_days"] / period - 1)
    result = {
        "planet": reference["pl_name"], "catalogue_period_days": period,
        "relative_period_error": relative_error,
        "period_match": relative_error <= config["period_relative_tolerance"],
        "catalogue_time_standard": reference["pl_tsystemref"],
        "epoch_residual_minutes": None, "epoch_match": None,
        "classification": "epoch unavailable",
    }
    time_standard = reference["pl_tsystemref"].upper()
    if time_standard.replace("_", "").replace(" ", "").replace("-", "") != "BJDTDB":
        return result
    if not reference["pl_tranmid"]:
        return result
    reference_epoch = float(reference["pl_tranmid"]) - BTJD_OFFSET
    cycle = round((candidate["epoch_btjd"] - reference_epoch) / period)
    predicted = reference_epoch + cycle * period
    residual = candidate["epoch_btjd"] - predicted
    match = abs(residual) <= candidate["duration_hours"] / 24 * config["epoch_tolerance_durations"]
    result.update({
        "catalogue_epoch_btjd": reference_epoch, "catalogue_epoch_propagated_btjd": predicted,
        "epoch_residual_minutes": residual * 1440, "epoch_match": match,
        "classification": "known confirmed planet match" if match and result["period_match"]
        else "reference mismatch",
    })
    return result
