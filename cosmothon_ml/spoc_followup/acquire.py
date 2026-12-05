"""Match archived SPOC TPS triggers to catalogue labels and freeze a fresh evaluation cohort."""
import argparse
import csv
import hashlib
import json
import math
import re
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astroquery.mast import Observations

from cosmothon_ml.acquire import DATA as PILOT_DATA
from cosmothon_ml.acquire import digest, write

HERE = Path(__file__).parent
CACHE = Path("data/cosmothon-spoc")
INVENTORY = CACHE / "inventory"
ARCHIVE = "https://stpubdata.s3.amazonaws.com/tess/public/tid"
DELIVERIES = "https://archive.stsci.edu/missions/tess/download_scripts/sector"
SECTORS = range(1, 97)
QUOTAS = {"confirmed": 160, "FP": 160, "FA": 80}
DV_NAME = re.compile(r"tess\d{13}-s(\d{4})-s(\d{4})-(\d{16})-\d+_dvr.xml")
LC_NAME = re.compile(r"tess\d{13}-s(\d{4})-(\d{16})-(\d+)-s")


def get(url, path, marker):
    if path.exists():
        return path
    for attempt in range(3):
        try:
            response = requests.get(url, timeout=(8, 40))
            response.raise_for_status()
            if marker not in response.content[:300000]:
                raise ValueError(f"Unexpected payload at {url}")
            part = path.with_suffix(".part")
            part.write_bytes(response.content)
            part.replace(path)
            return path
        except (requests.RequestException, ValueError):
            if attempt == 2:
                raise
            time.sleep(0.3 * (attempt + 1))


def fetch_inventory(sector):
    name = f"tesscurl_sector_{sector}_dv.sh"
    path = INVENTORY / f"s{sector:04d}-dv.txt"
    url = f"{DELIVERIES}/{name}"
    try:
        get(url, path, b"_dvr.xml")
        return dict(sector=sector, url=url, sha256=digest(path))
    except (requests.RequestException, ValueError) as exc:
        return dict(sector=sector, url=url, error=str(exc))


def product_url(tic, sector, name):
    digits = f"{tic:016d}"
    groups = "/".join(digits[i:i + 4] for i in range(0, 16, 4))
    return f"{ARCHIVE}/s{sector:04d}/{groups}/{name}"


def sky_vector(row):
    ra, dec = np.deg2rad([float(row["ra"]), float(row["dec"])])
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def close_sky(position, others):
    return bool(len(others) and np.any(np.linalg.norm(others - position, axis=1) < np.deg2rad(3 / 3600)))


def catalogue():
    pilot = json.loads((PILOT_DATA / "manifest.json").read_text())["rows"]
    for name, key in (("confirmed.csv", "PS"), ("toi.csv", "TOI")):
        expected = json.loads((PILOT_DATA / "manifest.json").read_text())["sources"][key]["sha256"]
        if digest(PILOT_DATA / name) != expected:
            raise ValueError(f"Changed catalogue snapshot: {name}")
    prior_tics = {r["tic"] for r in pilot}
    prior_sky = np.array([sky_vector(r) for r in pilot])
    planets = defaultdict(list)
    with (PILOT_DATA / "confirmed.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["tic_id"].startswith("TIC ") and row["pl_orbper"]:
                planets[int(row["tic_id"].split()[1])].append(float(row["pl_orbper"]))
    refs = defaultdict(list)
    with (PILOT_DATA / "toi.csv").open() as stream:
        for row in csv.DictReader(stream):
            if not all(row.get(k) for k in ("tid", "ra", "dec", "pl_orbper", "pl_tranmid", "pl_trandurh")):
                continue
            tic = int(row["tid"])
            if tic in prior_tics or close_sky(sky_vector(row), prior_sky):
                continue
            p, e, hours = (float(row[k]) for k in ("pl_orbper", "pl_tranmid", "pl_trandurh"))
            if not 2457000 < e < 2465000 or not (0 < hours / 24 / p < .15):
                continue
            disposition = row["tfopwg_disp"]
            group = "confirmed" if disposition in ("CP", "KP") else disposition
            # Retain unresolved references for detecting ambiguity during linkage.
            matches = sum(abs(x / p - 1) <= .01 for x in planets[tic])
            approved = (matches == 1 if group == "confirmed" else group in ("FP", "FA") and matches == 0)
            refs[tic].append(dict(toi=row["toi"], label=group, disposition=disposition,
                                  catalogue_period=p, catalogue_epoch=e - 2457000, catalogue_hours=hours,
                                  ra=float(row["ra"]), dec=float(row["dec"]), approved=approved))
    return {k: rows for k, rows in refs.items() if any(r["approved"] for r in rows)}, planets


def tps_fields(path, tic):
    root = ET.parse(path).getroot()
    if root.tag.rsplit("}", 1)[-1] != "dvTargetResults" or int(root.attrib["ticId"]) != tic:
        raise ValueError("DV XML identity mismatch")
    for candidate in root.findall("./{*}planetResults/{*}planetCandidate"):
        a = candidate.attrib
        row = dict(tce=int(a["planetNumber"]), period=float(a["orbitalPeriodInDays"]),
                   epoch=float(a["epochTjd"]), hours=float(a["trialTransitPulseDurationInHours"]))
        if not all(math.isfinite(v) for v in row.values()):
            raise ValueError("Non-finite TPS clock")
        yield row


def linkage(trigger, reference):
    p, e, hours = (trigger[k] for k in ("period", "epoch", "hours"))
    ref_p = reference["catalogue_period"]
    phase_days = abs((e - reference["catalogue_epoch"] + ref_p / 2) % ref_p - ref_p / 2)
    limit = min(.2 * p, max(.06, reference["catalogue_hours"] / 24, hours / 24))
    ratio = abs(p / ref_p - 1)
    return (ratio, phase_days, limit) if ratio <= .01 and phase_days <= limit else None


def inspect_host(task):
    tic, deliveries, refs, planets = task
    ledger = []
    for sector, name in deliveries[:5]:
        url = product_url(tic, sector, name)
        source = dict(tic=tic, sector=sector, dv=name, dv_url=url)
        try:
            source_path = get(url, CACHE / "xml" / name, b"dvTargetResults")
            source["dv_sha256"] = digest(source_path)
            triggers = list(tps_fields(source_path, tic))
        except (requests.RequestException, ValueError, ET.ParseError, KeyError) as exc:
            ledger.append(dict(source, status="xml_error", detail=str(exc)))
            continue
        associations = []
        for trigger in triggers:
            p = trigger["period"]
            if not .5 <= p <= 12 or not 0 < trigger["hours"] / 24 / p < .15 or trigger["epoch"] <= 0:
                continue
            for reference in refs:
                agreement = linkage(trigger, reference)
                if agreement is not None:
                    associations.append((trigger, reference, agreement))
        trigger_counts = Counter(t["tce"] for t, _, _ in associations)
        toi_counts = Counter(r["toi"] for _, r, _ in associations)
        eligible = []
        for trigger, reference, (ratio, phase, limit) in associations:
            if trigger_counts[trigger["tce"]] != 1 or toi_counts[reference["toi"]] != 1:
                continue
            label = reference["label"]
            if not reference["approved"] or (label != "confirmed" and any(
                abs(x / trigger["period"] - 1) <= .01 for x in planets
            )):
                continue
            eligible.append(dict(source, **trigger, **{k: v for k, v in reference.items() if k != "approved"},
                                 period_fraction_error=ratio, phase_error_days=phase, phase_limit_days=limit))
        ledger.append(dict(source, status="matched" if eligible else "no_unique_approved_match",
                           triggers=len(triggers), links=len(associations), eligible=len(eligible)))
        if eligible:
            return min(eligible, key=lambda row: row["tce"]), ledger
    return None, ledger


def shortlist():
    INVENTORY.mkdir(parents=True, exist_ok=True)
    (CACHE / "xml").mkdir(exist_ok=True)
    with ThreadPoolExecutor(16) as pool:
        records = list(pool.map(fetch_inventory, SECTORS))
    write(HERE / "inventory.json", records)
    if any("error" in r for r in records):
        missing = [r["sector"] for r in records if "error" in r]
        print(f"Unavailable sector inventories: {missing}", flush=True)
    refs, planets = catalogue()
    deliveries = defaultdict(dict)
    for record in records:
        if "sha256" not in record:
            continue
        sector = record["sector"]
        path = INVENTORY / f"s{sector:04d}-dv.txt"
        for match in DV_NAME.finditer(path.read_text()):
            a, b, tic = map(int, match.groups())
            if a == b == sector and tic in refs:
                deliveries[tic][sector] = max(deliveries[tic].get(sector, ""), match.group())
    tasks = [(tic, sorted(rows.items()), refs[tic], planets[tic]) for tic, rows in sorted(deliveries.items())]
    print(f"Inspecting {len(tasks)} candidate hosts in TPS XML", flush=True)
    matches, audit = [], []
    with ThreadPoolExecutor(24) as pool:
        for i, (match, ledger) in enumerate(pool.map(inspect_host, tasks), 1):
            audit.extend(ledger)
            if match is not None:
                matches.append(match)
            if i % 100 == 0:
                print(f"XML hosts {i}/{len(tasks)}, linked {len(matches)}", flush=True)
    write(HERE / "matches.json", matches)
    write(HERE / "linkage-ledger.json", audit)
    print("Matched counts", Counter(row["label"] for row in matches), flush=True)


def light_curve_inventory(rows):
    keys = {(r["tic"], r["sector"]) for r in rows}
    tics = sorted({tic for tic, _ in keys})
    found = defaultdict(list)
    for start in range(0, len(tics), 65):
        batch = tics[start:start + 65]
        for attempt in range(3):
            try:
                observations = Observations.query_criteria(obs_collection="TESS", provenance_name="SPOC",
                    target_name=list(map(str, batch)), t_exptime=[119, 121], dataproduct_type="timeseries",
                    dataRights="PUBLIC")
                break
            except (requests.RequestException, OSError):
                if attempt == 2:
                    raise
        for obs_id in map(str, observations["obs_id"]):
            match = LC_NAME.fullmatch(obs_id)
            if match:
                sector, tic, version = map(int, match.groups())
                if (tic, sector) in keys:
                    found[tic, sector].append((version, obs_id + "_lc.fits"))
    return {key: max(values)[1] for key, values in found.items()}


def freeze():
    matches = json.loads((HERE / "matches.json").read_text())
    rows = []
    positions = []
    for label, quota in QUOTAS.items():
        group = sorted((r for r in matches if r["label"] == label),
                       key=lambda r: hashlib.sha256(f"exohunter-spoc-v1:{r['tic']}".encode()).hexdigest())
        kept = 0
        for row in group:
            position = sky_vector(row)
            if close_sky(position, np.asarray(positions)):
                continue
            rows.append(row)
            positions.append(position)
            kept += 1
            if kept == quota:
                break
    inventory = light_curve_inventory(rows)
    for row in rows:
        product = inventory.get((row["tic"], row["sector"]))
        row.update(product=product, fits_url=product_url(row["tic"], row["sector"], product) if product else None)
    write(HERE / "manifest.json", rows)
    print("Frozen", Counter(r["label"] for r in rows), "with products", len(inventory), flush=True)


def photometry(row):
    record = dict(tic=row["tic"], product=row["product"], url=row["fits_url"])
    if record["url"] is None:
        return dict(record, error="Same-sector 120-second SPOC light curve absent from MAST inventory")
    try:
        path = get(record["url"], CACHE / "fits" / record["product"], b"SIMPLE")
        return dict(record, sha256=digest(path))
    except (requests.RequestException, ValueError) as exc:
        return dict(record, error=str(exc))


def restore_xml(row):
    path = get(row["dv_url"], CACHE / "xml" / row["dv"], b"dvTargetResults")
    if digest(path) != row["dv_sha256"]:
        raise ValueError(f"Archived XML differs from frozen input: {row['dv']}")


def restore():
    # Keep the original trigger/photometry ledgers authoritative on a cold replay.
    (CACHE / "xml").mkdir(parents=True, exist_ok=True)
    (CACHE / "fits").mkdir(parents=True, exist_ok=True)
    receipts = {r["tic"]: r for r in json.loads((HERE / "fits-receipts.json").read_text())}
    rows = json.loads((HERE / "manifest.json").read_text())

    def restore_row(row):
        expected = receipts[row["tic"]]
        if "sha256" not in expected:
            return
        restore_xml(row)
        if photometry(row) != expected:
            raise ValueError(f"Archived FITS differs from frozen input for TIC {row['tic']}")

    with ThreadPoolExecutor(12) as pool:
        list(pool.map(restore_row, rows))


def download():
    (CACHE / "fits").mkdir(parents=True, exist_ok=True)
    rows = json.loads((HERE / "manifest.json").read_text())
    with ThreadPoolExecutor(12) as pool:
        receipts = list(pool.map(photometry, rows))
    write(HERE / "fits-receipts.json", receipts)
    print("Downloaded", sum("sha256" in r for r in receipts), "of", len(rows), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("shortlist", "freeze", "download", "restore"))
    args = parser.parse_args()
    {"shortlist": shortlist, "freeze": freeze, "download": download, "restore": restore}[args.stage]()
