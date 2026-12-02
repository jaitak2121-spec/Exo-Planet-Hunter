"""Build the pre-detection manifest from identity CSVs and MAST sector inventories."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import re

PRODUCT = re.compile(r"tess\d{13}-s(\d{4})-(\d{16})-\d{4}-[a-z]_lc\.fits")
SECTORS = (1, 2, 3, 4, 7, 9, 17, 29)
SEED = "37139"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path, help="Directory with identity CSVs and inventories/*.txt")
    args = p.parse_args()
    inventories = {}
    for path in sorted((args.inputs / "inventories").glob("*.txt")):
        items = {match.group(0): int(match[2]) for match in PRODUCT.finditer(path.read_text())}
        if items:
            inventories[int(path.stem)] = items
    identity = list(csv.DictReader((args.inputs / "identities.csv").read_text().splitlines()))
    catalogue_controls = list(csv.DictReader((args.inputs / "control-identities.csv").read_text().splitlines()))
    seen = {100100827}
    result = []

    def add(tic, role, name, reason, sector=None, **metadata):
        candidates = sorted((s, product) for s, products in inventories.items() if sector in (s, None)
                            for product, tid in products.items() if tid == tic)
        if not candidates:
            return False
        s, product = candidates[0]
        result.append(dict(tic=tic, sector=s, product=product, cadence_seconds=120, role=role,
                           name=name, selection_reason=reason, **metadata))
        seen.add(tic)
        return True

    giants = {"WASP-4 b", "WASP-19 b", "WASP-43 b", "WASP-62 b", "WASP-96 b", "WASP-121 b"}
    for row in sorted(identity, key=lambda row: row["pl_name"]):
        name = row["pl_name"]
        reason = "Strong giant-planet positive control" if name in giants else "Small-planet challenge"
        if name == "TOI-700 d":
            reason = "Long-period single-sector coverage challenge"
        if not add(int(row["tic_id"].split()[1]), "confirmed", name, reason, tmag=float(row["sy_tmag"])):
            raise ValueError(f"No inventory product for {name}")

    control_counts = {"FP": 0, "FA": 0}
    for row in sorted(catalogue_controls, key=lambda row: float(row["toi"])):
        tic, toi, disposition = int(row["tid"]), row["toi"], row["tfopwg_disp"]
        if tic in seen or control_counts[disposition] >= {"FP": 4, "FA": 2}[disposition]:
            continue
        if add(tic, "catalogue_control", f"TOI {toi}",
               "First unique archived control in disposition stratum by TOI number",
               toi=toi, selection_disposition=disposition):
            control_counts[disposition] += 1
    if control_counts != {"FP": 4, "FA": 2}:
        raise ValueError(f"Incomplete control strata: {control_counts}")

    for index, sector in enumerate(SECTORS):
        eligible = ((sha256(f"{SEED}:{product}".encode()).hexdigest(), tic)
                    for product, tic in inventories[sector].items() if tic not in seen)
        _, tic = min(eligible)
        role = "development" if index < 2 else "held_out"
        add(tic, role, f"TIC {tic}", "Seeded archive-product ordering; astrophysical status unverified", sector)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
