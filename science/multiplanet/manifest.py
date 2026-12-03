"""Build separate search and scoring inputs from a frozen catalogue and inventories."""
import argparse
import csv
import json
import re
from pathlib import Path
from science.storage import write_json
from science.multiplanet.catalogue import BASE


def clock(rows):
    ordered = sorted(rows,key=lambda r:(r["default_flag"],r["pl_pubdate"],r["rowupdate"],r["pl_refname"]),reverse=True)
    valid = [r for r in ordered if r["pl_tsystemref"]=="BJD-TDB" and r["pl_orbper"] and r["pl_tranmid"]]
    if not valid:
        return None
    r = valid[0]
    duration = next((s for s in [r,*ordered] if s["pl_trandur"] and float(s["pl_trandur"])>0),None)
    def error(key):
        v = [abs(float(r[key+suffix])) for suffix in ("err1","err2") if r[key+suffix]]
        return max(v) if v else None
    return dict(name=r["pl_name"],period=float(r["pl_orbper"]),epoch=float(r["pl_tranmid"])-2457000,
                hours=float(duration["pl_trandur"]) if duration else 2.,duration_source=duration["pl_refname"] if duration else "fallback",
                period_error=error("pl_orbper"),epoch_error=error("pl_tranmid"),source=r["pl_refname"])


def main(directory):
    systems=json.loads((BASE/"systems.json").read_text())
    with (BASE/"ps.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    inventories={}
    for path in sorted(directory.glob("*.txt")):
        for product,sector,tic in re.findall(r"(tess\d{13}-s(\d{4})-(\d{16})-\d{4}-[a-z]_lc\.fits)",path.read_text()):
            inventories.setdefault(int(tic),{})[int(sector)]=product
    old={r["name"]:r for r in json.loads(Path("experiments/phase3/targets.json").read_text())}
    specs=[]
    truth={}
    for host,(target,split) in systems.items():
        group=[r for r in rows if r["hostname"]==host]
        tic=int(next(r["tic_id"] for r in group if r["tic_id"]).split()[-1])
        planets={name:clock([r for r in group if r["pl_name"]==name]) for name in sorted({r["pl_name"] for r in group})}
        truth[host]=planets.pop(target)
        sector=old[target]["sector"] if target in old else min(inventories.get(tic,{0:None}))
        products=[dict(product=name,sector=s,tic=tic,cadence_seconds=120) for s,name in sorted(inventories.get(tic,{}).items()) if s>=sector][:2]
        specs.append(dict(host=host,tic=tic,split=split,products=products,companions=[p for p in planets.values() if p],
                          missing_clocks=[k for k,v in planets.items() if not v]))
    write_json(BASE/"search.json",specs)
    write_json(BASE/"withheld.json",truth)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("inventories",type=Path)
    main(parser.parse_args().inventories)
