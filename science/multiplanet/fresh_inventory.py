"""Metadata-only cohort selection; no observation flux or reference clocks."""
import csv
import json
import re
from pathlib import Path

from astroquery.mast import Observations

from science.catalogues.nasa import tap
from science.storage import utc_now, write_bytes, write_json

BASE = Path("experiments/phase6/fresh")
POOL = ("AU Mic","HD 63433","HD 63935","HD 110067","HD 260655","HD 106315","TOI-1130",
        "TOI-1238","TOI-1749","TOI-2096","TOI-216","TOI-2076","TOI-451","TOI-1759",
        "TOI-836","TOI-560","TOI-763","TOI-942")


def main():
    names=",".join(f"'{h}'" for h in POOL)
    query=f"SELECT hostname,pl_name,tic_id FROM ps WHERE default_flag=1 AND tran_flag=1 AND hostname IN ({names})"
    body,url=tap(query)
    write_bytes(BASE/"identities.csv",body)
    records=list(csv.DictReader(body.decode().splitlines()))
    pattern=r"tess\d{13}-s\d{4}-(\d{16})-"
    old={int(m[1]) for f in Path("data").rglob("*.fits") if (m:=re.match(pattern,f.name))}
    for path in ("experiments/phase3/targets.json","experiments/phase6/search.json"):
        old.update(s["tic"] for s in json.loads(Path(path).read_text()))
    hosts,screen=[],[]
    for host in POOL:
        rows=[r for r in records if r["hostname"]==host]
        planets=sorted({r["pl_name"] for r in rows})
        tics={int(r["tic_id"].split()[-1]) for r in rows if r["tic_id"]}
        row=dict(host=host,planets=planets)
        screen.append(row)
        if len(hosts)==10:
            row["status"]="cap reached"
            continue
        if len(planets)<2 or host+" b" not in planets or len(tics)!=1 or tics & old:
            row["status"]="identity, multiplicity or freshness exclusion"
            continue
        tic=tics.pop()
        observations=Observations.query_criteria(obs_collection="TESS",provenance_name="SPOC",target_name=str(tic),
                            t_exptime=[119,121],dataproduct_type="timeseries",dataRights="PUBLIC")
        versions={}
        for oid in map(str,observations["obs_id"]):
            m=re.fullmatch(rf"tess\d{{13}}-s(\d{{4}})-{tic:016d}-(\d{{4}})-s",oid)
            if m:
                sector,version=map(int,m.groups())
                versions.setdefault(sector,[]).append((version,oid+"_lc.fits"))
        products=[dict(sector=s,product=max(versions[s])[1],tic=tic,cadence_seconds=120) for s in sorted(versions)]
        row.update(tic=tic,sectors=sorted(versions))
        if len(products)<3:
            row["status"]="insufficient sectors"
            continue
        row["status"]="included"
        hosts.append(dict(host=host,tic=tic,training=products[:2],primary=products[2],
                          secondary=products[-1] if len(products)>3 else None))
    write_json(BASE/"manifest.json",dict(query_url=url,utc=utc_now(),screen=screen,hosts=hosts))


if __name__=="__main__":
    main()
