"""Catalogue attribution after the clocks and held-out scores have been saved."""
import argparse
import csv

from science.catalogues.nasa import tap
from science.detection.bls import phase_days
from science.multiplanet.fresh import BASE, OUT, read
from science.multiplanet.manifest import clock
from science.storage import digest, utc_now, write_bytes, write_json


def snapshot():
    evaluation_digest=digest(OUT/"evaluation.json")
    names=",".join("'"+h["host"]+"'" for h in read(BASE/"manifest.json")["hosts"])
    cols=("hostname,pl_name,tic_id,default_flag,pl_orbper,pl_tranmid,pl_tsystemref,pl_trandur,"
          "pl_orbpererr1,pl_orbpererr2,pl_tranmiderr1,pl_tranmiderr2,pl_pubdate,rowupdate,pl_refname")
    query=f"SELECT {cols} FROM ps WHERE tran_flag=1 AND hostname IN ({names}) ORDER BY hostname,pl_name"
    data,url=tap(query)
    write_bytes(OUT/"catalogue.csv",data)
    write_json(OUT/"catalogue-receipt.json",dict(url=url,utc=utc_now(),sha256=digest(OUT/"catalogue.csv"),
                                                evaluation_digest=evaluation_digest))


def compare():
    receipt=read(OUT/"catalogue-receipt.json")
    if receipt["evaluation_digest"]!=digest(OUT/"evaluation.json") or receipt["sha256"]!=digest(OUT/"catalogue.csv"):
        raise ValueError("Scoring inputs changed")
    with (OUT/"catalogue.csv").open() as stream:
        records=list(csv.DictReader(stream))
    outcome=[]
    for trained in read(OUT/"clocks.json")["hosts"]:
        group=[r for r in records if r["hostname"]==trained["host"]]
        rows=[]
        for name in sorted({r["pl_name"] for r in group}):
            ref=clock([r for r in group if r["pl_name"]==name])
            row=dict(name=name,reference=ref)
            rows.append(row)
            if ref is None or "error" in trained:
                continue
            for arm in ("seed","refined"):
                k=trained[arm]
                n=round((trained["reference_time_btjd"]-k["epoch_btjd"])/k["period_days"])
                delta=float(phase_days(k["epoch_btjd"]+n*k["period_days"],ref["period"],ref["epoch"]))
                err=abs(k["period_days"]/ref["period"]-1)
                row[arm]=dict(relative_period_error=err,center_error_minutes=delta*1440,
                              match=err<=.005 and abs(delta)<=ref["hours"]/48)
        outcome.append(dict(host=trained["host"],comparisons=rows))
    write_json(OUT/"attribution.json",outcome)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["snapshot","compare"])
    if parser.parse_args().stage=="snapshot":
        snapshot()
    else:
        compare()
