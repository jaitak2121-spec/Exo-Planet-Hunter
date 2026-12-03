"""Acquire a bounded public PS snapshot for the fixed twelve hosts."""
import json
from pathlib import Path
from science.catalogues.nasa import tap
from science.storage import digest, utc_now, write_bytes, write_json

BASE = Path("experiments/phase6")
if __name__ == "__main__":
    names = ",".join("'" + h + "'" for h in json.loads((BASE/"systems.json").read_text()))
    columns = ("hostname,pl_name,tic_id,default_flag,pl_orbper,pl_tranmid,pl_tsystemref,"
               "pl_trandur,pl_orbpererr1,pl_orbpererr2,pl_tranmiderr1,pl_tranmiderr2,"
               "pl_pubdate,rowupdate,pl_refname")
    query = f"SELECT {columns} FROM ps WHERE tran_flag=1 AND hostname IN ({names}) ORDER BY hostname,pl_name"
    body,url = tap(query)
    path = BASE/"ps.csv"
    write_bytes(path,body)
    write_json(BASE/"snapshot.json",dict(query=query,url=url,utc=utc_now(),sha256=digest(path)))
