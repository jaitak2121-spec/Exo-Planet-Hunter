"""Present every frozen host with paired test and post-test attribution outcomes."""
from science.benchmark.run import write_table
from science.multiplanet.fresh import BASE, OUT, read


def main():
    manifest=read(BASE/"manifest.json")
    scored=read(OUT/"evaluation.json")["rows"]
    refs={r["host"]:r["comparisons"] for r in read(OUT/"attribution.json")}
    clocks={r["host"]:r for r in read(OUT/"clocks.json")["hosts"]}
    table=[]
    for h in manifest["hosts"]:
        host=h["host"]
        c=clocks[host]
        matches=[r["name"] for r in refs[host] if r.get("refined",{}).get("match")]
        missing=[r["name"] for r in refs[host] if not r["reference"]]
        row=dict(host=host,training="/".join(str(s["sector"]) for s in h["training"]),
                 seed_days=c.get("seed",{}).get("period_days"),refined_days=c.get("refined",{}).get("period_days"),
                 matched="; ".join(matches),missing_clocks="; ".join(missing))
        for test in scored:
            if test["host"]!=host:
                continue
            role=test["role"]
            row[role+"_sector"]=test["sector"]
            for arm in ("seed","refined"):
                m=test.get("measurements",{}).get(arm)
                row[role+"_"+arm]=("unavailable" if m is None else "pass" if m["passes"] else
                                    "insufficient" if m["contrast"] is None else "below")
        table.append(row)
    write_table(OUT/"hosts.csv",table)
    print((OUT/"hosts.csv").read_text())


if __name__=="__main__":
    main()
