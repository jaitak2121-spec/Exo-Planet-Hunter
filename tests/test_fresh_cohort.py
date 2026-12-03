from science.multiplanet.fresh import BASE, read, tests as evaluation_products


def test_new_host_assignments_are_disjoint_and_chronological():
    manifest=read(BASE/"manifest.json")
    previous={h["tic"] for h in read(BASE.parent/"search.json")}
    products=set()
    for host in manifest["hosts"]:
        assert host["tic"] not in previous
        sectors=next(row["sectors"] for row in manifest["screen"] if row["host"]==host["host"])
        assert [p["sector"] for p in host["training"]]==sectors[:2]
        held=evaluation_products(host)
        assert held[0][1]["sector"]==sectors[2]
        expected=[sectors[2]] if len(sectors)==3 else [sectors[2],sectors[-1]]
        assert [p["sector"] for _,p in held]==expected
        for p in host["training"]+[p for _,p in held]:
            assert p["product"] not in products
            products.add(p["product"])
