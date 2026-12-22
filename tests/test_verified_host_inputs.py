from science.multiplanet import verified_host_search as search


def test_prior_ml_exclusions_work_from_checkout_without_ml_directory():
    snapshot = search.read(search.PRIOR_ML_TICS)
    pilot, followup = (set(row["tics"]) for row in snapshot["sources"])
    assert len(pilot) == 143
    assert len(followup) == 320
    assert pilot.isdisjoint(followup)
    assert pilot | followup <= search.prior_tics()


def test_archived_cohort_still_accepts_original_source_hashes():
    plan = search.read(search.MANIFEST)
    assert plan["sources"] == search.hashes()


def test_clean_checkout_screen_preserves_all_thirteen_decisions(tmp_path, monkeypatch):
    archived = search.read(search.MANIFEST)
    snapshot = (search.BASE / "catalogue.csv").read_bytes()
    receipts = {receipt["product"]: receipt for row in archived["hosts"]
                for receipt in row.get("training_headers", [])}
    monkeypatch.setattr(search, "BASE", tmp_path)
    monkeypatch.setattr(search, "MANIFEST", tmp_path / "manifest.json")
    monkeypatch.setattr(search, "tap", lambda query: (snapshot, archived["catalogue_url"]))
    monkeypatch.setattr(search, "acquire", lambda spec: receipts[spec["product"]])
    search.screen()
    assert search.read(search.MANIFEST)["hosts"] == archived["hosts"]
