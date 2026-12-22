import json
import os
import shutil
import subprocess
import sys

import pytest

from science.data_access import tess
from science.reproduce_wasp18 import ARCHIVE, ROOT, compare_replay, verify_inputs


def test_archived_inputs_and_replay_baseline():
    _, expected = verify_inputs()
    report = compare_replay(ARCHIVE, ARCHIVE, expected)
    assert report["coverage"]["observed_events"] == 28
    assert report["coverage"]["expected_events_overlapping_baseline"] == 29


def test_incomplete_lock_is_rejected(tmp_path):
    path = tmp_path / "input-lock.json"
    path.write_text('{"sha256": {}}')
    with pytest.raises(ValueError, match="complete archived inputs"):
        verify_inputs(lock=path)


@pytest.mark.parametrize("contents", [None, b"modified catalogue"])
def test_missing_or_corrupt_archived_reference(tmp_path, contents):
    archive = tmp_path / "reference"
    shutil.copytree(ARCHIVE, archive)
    path = archive / "tap-reference.csv"
    if contents is None:
        path.unlink()
        with pytest.raises(FileNotFoundError, match="tap-reference"):
            verify_inputs(archive)
    else:
        path.write_bytes(contents)
        with pytest.raises(ValueError, match="checksum mismatch.*tap-reference"):
            verify_inputs(archive)


def test_missing_offline_fits_does_not_download(tmp_path, monkeypatch):
    spec, expected = verify_inputs()

    def unexpected_download(*args, **kwargs):
        pytest.fail("Offline replay attempted to download data")

    monkeypatch.setattr(tess, "get_public", unexpected_download)
    with pytest.raises(FileNotFoundError, match="No verified FITS"):
        tess.fetch(spec, tmp_path, offline=True, expected_sha256=expected)


def test_unpinned_fits_is_rejected_before_cache_write(tmp_path, monkeypatch):
    spec, expected = verify_inputs()
    monkeypatch.setattr(tess, "get_public", lambda url, **kwargs: (b"corrupted download", url))
    with pytest.raises(ValueError, match="Archived FITS checksum mismatch"):
        tess.fetch(spec, tmp_path, expected_sha256=expected)
    assert not list(tmp_path.iterdir())


def test_self_consistent_cache_must_still_match_archived_fits(tmp_path):
    spec, expected = verify_inputs()
    path = tmp_path / spec["product"]
    path.write_bytes(b"unexpected local bytes")
    url = tess.product_url(spec["tic"], spec["sector"], spec["product"])
    (tmp_path / f"{path.name}.json").write_text(json.dumps({"sha256": tess.digest(path), "source_url": url}))
    with pytest.raises(ValueError, match="Archived FITS checksum mismatch"):
        tess.fetch(spec, tmp_path, offline=True, expected_sha256=expected)


@pytest.mark.parametrize("field, change", [
    ("period_days", 1e-5), ("epoch_btjd", 1e-5), ("depth_fraction", 1e-5), ("observed_events", -1)
])
def test_changed_scientific_output_fails_validation(tmp_path, field, change):
    for name in ("blind-search.json", "observation.json", "catalogue-comparison.json"):
        shutil.copyfile(ARCHIVE / name, tmp_path / name)
    path = tmp_path / "blind-search.json"
    result = json.loads(path.read_text())
    result["candidate"][field] += change
    path.write_text(json.dumps(result))
    _, expected = verify_inputs()
    with pytest.raises(ValueError, match=field if field != "observed_events" else "event coverage"):
        compare_replay(tmp_path, ARCHIVE, expected)


@pytest.mark.network
def test_empty_cache_pinned_replay_then_offline(tmp_path):
    env = {**os.environ, "MPLBACKEND": "Agg", "MPLCONFIGDIR": str(tmp_path / "mpl")}
    command = [sys.executable, "-m", "science.reproduce_wasp18", "--cache", str(tmp_path / "cache")]
    reports = []
    for folder, flags in (("first", []), ("offline", ["--offline"])):
        out = tmp_path / folder
        subprocess.run([*command, "--out", str(out), *flags], cwd=ROOT, env=env, check=True, timeout=125)
        reports.append(json.loads((out / "reproduction-check.json").read_text()))
    assert reports[0] == reports[1]
