from pathlib import Path
import json
import os
import subprocess
import sys

import pytest


@pytest.mark.network
def test_public_mast_to_nasa(tmp_path):
    root = Path(__file__).resolve().parents[1]
    out = tmp_path / "result"
    env = {**os.environ, "MPLCONFIGDIR": str(tmp_path / "matplotlib")}
    subprocess.run(
        [sys.executable, "-m", "science", "analyze", "--cache", str(tmp_path / "raw"), "--out", str(out)],
        cwd=root, env=env, check=True, timeout=180,
    )
    result = json.loads((out / "catalogue-comparison.json").read_text())
    assert result["meets_smoke_test_recovery_criteria"]
    assert (out / "original-light-curve.png").stat().st_size > 0
    assert (out / "blind-search.png").stat().st_size > 0
