import json
from pathlib import Path

import numpy as np

from science.multiplanet.search import companion_windows


def test_companion_input_has_no_withheld_clock():
    root=Path("experiments/phase6")
    assignments=json.loads((root/"systems.json").read_text())
    for s in json.loads((root/"search.json").read_text()):
        target=assignments[s["host"]][0]
        assert all(c["name"] != target for c in s["companions"])
        assert set(s)=={"host","tic","split","products","companions","missing_clocks"}


def test_union_and_uncertainty_growth():
    c=dict(name="test c",period=2.,epoch=0.,hours=1.,epoch_error=.01,period_error=.01)
    t=np.array([0,.15,20.15,20.4])
    keep,boxes,flags=companion_windows(t,dict(host="test",companions=[c,c]))
    assert keep.tolist()==[False,True,False,True]
    assert len(boxes)==2 and not flags
