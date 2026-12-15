"""Read the previous 2016 MLc1 ON blocks from the existing local cache."""

import hashlib
import shutil

import numpy as np
import pandas as pd

from predict import NATIVE, ROOT, SCR, STEP, TOP
from retrieve import RECORDS, remote_h5


def original_on():
    panels = pd.read_csv(ROOT.parent / "fastdrift" / "panels.csv").query(
        "candidate=='mlc1'"
    )
    seen = {}
    folder = SCR / "original"
    for rec in RECORDS:
        key = hashlib.sha256((rec["url"] + " " + str(rec["md5"])).encode()).hexdigest()[
            :20
        ]
        source = ROOT.parent / "fastdrift" / "scratch" / "ranges" / key
        if not source.is_dir():
            raise FileNotFoundError(
                "Restore ON ranges with ../fastdrift/fetch.py first"
            )
        here = folder / key
        here.mkdir(exist_ok=True, parents=True)
        for file in source.glob("*.dat"):
            target = here / file.name
            if not target.is_file():
                shutil.copyfile(file, target)
        center_mhz = (TOP - (248 * NATIVE + NATIVE // 2 - 1) * STEP) * 1e-6
        fr, p, h = remote_h5.cutout(
            rec, center_mhz, channels=NATIVE, rows=range(16), cache=folder, limit=0
        )
        scan = rec["scan"]
        signature = hashlib.sha256(p.astype("<f4", copy=False).tobytes()).hexdigest()
        assert signature == panels[panels.scan == scan].data_sha256.item()
        assert np.isfinite(p).all() and not h["downloaded_bytes"]
        seen[scan] = p
    return fr * 1e6, seen
