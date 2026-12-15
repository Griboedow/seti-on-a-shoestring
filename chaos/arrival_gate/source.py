"""Use the existing TESS reductions. Optional FITS checks never write to older folders."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd

from model import Geometry, SECTORS, chunks

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"word_clock"
ORIGINAL = HERE.parent/"resolved_gate"
DESIGN = ["protocol.md", "model.py", "source.py", "study.py",
          "../word_clock/later.npz", "../word_clock/later.csv", "../word_clock/selection.csv",
          "../resolved_gate/offsets.npz", "../resolved_gate/metadata.csv",
          "../resolved_gate/timing.py", "../resolved_gate/timing.csv"]
CALIBRATED = ["plan.json", "coverage.csv", "replays.csv", "sensitivity.csv"]
FINAL = ["calibration_lock.json", "control_profiles.npz", "observed.csv", "profiles.csv",
         "decision.json"]
AUX = {"sky": "SAP_BKG", "column": "MOM_CENTR1", "row": "MOM_CENTR2", "error": "SAP_FLUX_ERR"}


def record(name, data, create=False):
    f = HERE/name
    if create and not f.exists():
        f.write_bytes((json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n").encode())
    assert json.loads(f.read_text()) == data, name


def pin(name, names, create=False):
    out = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        out[key] = hashlib.sha256(b).hexdigest()
    record(name, out, create)


def table(name, df, create=False):
    path = HERE/(name+".csv")
    if create and not path.exists():
        df.to_csv(path, index=False, float_format="%.14g", lineterminator="\n")
    pd.testing.assert_frame_equal(pd.read_csv(path), df, check_dtype=False,
                                  check_exact=False, atol=1e-10, rtol=2e-8)


def prepare(create=False):
    pin("plan.json", DESIGN)
    data, rows = {}, []
    info = pd.read_csv(ORIGINAL/"metadata.csv").set_index("sector")
    with np.load(OLD/"later.npz") as phot, np.load(ORIGINAL/"offsets.npz") as shifts:
        for s in SECTORS:
            m = info.loc[s]
            orig = phot[str(s)].astype(float)
            x = chunks(orig, m["first"])
            if s == SECTORS[0]:
                epoch = int(m["first"]+np.flatnonzero(np.isfinite(orig[0]))[0])
            first = int(m["first"]+(-int(m["first"])) % 36)
            offset = shifts[str(s)]
            geo = Geometry(x, offset)
            valid = np.isfinite(x[0])
            assert geo.keep.sum() >= 10
            cov = geo.maps[0][-1][geo.keep].sum(0)
            rows.append(dict(sector=s, total=len(geo.keep), accepted=geo.keep.sum(),
                             first_cadence=first, epoch=epoch, words_min=cov.min(), words_max=cov.max(),
                             min_delay=offset[valid].min()/100, max_delay=offset[valid].max()/100,
                             max_word_drift=geo.glide))
            data[s] = (x, offset, first-epoch, m, geo)
    table("coverage", pd.DataFrame(rows), create)
    return data


def controls(data, create=False, fetch=False):
    from astropy.io import fits
    pin("calibration_lock.json", CALIBRATED)
    out = {}
    for r in pd.read_csv(OLD/"later.csv").itertuples():
        s = r.sector
        filename = r.url.split("/")[-1]
        paths = [root/"scratch"/filename for root in (OLD, ORIGINAL, HERE)]
        path = next((p for p in paths if p.exists()), paths[-1])
        if fetch and not path.exists():
            import requests
            b = requests.get(r.url, timeout=(15, 80)).content
            assert hashlib.sha256(b).hexdigest() == r.sha256
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(b)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r.sha256
        with fits.open(path, memmap=False) as ff:
            rows = ff[1].data
            c = rows["CADENCENO"].astype(int)
            assert c[0] == r.first and c[-1] == r.last and (np.diff(c) > 0).all()
            x, offset, elapsed, m, geo = data[s]
            f = np.stack([rows["SAP_FLUX"], rows["PDCSAP_FLUX"]])
            ok = ((rows["QUALITY"] == 0) & np.isfinite(rows["TIME"])
                  & np.isfinite(f).all(0) & (f > 0).all(0))
            grid = c[ok]-r.first
            y = np.full((2, r.last-r.first+1), np.nan)
            y[:, grid] = f[:, ok]
            np.testing.assert_array_equal(x, chunks(y, r.first))
            if s == 53:
                first, origin = c[ok][0], rows["TIME"][ok][0]
            delta = (rows["TIME"][ok]-origin)*86400.-(c[ok]-first)*20.
            t = np.zeros(y.shape[1])
            t[grid] = np.rint(delta*100)
            np.testing.assert_array_equal(offset, chunks(t, r.first))
            for key, col in AUX.items():
                z = np.full(y.shape[1], np.nan)
                z[grid] = rows[col][ok]
                values = chunks(z[None], r.first)
                view = Geometry(values, offset)
                out[f"{s}_{key}"] = view.responses(values)[0, 0]
            out[f"{s}_coverage"] = geo.maps[0][-1][geo.keep].astype(float)
    dest = HERE/"control_profiles.npz"
    if create and not dest.exists():
        np.savez_compressed(dest, **out)
    with np.load(dest) as saved:
        assert set(out) == set(saved)
        for k, v in out.items():
            np.testing.assert_allclose(saved[k], v, atol=1e-10, rtol=1e-10)

