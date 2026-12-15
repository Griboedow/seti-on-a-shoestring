"""Pinned science arrays and reduction of simultaneous detector diagnostics."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd

from scan import profiles, split

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"word_clock"
DESIGN = ["protocol.md", "scan.py", "source.py", "study.py"]+[
    "../word_clock/"+name for name in ("early.csv", "early.npz", "later.csv", "later.npz",
                                      "choice_lock.json", "results_lock.json", "validation.csv",
                                      "selection.csv", "fast.py", "../mv_gate/window.py")]
CALIBRATED = ["plan.json", "metadata.csv", "controls.npz", "injections.csv", "sensitivity.csv"]
FINISHED = ["calibration_lock.json", "measured.csv", "phases.csv", "decision.json"]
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


def entries():
    for part in ("early", "later"):
        with np.load(OLD/(part+".npz")) as archive:
            for r in pd.read_csv(OLD/(part+".csv")).itertuples():
                x = archive[str(r.sector)].astype(float)
                assert x.shape == (2, r.last-r.first+1)
                assert np.isfinite(x).all(0).sum() == r.valid
                yield r, x


def diagnostics(create=False):
    from astropy.io import fits
    pin("plan.json", DESIGN)
    packet, meta = {}, []
    for r, x in entries():
        path = OLD/"scratch"/r.url.split("/")[-1]
        if not path.exists() and create:
            # Optional fresh checkout. Never write into the earlier study.
            path = HERE/"scratch"/path.name
            if not path.exists():
                raise FileNotFoundError("Run verify.py --fetch to populate the local cache.")
        if not path.exists():
            path = HERE/"scratch"/path.name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r.sha256
        with fits.open(path, memmap=False) as h:
            a = h[1].data
            c = a["CADENCENO"].astype(int)
            assert c[0] == r.first and c[-1] == r.last and (np.diff(c) > 0).all()
            assert h[0].header["TICID"] == 158318859 and h[0].header["SECTOR"] == r.sector
            y = np.stack([a["SAP_FLUX"], a["PDCSAP_FLUX"]])
            ok = ((a["QUALITY"] == 0) & np.isfinite(a["TIME"])
                  & np.isfinite(y).all(0) & (y > 0).all(0))
            grid = c[ok]-r.first
            assert len(grid) == r.valid
            np.testing.assert_array_equal(x[:, grid], y[:, ok])
            for label, field in AUX.items():
                v = np.full(x.shape[1], np.nan)
                v[grid] = a[field][ok]
                raw, count, _ = profiles(split(v[None], r.first))
                packet[f"{r.sector}_{label}"] = np.stack([raw[0], count])
            scatter = [np.nanmedian(a[col+"_ERR"][ok])/np.nanmedian(a[col][ok])
                       for col in ("SAP_FLUX", "PDCSAP_FLUX")]
            assert np.isfinite(scatter).all() and min(scatter) > 0
            delta = (a["TIME"][ok]-a["TIME"][ok][0])*86400.-(grid-grid[0])*20.
            meta.append(dict(sector=r.sector, camera=h[0].header["CAMERA"],
                             ccd=h[0].header["CCD"], first=r.first, last=r.last, valid=r.valid,
                             crowd=r.crowd, sap_error=float(scatter[0]), pdc_error=float(scatter[1]),
                             barycentric_span_s=np.ptp(delta)))
    table("metadata", pd.DataFrame(meta), create)
    path = HERE/"controls.npz"
    if create and not path.exists():
        np.savez_compressed(path, **packet)
    with np.load(path) as old:
        assert set(old) == set(packet)
        for key in packet:
            np.testing.assert_allclose(old[key], packet[key], rtol=1e-10, atol=1e-12)


def sectors():
    m = pd.read_csv(HERE/"metadata.csv").set_index("sector")
    return {r.sector: (split(x, r.first), m.loc[r.sector]) for r, x in entries()}

