"""Directed return map of consecutive, locally detrended TESS intensities."""
from dataclasses import dataclass
import hashlib
import io
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
SYNC = HERE.parents[1] / "sync"
KEYS = dict(cad="CADENCENO", flag="QUALITY", time="TIME", pdc="PDCSAP_FLUX",
            sap="SAP_FLUX", background="SAP_BKG")
BLOCK = 64
DURATIONS = (1, 4, 8)
MIN_BLOCKS = 12
CUT = 0.15


def visits():
    a, b = [pd.read_csv(SYNC / f"manifest_{stage}.csv").sort_values("sector")
            .drop_duplicates("TICID").set_index("TICID")
            for stage in ("discovery", "holdout")]
    ids = a.index.intersection(b.index).sort_values()
    a, b = a.loc[ids], b.loc[ids]
    assert len(ids) == 248 and (a.sector != b.sector).all()
    assert a.status.eq("ok").all() and b.status.eq("ok").all()
    return a, b


def load_product(row):
    """Reuse the sync cache read-only or verify a fresh download in our scratch."""
    tic, sector = int(row.name), int(row.sector)
    path = SYNC / "cache" / f"lc_{tic}_{sector}.npz"
    if path.exists():
        with np.load(path, allow_pickle=False) as f:
            assert str(f["sha256"]) == row.sha256 and int(f["TICID"]) == tic
            assert int(f["sector"]) == sector and len(f["cad"]) == row.n
            return {k: f[k] for k in KEYS}

    import requests
    from astropy.io import fits
    path = HERE / "scratch" / f"{tic}_{sector}.fits"
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        data = path.read_bytes()
    else:
        response = requests.get(row.url, timeout=90)
        response.raise_for_status()
        data = response.content
    if hashlib.sha256(data).hexdigest() != row.sha256:
        raise ValueError(f"Unexpected FITS hash for TIC {tic} sector {sector}")
    if not path.exists():
        path.write_bytes(data)
    with fits.open(io.BytesIO(data), memmap=False) as hd:
        assert hd[0].header["TICID"] == tic and hd[0].header["SECTOR"] == sector
        assert abs(hd[1].header["TIMEDEL"] * 86400 - 120) < 0.1
        return {k: hd[1].data[v].astype("i8" if k in ("cad", "flag") else "f8")
                for k, v in KEYS.items()}


@dataclass
class Visit:
    cad: np.ndarray
    values: np.ndarray
    crowd: float

    @classmethod
    def read(cls, row):
        data = load_product(row)
        v = np.stack([data[k] for k in ("pdc", "sap", "background")])
        keep = (data["flag"] == 0) & np.isfinite(data["time"]) & np.isfinite(v).all(axis=0)
        assert np.all(np.diff(data["cad"]) > 0)
        return cls(data["cad"][keep], v[:, keep], float(row.crowd))

    def indices(self, m):
        """Complete consecutive blocks only. A single missing cadence breaks a block."""
        span = BLOCK * m
        if self.cad.size < span:
            return
        starts = np.flatnonzero(self.cad[span-1:] - self.cad[:1-span] == span-1)
        phases = self.cad[starts] % span
        for phase in range(m):
            begin = starts[phases == phase]
            if len(begin) >= MIN_BLOCKS:
                yield phase, begin[:, None, None] + np.arange(span).reshape(BLOCK, m)


def corr(a, b):
    a, b = a.reshape(3, -1), b.reshape(3, -1)
    a, b = a - a.mean(axis=1, keepdims=True), b - b.mean(axis=1, keepdims=True)
    denom = np.sqrt((a*a).sum(axis=1) * (b*b).sum(axis=1))
    return np.divide((a*b).sum(axis=1), denom, out=np.full(3, np.nan), where=denom > 0)


def measures(y):
    """Input axes are series, block and symbol. Return both time directions."""
    t = np.arange(BLOCK) - (BLOCK - 1) / 2
    y = y - y.mean(axis=2, keepdims=True)
    y -= ((y * t).sum(axis=2, keepdims=True) / (t*t).sum()) * t
    rank = rankdata(np.abs(y).reshape(3, -1), axis=1, method="average")
    u = ((rank - 0.5) / rank.shape[1]).reshape(y.shape)
    tent = 1 - 2*u
    f = corr(np.abs(tent[:, :, :-1]), u[:, :, 1:])
    r = corr(np.abs(tent[:, :, 1:]), u[:, :, :-1])
    for direction, ahead, behind in (("forward", f, r), ("reverse", r, f)):
        earlier, later = (slice(None, -1), slice(1, None))
        if direction == "reverse":
            earlier, later = later, earlier
        plus = (tent[:2, :, earlier] * y[:2, :, later] > 0).mean(axis=(1, 2))
        delta = ahead - behind
        score = np.minimum(ahead[:2], delta[:2]).min()
        yield dict(direction=direction, score=score,
                   pdc=ahead[0], pdc_reverse=behind[0], sap=ahead[1], sap_reverse=behind[1],
                   bg_delta=delta[2], pdc_plus=plus[0], sap_plus=plus[1])


def scan(visit, durations=DURATIONS):
    if not visit or visit.crowd < 0.8:
        return []
    rows = []
    for m in sorted(set(durations)):
        for phase, index in visit.indices(m):
            symbols = visit.values[:, index].mean(axis=-1)
            for result in measures(symbols):
                rows.append(dict(m=m, phase=phase, blocks=len(index), **result))
    return rows


def choose(rows, direction, m=None):
    rows = [r for r in rows if r["direction"] == direction and (m is None or r["m"] == m)]
    if not rows:
        return dict(status="coverage", phases=0)
    eligible = [r for r in rows if np.isfinite(r["score"]) and r["bg_delta"] < CUT
                and all(0.30 <= r[key] <= 0.70 for key in ("pdc_plus", "sap_plus"))]
    if not eligible:
        return dict(status="veto", phases=len(rows))
    best = max(eligible, key=lambda r: (r["score"], -r["m"], -r["phase"]))
    status = "pass" if best["score"] >= CUT else "weak"
    return dict(status=status, phases=len(rows), **best)
