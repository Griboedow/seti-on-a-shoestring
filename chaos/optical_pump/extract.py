"""Fit two optical brightness harmonics in disjoint samples of complete cycles."""
import hashlib
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
TAU = 2*np.pi
DELTA = np.pi/32
SOURCES = json.loads((HERE / "sources.json").read_bytes())


def digest(path):
    p = HERE / path
    data = p.read_bytes()
    if p.suffix not in (".fits", ".npz"):
        data = data.replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def check(lock):
    for path, want in json.loads((HERE / lock).read_bytes()).items():
        if digest(path) != want:
            raise ValueError(f"{path} differs from {lock}")


def source(info, i, fetch):
    k = i if len(info["urls"]) > 1 else 0
    url, size = info["urls"][k], info["sizes"][k]
    path = HERE / "scratch" / url.rsplit("/", 1)[-1]
    if fetch and not path.exists():
        import requests
        response = requests.get(url, timeout=(15, 75))
        response.raise_for_status()
        if len(response.content) != size or not response.content.startswith(b"SIMPLE"):
            raise ValueError(f"Unexpected product {url}")
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(response.content)
    if path.stat().st_size != size:
        raise ValueError(f"Wrong length for {path}")
    return path


def read(path, info, i):
    from astropy.io import fits
    with fits.open(path, memmap=True) as hdus:
        assert hdus[0].header["OBJECT"] == info["object"]
        h, tab = hdus[1].header, hdus[1].data
        assert h["TIMESYS"] == "TDB" and h["TIMEUNIT"] == "d"
        start, stop, dt = (float(h[key]) for key in ("TSTART", "TSTOP", "TIMEDEL"))
        if len(info["urls"]) == 1:
            span = (stop-start-6-2)/3
            start += 6+i*(span+1)
            stop = start+span
        period = info["period"] if "period" in info else 1/info["frequency"]
        cycles = int((stop-start)/period)
        time = np.asarray(tab["TIME"], float)
        index = np.flatnonzero((time >= start) & (time < start+cycles*period))
        phase = (time[index]-start)/period
        assert np.all(np.diff(phase) > 0) and dt > 0
        q = "QUALITY" if "QUALITY" in tab.names else "SAP_QUALITY"
        ok = tab[q][index] == 0
        meta = dict(file=path.name, sha256=digest(path), visit=info["visits"][i],
                    bjd0=float(h["BJDREFI"]+h.get("BJDREFF", 0.)),
                    start=start, stop=stop, cycles=cycles, period=period, dt=dt,
                    timestamped=len(index), unflagged=int(ok.sum()))
        series = {}
        for key in ("SAP", "PDCSAP"):
            y, err = (np.array(tab[key+s][index], float) for s in ("_FLUX", "_FLUX_ERR"))
            valid = ok & np.isfinite(y) & np.isfinite(err) & (err > 0)
            series[key] = (phase[valid], index[valid] % 2, y[valid], err[valid])
    return meta, series


def design(u, harmonics, dt):
    k = np.arange(1, harmonics+1)
    v = np.exp(1j*TAU*u[:, None]*k)*np.sinc(k*dt)
    return np.column_stack((np.ones(len(u)), v.real, v.imag))


def fit(matrix, y, error):
    h = (matrix.shape[1]-1)//2
    weighted = matrix/error[:, None]
    target = y/error
    coeff, _, _, singular = np.linalg.lstsq(weighted, target, rcond=None)
    if singular[-1]*1e4 <= singular[0]:
        return None
    z = coeff[1:h+1]+1j*coeff[h+1:]
    ind = np.array([0, 2])
    if (abs(z[ind]) == 0).any():
        return None
    variance = np.sum((weighted @ coeff-target)**2)/(len(y)-len(coeff))
    cov = np.linalg.inv(weighted.T @ weighted)*max(1., variance)
    a, b = 1+ind, 1+h+ind
    re, im = z[ind].real, z[ind].imag
    v = im**2*cov[a, a]+re**2*cov[b, b]-2*re*im*cov[a, b]
    return z, np.sqrt(np.maximum(0., v))/abs(z[ind])**2


def fits_for_cycle(u, arm, y, error, h, dt, audit):
    x = design(u, h, dt)
    fits = []
    for parity in (0, 1):
        take = arm == parity
        if take.sum() < max(2*h+2, .4/dt):
            return None
        v = u[take]
        if np.max(np.diff(np.r_[v, v[0]+1])) > min(.20, 6.5*dt):
            return None
        rec = fit(x[take], y[take], error[take])
        if rec is None:
            return None
        fits.append(rec)
    common = fit(x, y, error)
    if common is None:
        return None
    z = np.stack([r[0][[0, 2]] for r in fits])
    se = np.stack([r[1] for r in fits])
    if audit:
        # Add the full fitted waveform difference on actual timestamps.
        for sign in (-1, 1):
            dz = common[0]*np.expm1(1j*np.arange(1, h+1)*sign*2*DELTA/3)
            altered = y + x[:, 1:] @ np.r_[dz.real, dz.imag]
            for parity in (0, 1):
                take = arm == parity
                again = fit(x[take], altered[take], error[take])[0]
                np.testing.assert_allclose(again[[0, 2]], z[parity]+dz[[0, 2]],
                                           rtol=2e-8, atol=1e-7)
    return z, se, common[0][[0, 2]]


def reduce_stream(meta, samples, h, audit=False):
    phase, arm, y, err = samples
    n = meta["cycles"]
    edges = np.searchsorted(phase, np.arange(n+1))
    z = np.full((n, 2, 2), np.nan+0j)
    se = np.full((n, 2, 2), np.inf)
    common = np.full((n, 2), np.nan+0j)
    for j in range(n):
        sl = slice(edges[j], edges[j+1])
        if edges[j+1]-edges[j] < 4*h+4:
            continue
        result = fits_for_cycle(phase[sl]-j, arm[sl], y[sl], err[sl], h,
                                meta["dt"]/meta["period"], audit and j % 4 == 2)
        if result is not None:
            z[j], se[j], common[j] = result
    return dict(z=z, se=se, common=common, count=np.diff(edges))


def extract(stage, fetch=False, audit=False):
    check("plan.json")
    check("method.json")
    if stage != "A":
        check("forecast.json")
    i = "ABC".index(stage)
    sources, out = {}, {}
    for key, info in SOURCES.items():
        path = source(info, i, fetch)
        meta, series = read(path, info, i)
        sources[key] = meta
        for mode, samples in series.items():
            arrays = reduce_stream(meta, samples, info["h"], audit)
            out.update({f"{key}_{mode}_{name}": val for name, val in arrays.items()})
    return sources, out
