"""Fit differential opacity on the two limbs while removing transit-time shifts."""
import hashlib
import io
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd
import requests


VISITS = ["001", "002", "003", "104"]
SEP = [2.1, 3., 4., 6.]
N = 4096
HERE = Path(__file__).resolve().parent
FILE = HERE/"scratch"/"dreams.zip"
URL = ("https://zenodo.org/api/records/16125662/files/"
       "TRAPPIST-1e-GTO-2025-main%20(2).zip/content")
HASH = "ad9befd0ca0f35ba69383c284cdb3d254c2906976d16013b8ea87e92ae0a3e7e"


def archive():
    if not FILE.exists():
        FILE.parent.mkdir(exist_ok=True)
        req = requests.get(URL, timeout=180)
        req.raise_for_status()
        assert hashlib.sha256(req.content).hexdigest() == HASH
        FILE.write_bytes(req.content)
    assert hashlib.sha256(FILE.read_bytes()).hexdigest() == HASH
    return zipfile.ZipFile(FILE)


def load(z, visit):
    stem = ("TRAPPIST-1e-GTO-2025-main/espinoza+2025/figure1/lightcurves/"
            "GPcelerite-white-light-Matern-quadratic-"+visit+"/")
    data = np.loadtxt(io.BytesIO(z.read(stem+"lc.dat")), usecols=(0, 1, 2))
    table = z.read(stem+"posteriors.dat").decode().splitlines()
    param = {s.split()[0].split("_")[0]: float(s.split()[1])
             for s in table if s.strip() and not s.startswith("#")}
    # sigma_w has two words before the visit identifier.
    param["additional"] = next(float(s.split()[1]) for s in table if s.startswith("sigma_w"))
    t = (data[:, 0]-param["t0"])*1440
    dt = np.median(np.diff(t))
    ok = (np.isfinite(data).all(axis=1) & (data[:, 2] > 0) &
          (abs(t) >= 12) & (abs(t) <= 50))
    assert dt > 0 and ok.sum() > 100 and np.all(np.diff(t) > 0)
    error = np.hypot(data[ok, 2], param["additional"]*1.e-6)
    return t[ok], 1-data[ok, 1], error, dt, param


def disk(z, radius, u1, u2, order=48):
    # Radial integral of stellar intensity times occulted angular extent.
    # No central annulus is fully covered for the published impact parameters.
    z = np.asarray(z)
    assert np.all(z > radius)
    x, w = np.polynomial.legendre.leggauss(order)
    low, high = (z-radius)[..., None], np.minimum(z+radius, 1.)[..., None]
    span = np.maximum(0., high-low)
    r = low + span*(x+1)/2
    mu = np.sqrt(np.maximum(0., 1-r**2))
    intensity = 1-u1*(1-mu)-u2*(1-mu)**2
    sep = z[..., None]
    angle = np.arccos(np.clip((sep**2+r**2-radius**2)/(2*r*sep), -1, 1))
    return (w*r*intensity*angle).sum(axis=-1)*span[..., 0]/(np.pi*(1-u1/3-u2/6))


def model(t, dt, p, order=48, samples=9):
    u1 = 2*np.sqrt(p["q1"])*p["q2"]
    u2 = np.sqrt(p["q1"])*(1-2*p["q2"])
    d = t[:, None]+dt*((np.arange(samples)+.5)/samples-.5)
    phase = 2*np.pi*d/(1440*p["P"])
    z = np.hypot(p["a"]*np.sin(phase), p["b"]*np.cos(phase))
    return disk(z, p["p"], u1, u2, order).mean(axis=1)


def projection(design, sigma, v):
    weighted = design/sigma[:, None]
    coeff = np.linalg.lstsq(weighted, v/sigma, rcond=None)[0]
    return v-design@coeff


def analyze(z, visit, shift=0., degree=2, block=3, order=48, samples=9, mask=None):
    time, y, error, dt, p = load(z, visit)
    if mask == "all" or mask == visit:
        keep = (time < -24.) | (time > -6.)
        time, y, error = time[keep], y[keep], error[keep]
    t = time-shift/60
    loss = lambda times: model(times, dt, p, order, samples)
    m = loss(t)
    derivative = (loss(t+.01)-loss(t-.01))/.02
    duration = (loss(t*1.001)-loss(t*.999))/.002
    raw = np.column_stack([(t/50)**i for i in range(degree+1)]+
                          [1.e3*m, 1.e3*derivative, 100*duration, 20*t*m])
    block_id = np.unique(np.floor(time/block), return_inverse=True)[1]
    rng = np.random.default_rng([812, int(visit), block])
    signs = rng.choice([-1., 1.], size=(N, block_id.max()+1))
    rp_time = p["p"]*1440*p["P"]/(2*np.pi*p["a"])
    residual = projection(raw, error, y)
    output, templates, responses = [], [], []
    for distance in SEP:
        early = loss(t+distance*rp_time)
        late = loss(t-distance*rp_time)
        templates.append([early, late])
        odd = (early-late)/2
        full = np.column_stack([raw, 1.e3*(early+late)/2])
        r = projection(full, error, odd)
        norm = np.linalg.norm(r/error)
        w = r/(error*norm)**2
        assert np.isclose(w@odd, 1, atol=1e-8)
        responses.append(w)
        null = projection(full, error, y)
        simulated = signs@np.bincount(block_id, weights=w*null)
        block_sd = np.std(simulated, ddof=1)
        se = max(1/norm, block_sd)
        without_time = projection(np.delete(full, degree+2, axis=1), error, odd)
        output.append(dict(visit=visit, spacing=distance, lead_minutes=distance*rp_time,
                           n=len(y), cadence_s=dt*60, bins=block_id.max()+1, estimated=w@y,
                           formal=1/norm, block_sd=block_sd, sigma=se, score=(w@y)/se,
                           information=(norm/np.linalg.norm(odd/error))**2,
                           after_timing=(norm/np.linalg.norm(without_time/error))**2))
    context = dict(base=y-residual, residual=residual, block=block_id, t=time,
                   responses=np.array(responses), templates=np.array(templates),
                   timing=loss(t-10/60)-m)
    return pd.DataFrame(output), context


def combine(y, sigma):
    w = sigma**-2
    err = w.sum(axis=0)**-.5
    return (y*w).sum(axis=0)*err**2, err


def forecast(frame):
    value, se = combine(frame.estimated.to_numpy().reshape(2, 4), frame.sigma.to_numpy().reshape(2, 4))
    k = np.argmax(abs(value/se))
    selected = frame[frame.spacing == SEP[k]]
    sign = np.sign(value[k])
    return pd.DataFrame([dict(spacing=SEP[k], direction=int(sign), early=value[k],
                              sigma=se[k], score=value[k]/se[k],
                              same=(sign*selected.estimated > 0).all())])


def main():
    with archive() as z:
        frame = pd.concat([analyze(z, visit)[0] for visit in VISITS[:2]], ignore_index=True)
    chosen = forecast(frame)
    frame.to_csv(HERE/"early.csv", index=False, float_format="%.13g")
    chosen.to_csv(HERE/"forecast.csv", index=False, float_format="%.13g")
    print(frame[["visit", "spacing", "estimated", "sigma", "score", "information"]].to_string(index=False))
    print(chosen.to_string(index=False))


if __name__ == "__main__":
    main()
