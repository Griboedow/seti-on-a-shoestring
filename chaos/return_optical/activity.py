"""Calibrate the forecast window, then diagnose the three A+B near misses."""
import hashlib
import io
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

from survey_paths import HERE, lock, panel, visit, models, write, represent
from signals import Map, horizon
from detector import surrogates

URL = ("https://raw.githubusercontent.com/reservoirpy/reservoirpy/"
       "692177da5121eee71597159e2abb21a1c6a25d18/reservoirpy/datasets/santafe_laser.npy")
DIGEST = "8c07281200935596f8e28bc94e1bb25e9964ab7d7f63c5e27ac87b810ac3b33a"
STARS = [38586438, 269762258, 308451526]


def laser():
    cache = HERE/"scratch"/"laser.npy"
    if not cache.is_file():
        import requests
        response = requests.get(URL, timeout=60)
        response.raise_for_status()
        assert hashlib.sha256(response.content).hexdigest() == DIGEST
        cache.parent.mkdir(exist_ok=True)
        cache.write_bytes(response.content)
    blob = cache.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == DIGEST
    return np.load(io.BytesIO(blob), allow_pickle=False).ravel().astype(float)


def tent(n, rng):
    x = [rng.random()]
    for left in (rng.random(n-1) < .41).tolist():
        x.append(.41*x[-1] if left else 1-.59*x[-1])
    return np.array(x[::-1])


def waves(n, rng):
    from scipy.signal import lfilter
    jitter = rng.normal(size=n)
    noise = rng.normal(size=n)
    flare = (rng.random(n) < .008)*rng.exponential(size=n)
    return dict(tent=tent(n, rng)+.02*noise,
                linear=lfilter([1.], [1., -.88], jitter),
                sine=np.sin(2*np.pi*np.arange(n)/15.7)+.035*noise,
                flares=lfilter([1.], [1., -.84], flare)+.025*noise)


def benchmark():
    x = laser()
    assert len(x) == 10093
    n = 3*52*64
    rows = []
    signals = [("laser", 0, x[:n])]
    for i in range(24):
        rng = np.random.default_rng([7101, i])
        signals.extend((name, i, data) for name, data in waves(n, rng).items())
    for name, trial, data in signals:
        y = data.reshape(-1, 64).copy()
        t = np.arange(64)-31.5
        y -= y.mean(axis=-1, keepdims=True)
        y -= (y@t)[:, None]*t/(t@t)
        a, b, c = np.split(y, 3)
        for stage, train, test in [("A", a[:26], a[26:]), ("B", a, b), ("C", a, c)]:
            gap, q1, linear, q16 = Map(train).predict(test)
            rows.append(dict(source=name, trial=trial, stage=stage, q1=q1, linear=linear, q16=q16,
                             margin=gap, passed=gap >= 0))
    write("benchmark", rows)
    d = pd.DataFrame(rows)
    print(d[d.source.eq("laser")].to_string(index=False))
    print(d.groupby(["source", "trial"]).passed.all().groupby(level=0).sum())


def weaker(d):
    m = d.status.eq("usable") & d.track.eq("horizon") & d.sky_gap.lt(0)
    for channel in ("pdc", "sap"):
        q = d[channel+"_q1"]
        m &= q.ge(.4) & (q-d[channel+"_q16"]).ge(.18) & q.gt(d[channel+"_linear"])
    return m


def diagnostic(tic):
    mode = models()[str(tic)]["horizon"]["mode"]
    a, c = [represent(visit(panel(stage)[tic]), mode)[0] for stage in "AC"]
    count = int(np.ceil(c.shape[1]/10))
    kept = np.argsort(np.ptp(c[0], axis=1))[:-count]
    trimmed = horizon(a, c[:, kept])
    score = horizon(a, c)
    gain = score["pdc_q1"]-score["pdc_linear"]
    model = Map(a[0])
    rng = np.random.default_rng([91217, tic])
    controls = []
    for _ in range(9):
        x, mismatch = surrogates(c[0], rng, 11)
        for y, err in zip(x, mismatch, strict=True):
            _, q1, linear, q16 = model.predict(y)
            controls.append(dict(TICID=tic, draw=len(controls), q1=q1, linear=linear, q16=q16,
                                 advantage=q1-linear, mismatch=err, reached=q1-linear >= gain))
    summary = dict(TICID=tic, kept=len(kept), mode=mode, chunks=c.shape[1], gain=gain,
                   gain_trim=trimmed["pdc_q1"]-trimmed["pdc_linear"],
                   reached=sum(z["reached"] for z in controls),
                   mismatch=np.median([z["mismatch"] for z in controls]), **trimmed)
    return summary, controls


if __name__ == "__main__":
    lock("activity", ["activity_plan.md", "confirm_lock.json"])
    benchmark()
    panels = [pd.read_csv(HERE/(s+".csv")) for s in "ABC"]
    weak = [weaker(d) for d in panels]
    assert panels[0].loc[weak[0] & weak[1], "TICID"].tolist() == STARS
    print(panels[0].loc[weak[0] & weak[1] & weak[2], "TICID"].tolist())
    with ProcessPoolExecutor(max_workers=3) as pool:
        out = list(pool.map(diagnostic, STARS))
    write("trim", [r for r, _ in out])
    write("surrogates", [c for _, x in out for c in x])
    print(pd.DataFrame([r for r, _ in out]).round(4).to_string(index=False))
