"""Log-intensity receiver. All lags end before the symbol is observed."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"


def pin(name, names, create=False):
    f = HERE/name
    values = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        values[key] = hashlib.sha256(b).hexdigest()
    if create and not f.exists():
        f.write_bytes((json.dumps(values, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == values


def compare(name, frame):
    expected = pd.read_csv(HERE/(name+".csv"))
    pd.testing.assert_frame_equal(frame, expected, check_dtype=False, check_exact=False,
                                  rtol=2e-6, atol=1e-8)


def save(name, frame):
    f = HERE/(name+".csv")
    if not f.exists():
        frame.to_csv(f, index=False, lineterminator="\n", float_format="%.13g")
    compare(name, frame)


def rows(z, horizon):
    v = np.lib.stride_tricks.sliding_window_view(z, 8+horizon)
    good = np.isfinite(v).all(axis=1)
    return np.flatnonzero(good)+7+horizon, v[good, :8], v[good, -1]


def depth(err):
    # The smallest empirical 80th percentile, including ties.
    q = np.quantile(abs(err), .8, axis=-1, method="inverted_cdf")
    return -np.expm1(-2*q)


def ber(err, fraction):
    return .5*np.mean(abs(err) > -.5*np.log1p(-fraction))


def local(x, y, test):
    idx = cKDTree(x).query(test, k=32)[1]
    a = x[idx]
    b = y[idx]
    mean = a.mean(axis=1)
    mu = b.mean(axis=1)
    a -= mean[:, None]
    b -= mu[:, None]
    cov = a.transpose(0, 2, 1)@a
    penalty = .003*np.trace(cov, axis1=1, axis2=2)/x.shape[1]+1.e-10
    cov += penalty[:, None, None]*np.eye(x.shape[1])
    coef = np.linalg.solve(cov, a.transpose(0, 2, 1)@b[:, :, None]).squeeze(-1)
    return mu+((test-mean)*coef).sum(axis=1)


LINEAR = ["hold"]+[f"{s}{n}" for s in ("raw", "log") for n in (1, 2, 4, 8)]
LOCAL = ["map3", "map5", "map8"]


def predict(train, test, model):
    _, x, y = train
    if model == "hold":
        return test[:, -1]
    m = int(model[-1])
    x, test = x[:, -m:], test[:, -m:]
    if model.startswith("map"):
        return local(x, y, test)
    raw = model.startswith("raw")
    if raw:
        x, y, test = np.exp(x), np.exp(y), np.exp(test)
    coef = np.linalg.lstsq(np.column_stack((x, np.ones(len(x)))), y, rcond=None)[0]
    value = test@coef[:-1]+coef[-1]
    return np.log(np.maximum(value, 1.e-12)) if raw else value


def choose(train, cal, family):
    _, test, y = cal
    candidates = []
    for model in family:
        err = y-predict(train, test, model)
        bias = float(np.median(err))
        candidates.append(dict(model=model, bias=bias, calibration=float(depth(err-bias))))
    return min(candidates, key=lambda a: a["calibration"])


def residual(train, item, params):
    return item[2]-predict(train, item[1], params["model"])-params["bias"]


def summary(err):
    return dict(n=len(err), d10=depth(err), ber05=ber(err, .05), ber10=ber(err, .10),
                ber20=ber(err, .20), ber40=ber(err, .40))
