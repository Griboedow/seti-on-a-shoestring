"""One bit per 20 clean exposures. Compare fixed, risk and quiet time selectors."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"state_slots"
sys.path.insert(0,str(OLD))
from survey import panel, library, learn
from challenge import sample_keys
from slots import Library, flux, partition, cases, depth

PLAN = ["protocol.md","replay.py","../state_slots/slots.py","../state_slots/survey.py",
        "../state_slots/challenge.py","../state_slots/lock.json","../state_slots/models.json",
        "../state_slots/B.csv","../state_slots/C.csv","../reference_prediction/laser.py"]
LEVELS = {"laser":(0., .001, .01, .05), "TESS":(0., .05, .25, 1.)}
FAMILIES = ("local","linear")
METHODS = ("fixed","risk","quiet")
READERS = ("direct","blind")


def lock(create=False):
    f = HERE/"plan.json"
    d = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for k in PLAN}
    if not f.exists() and create:
        f.write_bytes((json.dumps(d, indent=2)+"\n").encode())
    assert d == json.loads(f.read_text())


def series(key):
    if key == "laser":
        sys.path.append(str(HERE.parent/"reference_prediction"))
        import laser
        train, cal, b, c = [np.log(z) for z in laser.source()]
        def triple(x):
            return np.repeat(x[None,:],3,axis=0)
        lib = Library(cases(triple(train)))
        from slots import calibrate
        params = calibrate(lib, cases(triple(cal)))
        return lib, params, cal, (b,c)
    a = flux(panel("A")[key])
    lib = library(a)
    params = json.loads((OLD/"models.json").read_text())[key]
    return (lib, params, partition(a,"cal")[0], tuple(flux(panel(v)[key])[0] for v in "BC"))


def windows(x):
    full = x[:len(x)//20*20].reshape(-1,20)
    full = full[np.isfinite(full).all(axis=1)]
    return full.reshape(-1,2,10)


def measurements(w, lib, params):
    # Each candidate time has its own unmodified nine-exposure history.
    d = np.diff(w, axis=2)
    prev = d[:,:,:-1].reshape(-1,8)
    local, risk = lib.predict(prev)
    linear = lib.ordinary(prev)[params["linear"]]+params["linear_bias"]
    return dict(local=d[:,:,8]-(local+params["local_bias"]).reshape(-1,2),
                linear=d[:,:,8]-linear.reshape(-1,2), risk=risk.reshape(-1,2)[:,0],
                quiet=(prev**2).sum(axis=1).reshape(-1,2)[:,0])


def settings(x, lib, params):
    c = measurements(windows(x),lib,params)
    return {**{k:float(np.median(c[k])) for k in ("risk","quiet")},
            **{k:depth(c[k][:,0]) for k in FAMILIES}}


def select(d, key, cut):
    if key == "fixed":
        return np.zeros(len(d["risk"]), dtype=int)
    return (d[key] > cut[key]).astype(int)


def error_counts(err, tx, rx, amp, mode):
    # At zero the two slots are intact. At one only the transmitted slot is dimmed.
    j = np.arange(len(tx))
    step = -np.log1p(-amp)
    one = err.copy()
    one[j,tx] -= step
    if mode == "direct":
        z, o = err[j,rx], one[j,rx]
    else:
        z, o = err.min(axis=1), one.min(axis=1)
    return int(np.sum(z < -.5*step)), int(np.sum(o >= -.5*step))


def check_stream(raw, data, lib, params, tx, amp):
    b = raw.copy()
    idx = np.arange(len(b))
    d = np.log1p(-amp)*(idx%2)
    b[idx,tx,9] += d
    actual = measurements(b,lib,params)
    for k in ("risk","quiet"):
        np.testing.assert_array_equal(actual[k],data[k])
    for k in FAMILIES:
        test = data[k].copy()
        test[idx,tx] += d
        np.testing.assert_allclose(actual[k],test,atol=1.e-11)


def replay(key, inputs=None):
    lib, params, cal, visits = series(key) if inputs is None else inputs
    source = "laser" if key == "laser" else "TESS"
    fixed = .10 if source == "laser" else .03
    scale = 1. if source == "laser" else params["noise"][0]
    cut = settings(cal,lib,params)
    rows = []
    for stage,x in zip("BC",visits, strict=True):
        w = windows(x)
        sender = measurements(w,lib,params)
        rng = np.random.default_rng([78241,0 if source == "laser" else int(key),ord(stage)])
        extra = rng.normal(size=w.shape)*scale
        for sigma in LEVELS[source]:
            raw = w+sigma*extra
            actual = measurements(raw,lib,params)
            for timing in METHODS:
                tx = select(sender,timing,cut)
                rx = select(actual,timing,cut)
                if sigma == LEVELS[source][2]:
                    check_stream(raw,actual,lib,params,tx,fixed)
                for family in FAMILIES:
                    for case,amp in (("nominal",fixed),("calibrated",cut[family])):
                        for mode in READERS:
                            if timing == "fixed" and mode == "blind":
                                continue
                            fp,fn = error_counts(actual[family],tx,rx,amp,mode)
                            rows.append(dict(source=source, target=key, stage=stage, sigma=sigma,
                                predictor=family, timing=timing, reader=mode, case=case, depth=amp,
                                frames=len(tx), early=int((tx==0).sum()), agree=int((tx==rx).sum()),
                                false_one=fp, missed_one=fn, ber=(fp+fn)/(2*len(tx))))
    return pd.DataFrame(rows)


def summarize(table):
    groups = ["source","stage","sigma","predictor","timing","reader","case"]
    r = table.groupby(groups,as_index=False)[["frames","early","agree","false_one","missed_one"]].sum()
    r["agreement"] = r.agree/r.frames
    r["ber"] = (r.false_one+r.missed_one)/(2*r.frames)
    return r


def save(name, table):
    dest = HERE/(name+".csv")
    if not dest.exists():
        table.to_csv(dest, index=False, float_format="%.13g", lineterminator="\n")
    pd.testing.assert_frame_equal(pd.read_csv(dest),table, check_dtype=False, check_exact=False,
                                  rtol=2.e-6,atol=1.e-10)


def run():
    lock(True)
    trials = pd.concat([replay(k) for k in ["laser"]+sample_keys()],ignore_index=True)
    save("trials",trials)
    s = summarize(trials)
    save("summary",s)
    print(s[((s.source=="laser") & (s.sigma==.01) | (s.source=="TESS") & (s.sigma==.05))
            & (s.predictor=="local") & (s.reader=="direct")].round(5).to_string(index=False))


if __name__ == "__main__":
    run()
