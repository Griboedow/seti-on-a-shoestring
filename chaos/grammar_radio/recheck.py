"""Apply one selected table unchanged to 18 additional sets of time blocks."""
import json
import numpy as np
from recheck_fetch import EXTRA, GROUPS, rows
from acquire import HERE, inputs
from grammar import later, diagnostics, scores, symbols
from search import locked
from receiver import changes, T


def frame(x):
    frequency = inputs.collect.DT*1000/(120/26)
    return float(np.mean(abs(changes(x) @ np.exp((-2j*np.pi*frequency)*T))**2))


def run():
    locked()
    fit = json.loads((HERE/"models.json").read_text())[25*32+1]
    manifest = inputs.read(HERE/"recheck_manifest.csv")
    samples = {}
    for f, r in zip(rows(), manifest, strict=True):
        assert (r["key"], r["md5"]) == (f["key"], f["md5"])
        path = EXTRA/(f["key"]+".npy")
        assert inputs.digest(path) == r["sha256"]
        x = inputs.envelopes(np.load(path, allow_pickle=False))["quantized"][0][:,1]
        samples[f["group"], f["scan"]] = (f["star"], x)
    out = []
    for g in GROUPS:
        for i in range(6):
            star, x = samples[g, i]
            _, y = samples[g, i^1]
            usable = x[np.isfinite(x).all(axis=1)]
            test = later((x,y), fit)
            if len(usable):
                v = scores(symbols(usable, fit), fit).sum(axis=0)
                power = frame(usable)
                rate = v[1]/v[2]
            else:
                rate = power = ""
            refs = diagnostics(x, fit, [3662, g, i]) if test and not i%2 else {}
            ok = int(bool(refs) and test["margin"] >= .02 and test["bits"] >= 20
                     and refs["spectrum_ge"] == refs["pairs_ge"] == 0)
            out.append(dict(group=g, star=star, scan=i, windows=len(usable), frame=power, rate=rate,
                            **{k:test[k] if test else "" for k in ("bits", "control", "margin")},
                            **{k:refs.get(k,"") for k in ("spectrum_ge","pairs_ge")}, passes=ok))
    inputs.save(HERE/"recheck.csv", out)
    for r in out:
        print(r["group"], r["scan"], r["windows"], r["frame"], r["rate"], r["passes"])


if __name__ == "__main__":
    run()
