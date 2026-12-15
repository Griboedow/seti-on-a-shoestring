"""Run acquisition and lock first. Only the test command requests late data."""
import csv
import json
import sys
import numpy as np

from archive import HERE, V, H, CHANNELS, get, data, sha
from receiver import acquire, cal, project, summaries, TONES

FILES = ("protocol.md","archive.py","receiver.py","run.py","training.csv","forecast.json")


def write(name, rows):
    with (HERE/name).open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n", restval="")
        out.writeheader()
        out.writerows(rows)


def store(name, obj):
    (HERE/name).write_bytes((json.dumps(obj, indent=2)+"\n").encode())


def hashes():
    return {f:sha((HERE/f).read_bytes().replace(b"\r\n",b"\n")) for f in FILES}


def locked():
    assert hashes() == json.loads((HERE/"lock.json").read_text())
    return json.loads((HERE/"forecast.json").read_text())["fit"]


def train():
    rows = get(V, range(2), CHANNELS)
    peaks, best = acquire()
    rows += get(V, range(2,16), [best["channel"]])
    fit = dict(cal(best), acquisition_hz=best["hz"])
    print(fit)
    if (HERE/"lock.json").exists():
        old = locked()
        for key in fit:
            np.testing.assert_allclose(fit[key],old[key],atol=2e-6,rtol=1e-8)
        return
    write("training.csv", rows)
    store("forecast.json", dict(peaks=peaks, fit=fit))
    store("lock.json", hashes())


def test():
    f = locked()
    c,p = f["channel"],f["pol"]
    rows = get(V,range(16,32),[c])+get(H,range(6),[c])
    write("validation.csv",rows)
    # Verify the repeated tail between calibration and evaluation too.
    data(V,(15,16),c)
    pts, overall, lags = [], [], []
    for src, indices, start in [(V,range(16,32),f["cal_steps"]), (H,range(6),0)]:
        x = data(src,indices,c)[:,p]
        z = project(x,start,f)
        for i,series in enumerate(z):
            pts.extend(dict(source=src, step=i, tone=int(tone), real=v.real, imag=v.imag)
                       for tone,v in zip(TONES, series, strict=True))
        score, stats = summaries(src,z)
        print(score)
        print(stats)
        overall.append(score)
        lags.extend(stats)
    write("projections.csv",pts)
    write("results.csv",overall)
    write("lags.csv",lags)


if __name__ == "__main__":
    {"train":train,"test":test}[sys.argv[1]]()
