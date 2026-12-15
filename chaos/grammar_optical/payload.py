"""Grade the known binary choice in synthetic B visits, including missing packets."""
import numpy as np
import pandas as pd

from retest import add
from model import HERE, BLOCK, Exposure, timing, extract, uniform
from records import csv, panel, read_visit, lock

FILES = ["payload.py", "payload_plan.md", "spectrum.csv", "spectrum_lock.json"]


def decode(x, k):
    second = np.arange(3) if k == 3 else np.array([2, 0, 3, 1])
    return (x[..., 2:] - x[..., :-2] - second[x[..., 1:-1]]) % k


def receive(v, k):
    v = Exposure(v.cad-v.cad[0], v.t, v.values, v.crowd)
    fit = timing(v)
    y, pos = extract(v, fit)
    assert len(pos) >= 8
    symbols = (k*uniform(y[0])).astype(int)
    estimates = decode(symbols, k)
    index = pos[:, None]+np.arange(2, BLOCK)
    return fit, index.ravel(), estimates.ravel()


def grade(original, row):
    t = row.TICID
    k = int(row.waveform[-1])
    v, p = add(original, t, 1, row.waveform, row.ppm)
    # Regenerate the original innovations independently of the decoding procedure.
    rng = np.random.default_rng([361905, t, 1])
    phase = rng.random()
    n = int(np.ceil((v.t[-1]+.5)/p))+3
    rng.integers(k, size=n)
    source = rng.integers(2, size=n)
    stop = int(np.floor((v.t[-1]+.5)/p+phase))
    total = stop-2
    result = dict(TICID=t, waveform=row.waveform, ppm=row.ppm, acquired=row.exact,
                  sent=total, correct=0, wrong=0, invalid=0, unobserved=total)
    if row.exact:
        fit, position, bit = receive(v, k)
        assert abs(fit["period"]/p-1) <= .005
        origin = int(np.floor(fit["period"]*(.5+fit["phase"])/p+phase))
        j = position+origin
        valid = (j >= 2) & (j < stop)
        j, bit = j[valid], bit[valid]
        assert (np.diff(j) > 0).all()
        result.update(correct=int((bit == source[j]).sum()),
                      wrong=int(((bit < 2) & (bit != source[j])).sum()),
                      invalid=int((bit >= 2).sum()), unobserved=total-len(j))
    return result


def summarize(rows):
    d = rows.groupby(["waveform", "ppm"]).sum(numeric_only=True).drop(columns="TICID")
    d["error"] = d.wrong/(d.correct+d.wrong)
    d["delivery"] = d.correct/d.sent
    return d


if __name__ == "__main__":
    lock(HERE/"payload_lock.json", FILES)
    trials = pd.read_csv(HERE/"spectrum.csv")
    lookup = {r["TICID"]: r for r in panel("old", "B")}
    packets = []
    for tic, group in trials[trials.waveform.isin(["memory3", "memory4"])].groupby("TICID"):
        v = read_visit(lookup[tic])
        packets.extend(grade(v, row) for row in group.itertuples())
    csv("payload.csv", packets)
    print(summarize(pd.DataFrame(packets)).to_string())
