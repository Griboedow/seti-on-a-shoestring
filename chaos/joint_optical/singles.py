"""Fixed-period check of the five isolated discovery features, without reselection."""
import gzip
import json

import numpy as np

from survey import HERE, load, manifests, verify_lock, write_table
from receiver import POWER, GAIN, extract, codes, evaluate, ranks


def at_period(v, period):
    ok = np.diff(v.cad) == 1
    t = ((v.t[:-1]+v.t[1:])*.5)[ok]
    d = np.diff(v.values, axis=1)[:, ok]**2
    d = np.minimum(d, np.quantile(d, .98, axis=1, keepdims=True))
    d -= d.mean(axis=1, keepdims=True)
    z = d @ np.exp((-2j*np.pi/period)*t)
    pdc, sap, sky = abs(z)**2 / (d*d).sum(axis=1)
    return dict(period=period, phase=float((-np.angle(z[0])/(2*np.pi)) % 1),
                power=min(pdc, sap), sky_power=sky,
                clock=bool(min(pdc, sap) >= POWER and sky < min(pdc, sap)/2))


def rotations(y, pos, a, r):
    rng = np.random.default_rng([7372, int(a is not None)])
    n = y.shape[-1]
    result = []
    for _ in range(999):
        j = (rng.integers(n, size=(len(pos), 1))+np.arange(n)) % n
        moved = np.take_along_axis(y, j[None, :, :], axis=2)
        result.append(codes(moved, pos, a)["loss"])
    bits = y[0] > 0
    return dict(agree=float((bits[:, 1:] == bits[:, :-1]).mean()),
                as_low=int(np.sum(np.array(result) <= r["loss"])), rotations=len(result),
                median_loss=float(np.median(result)))


def main():
    verify_lock()
    bank = json.loads(gzip.decompress((HERE/"models.json.gz").read_bytes()))
    a, b = manifests("A"), manifests("B")
    out = []
    for k, (f, fit) in bank.items():
        if f.get("votes") != 1:
            continue
        tic = int(k)
        flag = next(k for k in ("code", "law", "clock") if f[k])
        first = a[(a.TICID == tic) & (a.sector == f["sector"])].iloc[0].to_dict()
        later = b[(b.TICID == tic) & (b.crowd >= .8) & (b.status == "ok")].iloc[0].to_dict()
        v = load(dict(later, later=True))
        check = at_period(v, f["period"])
        record = dict(TICID=tic, flag=flag, a_sector=first["sector"], b_sector=later["sector"],
                      minutes=2*f["period"], a_power=f["power"], a_score=f["score"],
                      a_bad=f["bad"], a_words=f["words"], **check)
        y, pos = extract(v, check)
        record["chunks"] = len(pos)
        if len(pos) >= 8:
            stats = evaluate(fit, ranks(y, "magnitude"))
            record.update(score=stats["score"], law=stats["score"] >= GAIN, **codes(y, pos, f))
        if flag == "code":
            old, indices = extract(load(first), f)
            for tag, obs, idx, trained, r in [("A", old, indices, None, f),
                                              ("B", y, pos, f, record)]:
                if len(idx) >= 8 and "loss" in r:
                    result = rotations(obs, idx, trained, r)
                    record.update({tag+"_"+k: v for k, v in result.items()})
        record["recurs"] = record.get(flag)
        out.append(record)
    assert len(out) == 5
    write_table("singles.csv", out)
    for r in out:
        print(r["TICID"], r["flag"], r["recurs"], r.get("A_as_low"), r.get("B_as_low"))


if __name__ == "__main__":
    main()
