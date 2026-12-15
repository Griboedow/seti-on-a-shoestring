"""Evaluate a frozen pump selection on independent starts without resets between signs."""
import hashlib
import json

import numpy as np

from physics import HERE, GPU, angle, initial, measure, metrics, probability, radius, wrap, SIGMA

COUNT = 8192
BASE = (1, 1., 1.)


def selection():
    for path, want in json.loads((HERE/"forecast.json").read_bytes()).items():
        assert hashlib.sha256((HERE/path).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == want
    d = json.loads((HERE/"choice.json").read_bytes())["winner"]
    return d["s"], d["a"], d["k"]


def stream(e, pars, start):
    rng = np.random.default_rng(3248)
    z = start
    cols = []
    for j in range(32):
        sign = 2*rng.integers(2, size=len(z))-1
        z1 = e.run(z, pars)
        z2 = np.empty_like(z1)
        for k in (-1, 1):
            z2[sign == k] = e.run(z1[sign == k], pars, sign=k)
        z3 = e.run(z2, pars)
        r, keep = measure(z, z1, z3)
        margin = sign*r
        # The amplitude floor guards both the transfer and the angular noise convention.
        radii = np.maximum(.1, np.stack([radius(q) for q in (z, z1, z3)]))
        sd = SIGMA*np.sqrt(np.sum((np.array([2., 3., 1.])[:, None]/radii)**2, axis=0))
        equal = np.where(keep, probability(margin, np.sqrt(14)*SIGMA), 0.)
        scaled = np.where(keep, probability(margin, sd), 0.)
        cols.append(dict(index=j, available=int(keep.sum()), gross=float(equal.mean()),
                         amplitude_noise=float(scaled.mean()), positive=int((sign > 0).sum()),
                         correct_clean=int((keep & (margin > 0)).sum())))
        if j != 31:
            z = e.run(z3, pars)
    return dict(rows=cols, coverage=float(np.mean([v["available"]/len(start) for v in cols])),
                gross=float(np.mean([v["gross"] for v in cols])),
                amplitude_noise=float(np.mean([v["amplitude_noise"] for v in cols])),
                change=cols[-1]["gross"]-cols[0]["gross"])


def divergence(e, pars, start, eps):
    z = start.copy()
    direction = np.array([1., 2., -3., 4.])/np.sqrt(30.)
    good = radius(z) >= .1
    logs = []
    for j in range(88):
        joined = np.vstack([z, z+eps*direction])
        z, other = np.split(e.run(joined, pars), 2)
        d = other - z
        size = np.linalg.norm(d, axis=1)
        good &= (radius(z) >= .1) & (size > 0.) & np.isfinite(size)
        direction = d / np.where(good, size, 1.)[:, None]
        if j >= 24:
            logs.append(np.log(np.where(good, size/eps, 1.)))
    mean = np.array(logs).mean(axis=0)[good]
    return dict(valid=len(mean), positive=int((mean > 0).sum()),
                percentiles=np.percentile(mean, [5, 50, 95]).tolist(), means=mean.tolist())


def test(e, pars):
    z = e.run(initial(COUNT, 3247), pars, cycles=64)
    z1, z3 = e.packet(z, pars)
    print("Paired", pars, metrics(z, z1, z3), flush=True)
    sm = z[::32]
    u, v = e.packet(sm, pars, rate=256)
    r, keep = measure(z, z1, z3)
    refined, fine = measure(sm, u, v)
    both = keep[:, ::32] & fine
    err = float(np.max(np.abs(wrap(refined-r[:, ::32]))[both]))
    assert err < .002 and np.array_equal(fine, keep[:, ::32])
    rows = dict(primary=metrics(z, z1, z3), strict=metrics(z, z1, z3, .5),
                refinement=err, stream=stream(e, pars, z))
    cols = dict(z0=z, z1=z1, z3=z3, refined=refined)
    if pars != BASE:
        rows["stretch"] = [divergence(e, pars, sm, eps) for eps in (1e-7, 1e-6)]
    print("Stream", pars, rows["stream"]["gross"], rows["stream"]["coverage"], flush=True)
    for row in rows.get("stretch", []):
        print("Divergence", row["valid"], row["percentiles"], flush=True)
    return rows, cols


def main():
    e = GPU()
    result = {}
    out = {}
    for key, pars in [("selected", selection()), ("original", BASE)]:
        result[key], data = test(e, pars)
        out.update({key+"_"+k: v for k, v in data.items()})
    if not (HERE/"validation.json").exists():
        np.savez_compressed(HERE/"packets.npz", **out)
        (HERE/"validation.json").write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
    else:
        saved = json.loads((HERE/"validation.json").read_bytes())
        for key in ["selected", "original"]:
            for section in ["primary", "stream"]:
                print(key, section, "gross difference from saved ensemble",
                      result[key][section]["gross"]-saved[key][section]["gross"])


if __name__ == "__main__":
    main()
