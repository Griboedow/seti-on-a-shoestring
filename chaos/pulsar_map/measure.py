"""One frozen expanding-map prediction, including all failed control checks."""
import sys
import json
import numpy as np
import pandas as pd
from ranges import HERE, get, load, longitude, COARSE, NU, T, pin, FROZEN
from acquire import FREQ

MULT = np.array([-3, -2, 2, 3])


def summary(x):
    """x is gate by spin by trial. Return trial by multiplier statistics."""
    x = x.astype(complex)
    power = (abs(x)**2).mean(axis=1)
    ratio = power[0]/np.maximum(power[1], 1e-30)
    d = np.angle(x[:, 1:]*np.conj(x[:, :-1]))
    m = np.stack([np.exp(1j*(d[:, 1:]-g*d[:, :-1])).mean(axis=1) for g in MULT], axis=-1)
    harmonics = np.stack([abs(np.exp(1j*abs(g)*d[0]).mean(axis=0)) for g in MULT], axis=-1)
    spread = np.maximum(abs(np.exp(1j*d[0]).mean(axis=0))[:, None], harmonics)
    eligible = (ratio[:, None] >= 2) & (spread <= .40) & (abs(m[1]) <= .40)
    return dict(ratio=np.broadcast_to(ratio[:, None], spread.shape), moment=spread,
                strength=abs(m[0]), angle=np.angle(m[0]), off=abs(m[1]), eligible=eligible)


def evaluate(s, theta):
    projected = s["strength"]*np.cos(s["angle"]-theta)
    passed = s["eligible"] & (projected >= .40) & (projected >= s["off"]+.15)
    return {**s, "projected": projected, "passed": passed}


def choose(x):
    power = (abs(x)**2).mean(axis=1, dtype=float)
    q = power[1].reshape(-1, T).mean(axis=1)
    keep = (q >= .25*np.median(q)) & (q <= 4*np.median(q))
    bins = np.flatnonzero(np.repeat(keep, T) & (power[0] >= 2*power[1]))
    s = summary(x[:, :, bins])
    score = np.where(s["eligible"], s["strength"], -np.inf)
    assert np.isfinite(score).any(), "No successful acquisition"
    i, j = np.unravel_index(score.argmax(), score.shape)
    b = int(bins[i])
    fixture = np.flatnonzero(np.repeat(keep, T))
    samples = np.random.default_rng(35864).choice(fixture[fixture != b], 64, replace=False)
    return dict(bin=b, g=int(MULT[j]), angle=float(s["angle"][i, j]), rival=float(score[i, j]),
                mhz=float(438+20*NU.ravel()[b]), bins=int(len(keep)*T), ratio_bins=int(len(bins)),
                eligible_pairs=int(s["eligible"].sum()), excluded=COARSE[~keep].tolist(),
                samples=samples.tolist(), rms=np.sqrt(q[samples//T]).tolist())


def spin(x, r):
    keep = ~np.isin(COARSE, r["excluded"])
    p = (abs(x)**2).reshape(2, 32, -1, T).mean(axis=3, dtype=float)
    d = 2*(p[0]-p[1])/np.maximum(p[0]+p[1], 1e-30)
    return pd.DataFrame({key: np.median(d[:, keep & band], axis=1)
                         for key, band in [("low", FREQ[COARSE] < 438),
                                           ("high", FREQ[COARSE] > 438), ("all", keep)]})


def score(u, rule):
    j = MULT.tolist().index(rule["g"])
    s = evaluate(summary(u[:, :, None]), rule["angle"])
    return {k: v[0, j].item() for k, v in s.items()}


def run(stage):
    get(stage)
    x = load(stage, longitude())
    f = HERE/"forecast.json"
    if stage == "G":
        chosen = choose(x)
        if not f.exists():
            f.write_bytes((json.dumps(chosen, indent=2)+"\n").encode())
        old = json.loads(f.read_text())
        for key in ["bin", "g", "excluded", "samples", "eligible_pairs"]:
            assert chosen[key] == old[key]
        for key in ["angle", "rival", "rms"]:
            np.testing.assert_allclose(chosen[key], old[key], atol=1e-5)
    rule = json.loads(f.read_text())
    u = x[:, :, rule["bin"]].astype(complex)
    coeff = pd.DataFrame(dict(on_i=u[0].real, on_q=u[0].imag, off_i=u[1].real, off_q=u[1].imag))
    rec = score(u, rule)
    sp = spin(x, rule)
    for label, df in [("spin", sp), ("coeff", coeff), ("score", pd.DataFrame([rec]))]:
        out = HERE/(stage+"_"+label+".csv")
        if out.exists():
            np.testing.assert_allclose(pd.read_csv(out).to_numpy(float), df.to_numpy(float), atol=1e-6)
        else:
            df.to_csv(out, index=False, lineterminator="\n", float_format="%.13g")
    sample = x[:, :, rule["samples"]]
    fixture = HERE/(stage+"_noise.npy")
    if fixture.exists():
        np.testing.assert_allclose(np.load(fixture), sample, rtol=2e-5, atol=1e-3)
    else:
        np.save(fixture, sample)
    if stage == "G":
        pin("lock.json", FROZEN, True)
    print(stage, rule["g"], rule["mhz"], rec, sp.mean().to_dict(), flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        run(key)
