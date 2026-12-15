"""Apply one receiver per CHIME target, with no transfer of nuisance phases between bursts."""
import sys
import numpy as np
from audit import HERE, pin, record
from reduction import data, exposure, N
from receiver import at_order, choose, oracle, TAU, NTRIAL, ORDERS

sys.path.insert(0, str(HERE.parent/"sector_reference"))
from angles import WORD, fractions
sys.path.insert(0, str(HERE.parent/"kick_sky"))
from evaluate import run as four_read
sys.path.insert(0, str(HERE.parent/"missing_phase"))
from replay import evaluate as three_read


def cases(x, off, sigma, m, j):
    rng = np.random.default_rng([40219, 3, m, j])
    u = fractions(rng.integers(2, size=(NTRIAL, 1, N+51)))
    k = rng.integers(m, size=(NTRIAL, 2, N))
    axis = rng.uniform(-np.pi, np.pi, size=(NTRIAL, 2, 1))
    jitter = np.deg2rad(rng.normal(size=(NTRIAL, 2, N)))
    err = np.angle(x*x.sum(axis=1, keepdims=True).conj())
    shared = axis + (TAU/m)*(k[:, :1]+u)
    pos = rng.random((NTRIAL, 1, N))
    start = rng.integers(31, size=(NTRIAL, 1, 1))
    seq = fractions(WORD[(np.arange(N+51)+start)%31])
    counter = (np.arange(N)+rng.integers(m, size=(NTRIAL, 1, 1)))%m
    signal = np.sqrt(np.maximum(0., abs(x)**2-2*sigma**2))
    yield "ideal", shared+jitter, axis, k[:, :1]
    yield "full", shared+err, axis, k[:, :1]
    yield "noise", np.angle(signal*np.exp(1j*shared)+off), axis, k[:, :1]
    yield "counter", axis+(TAU/m)*(counter+seq)+jitter, axis, counter
    yield "zero", axis+(TAU/m)*u+jitter, axis, np.zeros_like(counter)
    yield "different", axis+(TAU/m)*(k+u)+jitter, axis, None
    yield "independent", axis+(TAU/m)*(k[:, :1]+pos)+jitter, axis, k[:, :1]


def project(y, w, cut, m):
    return [at_order(y, w, cut, order) for order in ORDERS if m is None or order == m]


def sky(x, off, w, cut):
    rows = {}
    for mode, y, wt, split in [("sky", x, w, cut), ("blank", off, w, cut),
                              ("reverse", x[:, ::-1], w[::-1], exposure.split(w[::-1]))]:
        rows[mode] = [{k:v[0] for k,v in r.items()}
                      for r, _ in project(np.angle(y)[None], wt, split, None)]
    chosen = int(choose(np.array([d["early"] for d in rows["sky"]])[None])[0])
    accepted = bool(chosen and rows["sky"][chosen-2]["passed"] and
                    not any(rows[k][chosen-2]["passed"] for k in ("blank","reverse")))
    return dict(chosen=chosen, accepted=accepted, **rows)


def injections(j, x, off, w, sigma, cut, obs, m):
    blank = np.array([d["passed"] for d in obs["blank"]])
    for mode, y, axis, labels in cases(x, off, sigma, m, j):
        results = project(y, w, cut, None)
        chosen = choose(np.stack([r["early"] for r,_ in results], axis=1))
        truth, origin = results[m-2]
        if mode == "full":
            for key in ("one_0", "two_0", "one_1", "two_1"):
                np.testing.assert_allclose(truth[key], obs["sky"][m-2][key], atol=1e-10, rtol=0)
        joint = np.zeros(NTRIAL, bool)
        veto = np.zeros_like(joint)
        for order in np.unique(chosen[chosen!=0]):
            idx = (chosen == order) & results[order-2][0]["passed"]
            joint |= idx
            if idx.any():
                rev, _ = at_order(y[idx, :, ::-1], w[::-1], exposure.split(w[::-1]), order)
                veto[idx] = rev["passed"] | blank[order-2]
        accepted = joint & ~veto
        exact = accepted & (chosen == m)
        r = dict(m=m, mode=mode, acquired=int((chosen==m).sum()), passed=int(joint.sum()),
                 veto=int(veto.sum()), accepted=int(accepted.sum()), exact=int(exact.sum()),
                 selected=chosen.tolist(), exact_mask=np.packbits(exact).tobytes().hex(),
                 true_order={k:int(truth[k].sum()) for k in ("early","late","angles","labels","passed")},
                 projections={k:float(np.median(truth[k])) for k in
                              ("one_0","one_1","two_0","two_1","width_0","width_1","agreement","largest")})
        if labels is not None:
            ok, n, length = oracle(y,w,cut,m,origin,axis,labels)
            r.update(kept=n, available=length, correct=ok.tolist(),
                     retained_accuracy=float(np.median(ok)/n) if n else None,
                     all_accuracy=float(np.median(ok)/length) if length else None)
        yield r


def run(create=False):
    for stage in ("plan", "reducer", "before_angles"):
        pin(stage)
    visits = list(data())
    measurements, trials = {}, {}
    for j,(name,x,off,cut) in enumerate(visits):
        w,sigma = exposure.weights(x,off)
        obs = measurements[name] = sky(x, off, w, cut)
        trials[name] = [row for m in (2,4,8) for row in injections(j,x,off,w,sigma,cut,obs,m)]
        if create:
            print(name, obs["chosen"], obs["accepted"],
                  [(r["m"],r["mode"], r["exact"]) for r in trials[name]], flush=True)
    record("sky", measurements, create)
    record("trials", trials, create)
    record("three", three_read(visits), create)
    record("four", four_read(visits), create)


if __name__ == "__main__":
    run("--create" in sys.argv)
