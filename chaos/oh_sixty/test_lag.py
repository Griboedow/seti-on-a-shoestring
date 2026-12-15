"""Conditional maximum coincidences and two preregistered checks at a fixed lag."""
from itertools import combinations
import sys
import numpy as np
import pandas as pd

from blocks import ROOT, SEQ, grid, check
from windows import TRACKS
sys.path.insert(0, str(ROOT.parent / "repeat_link"))
from lag import values, lag_list, TOL
sys.path.pop(0)
P = 60
SHIFTS = np.array([grid(i)[2] for i in SEQ])
NB = (8, 20)


def rank(control, data):
    return (1 + int(np.count_nonzero(control >= data-TOL))) / (len(control)+1)


def corr(x, y):
    a = x - x.mean(axis=-1, keepdims=True)
    b = y - y.mean(axis=-1, keepdims=True)
    q = np.sum(a*b, axis=-1)
    d = np.sqrt(np.sum(a*a, axis=-1)*np.sum(b*b, axis=-1))
    return np.divide(q, d, out=np.zeros_like(q), where=d > 0)


def winners(v):
    return np.argmax(v >= v.max(axis=-1, keepdims=True)-TOL, axis=-1)


def prior(original):
    """Retain the full look-elsewhere operation across lags and visit pairs."""
    z = [(original[k][:,0].T.imag > 0).astype(np.int8) for k in "ABC"]
    lag = lag_list(min(q.shape[-1] for q in z))
    v = np.stack([values(q) for q in z])
    peak = v.min(axis=1)
    best = winners(peak)
    j = int(np.flatnonzero(lag == P)[0])
    published = pd.read_csv(ROOT.parent / "repeat_sky" / "W3_sky.csv")
    np.testing.assert_array_equal(lag[best], published.best)
    np.testing.assert_allclose(peak.max(axis=1), published.best_score, rtol=0, atol=TOL)
    weak, strong = np.sort(peak[1:, j])
    actual = np.sort(peak, axis=0)[1].max()
    result, audit = [], []
    rng = np.random.default_rng(601944)
    for size in NB:
        null = []
        for i, q in enumerate(z):
            n = q.shape[-1]
            obs = v[i,:,j] / np.sqrt(n-P)
            np.testing.assert_allclose(obs, corr(q[:,:-P], q[:,P:]), atol=TOL)
            blocks = np.split(np.arange(n), np.arange(size,n,size))
            ids = np.stack([np.concatenate([blocks[t] for t in rng.permutation(len(blocks))])
                            for _ in range(9999)])
            ref = np.concatenate([values(q[:,ix]).min(axis=0) for ix in np.array_split(ids, 25)])
            null.append(ref)
            result.append(dict(stage="ABC"[i], block=size, n=n, best=lag[best[i]],
                               best_score=peak[i,best[i]], r0=obs[0], r1=obs[1],
                               score60=peak[i,j], fixed=rank(ref[:,j], peak[i,j]),
                               scan=rank(ref.max(axis=1), peak[i,j])))
        trials = np.stack(null, axis=1)
        w, high = winners(trials), trials.max(axis=2)
        same = w[:,1] == w[:,2]
        any_pair, both = np.zeros(len(w), bool), np.zeros(len(w), bool)
        for a,b in combinations(range(3), 2):
            equal = w[:,a] == w[:,b]
            any_pair |= equal
            both |= equal & (np.minimum(high[:,a], high[:,b]) >= weak-TOL) & (
                            np.maximum(high[:,a], high[:,b]) >= strong-TOL)
        broad = np.sort(trials, axis=1)[:,1].max(axis=1)
        audit.append(dict(block=size, permutations=len(w), BC_matching=int(same.sum()),
                          any_matching=int(any_pair.sum()), any_matching_strong=int(both.sum()),
                          BC_rank=rank(same, 1), any_rank=rank(any_pair, 1),
                          any_strong_rank=rank(both, 1), weaker=weak,
                          any_lag_rank=rank(broad, weak), max_weaker=actual,
                          max_weaker_rank=rank(broad, actual)))
    return pd.DataFrame(result), pd.DataFrame(audit)


def randomization():
    rng = np.random.default_rng(601945)
    out = {}
    for size in NB:
        n = 240//size
        blocks = np.broadcast_to(np.arange(n), (len(SEQ), 4095, n))
        ix = rng.permuted(blocks, axis=-1).astype(np.int16)
        out[size] = (ix[...,None]*size + np.arange(size, dtype=np.int16)).reshape(len(SEQ),4095,240)
    out["phase"] = rng.integers(P, size=(len(SEQ),4095))
    return out


def lag_test(bits, ids, n):
    # For binary data a,b and a*b each have exact integer sums.
    out = np.zeros((n, 2), dtype=float)
    for v, idx in zip(bits, ids, strict=True):
        for j in range(2):
            x = v[:,j][idx[:n]]
            a, b = x[:,:-P], x[:,P:]
            sa, sb, both = [u.sum(axis=-1, dtype=float) for u in (a, b, a & b)]
            m = a.shape[-1]
            den = np.sqrt(sa*(m-sa)*sb*(m-sb))
            out[:,j] += np.divide(m*both-sa*sb, den, out=np.zeros(n), where=den>0)
    return (out / len(bits)).min(axis=1)


def folded(x, phase):
    idx = (np.arange(len(x))+phase) % P
    return np.array([np.bincount(idx, weights=q, minlength=P) for q in x.T]), np.bincount(idx)


def shifted(x, shifts):
    return x[:, (np.arange(P)[None,:] - shifts[:,None]) % P].transpose(1,0,2)


def evaluate(train, test, draws, n):
    b, c = [a.imag > 0 for a in train]
    fresh = test.imag > 0
    per = corr(fresh[:,:-P].transpose(0,2,1), fresh[:,P:].transpose(0,2,1))
    mean = per.mean(axis=0)
    r = [rank(lag_test(fresh, draws[k], n), mean.min()) for k in NB]
    lag_ok = mean.min() >= .10 and max(r) <= .01
    u, nu = folded(b, 0)
    v, nv = folded(c, grid(12)[2])
    ab = corr((u/nu)[::-1], shifted(v/nv, np.arange(P)))
    bc = np.mean(ab.min(axis=1) >= ab[0].min()-TOL)
    template = ((u+v)/(nu+nv))[::-1]
    profiles = np.stack([folded(x, shift)[0]/4 for x,shift in zip(fresh, SHIFTS, strict=True)])
    transfer = corr(template, profiles.mean(axis=0))
    summed = np.zeros((n, 2, P))
    for profile, shifts in zip(profiles, draws["phase"], strict=True):
        summed += shifted(profile, shifts[:n])
    ref = corr(template, summed / len(profiles)).min(axis=1)
    pr = rank(ref, transfer.min())
    clock_ok = transfer.min() > 0 and pr <= .01
    return dict(r0=mean[0], r1=mean[1], rank8=r[0], rank20=r[1], lag_pass=bool(lag_ok),
                BC0=ab[0,0], BC1=ab[0,1], BC_rank=bc,
                transfer0=transfer[0], transfer1=transfer[1], shift_rank=pr,
                phase_pass=bool(clock_ok), passed=bool(lag_ok and clock_ok)), per


def measurements(original, new, draws):
    stats, visits = [], []
    for i, field in enumerate(TRACKS):
        train = [original[s][:,i] for s in "BC"]
        q, per = evaluate(train, new[:,:,i], draws, 4095)
        stats.append(dict(track=field, **q))
        for seq, row in zip(SEQ, per, strict=True):
            visits.append(dict(track=field, seq=seq, r0=row[0], r1=row[1]))
    return pd.DataFrame(stats), pd.DataFrame(visits)


def injections(original, new, draws, veto):
    rng = np.random.default_rng(601946)
    data = [original[s][:,0] for s in "BC"] + list(new[:,:,0])
    origins = [0, grid(12)[2], *SHIFTS]
    results = []
    for j in range(24):
        word = rng.choice([-1,1], size=P)
        aligned = [word[(np.arange(len(a))+d)%P] for a,d in zip(data,origins,strict=True)]
        reset = [word[(np.arange(len(a))+rng.integers(P))%P] for a in data]
        independent = [rng.choice([-1,1], size=len(a)) for a in data]
        for kind, amp, order in [("weak",3,aligned), ("strong",15,aligned),
                                 ("reset",15,reset), ("independent",15,independent)]:
            changed = [a*np.exp(2j*np.deg2rad(amp)*x[:,None]) for a,x in zip(data,order,strict=True)]
            q, _ = evaluate(changed[:2], np.stack(changed[2:]), draws, 999)
            results.append(dict(trial=j, kind=kind, degrees=amp, **q, clean=q["passed"] and not veto))
    return pd.DataFrame(results)
