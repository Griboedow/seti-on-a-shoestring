"""Inject rolling and framed order restrictions into the archived photometry."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import numpy as np
import pandas as pd

from survey_paths import HERE, Exposure, represent, panel, visit, lock, write
from signals import MASK, PERM, MODES, MIN_CHUNKS, evaluate

FILES = ["injection_plan.md", "injections.py", "A_lock.json", "C.csv"]
TESTS = [(law, grid, ppm) for law in ("frame", "stream")
         for grid, ppm in [("fixed", 10000), ("blind", 10000), ("blind", 3000)]]
TESTS += [(name, "blind", 10000) for name in ("free", "changed", "repeat", "sine")]
TESTS += [("untouched", "none", 0)]


def targets():
    visits = [panel(stage) for stage in "ABC"]
    answer = []
    for group in ("active", "hosts"):
        n = 0
        for tic in sorted(visits[0], key=lambda i: hashlib.sha256(str(i).encode()).digest()):
            if visits[0][tic]["group"] != group:
                continue
            rows = [v[tic] for v in visits]
            views = [represent(visit(r), 3) for r in rows]
            if any(x is None or len(x[1]) < MIN_CHUNKS for x in views):
                continue
            answer.append((len(answer), rows))
            n += 1
            if n == 12:
                break
        assert n == 12
    return answer


def stream(mask, n, rng):
    gaps = {}
    for word in PERM[mask]:
        key = tuple(np.argsort(word[:3]))
        gaps.setdefault(key, []).append(int(word[3]))
    assert len(gaps) == 6 and all(len(g) == 2 for g in gaps.values())
    x = rng.random(3).tolist()
    for b in rng.integers(2, size=n+128):
        order = tuple(sorted(range(3), key=x[-3:].__getitem__))
        j = gaps[order][b]
        bounds = [0., *sorted(x[-3:]), 1.]
        x.append(.5*(bounds[j]+bounds[j+1]))
    return 2*np.array(x[-n:])-1


def waveform(mask, n, rng, law, stage):
    if law == "stream":
        return stream(mask, n, rng)
    if law == "changed" and stage == 2:
        mask = ~mask
    if law == "free":
        mask = np.ones(24, bool)
    m = (n+3)//4
    words = PERM[rng.choice(np.flatnonzero(mask), size=m)]
    if law == "repeat":
        words[:] = words[0]
    gain = rng.uniform(.65, 1, (m, 1))
    offset = rng.uniform(-.25, .25, (m, 1))
    return (gain*(2*words/3-1)+offset).ravel()[:n]


def plant(v, tic, idx, stage, law, grid, ppm):
    if law == "untouched":
        return v, np.nan
    rng = np.random.default_rng([81214, tic, stage])
    p = 3. if grid == "fixed" else np.random.default_rng([1704, tic]).uniform(3.8, 6.8)*(1+.002*stage)
    phase = rng.random()
    starts = v.t-.5
    n = int(np.ceil((max(v.cad[-1], v.t[-1])+1)/p))+4
    if law == "sine":
        wave = np.sinc(1/p)*np.sin(2*np.pi*(v.t/p+phase))
    else:
        z = waveform(MASK[idx], n, rng, law, stage)
        if grid == "fixed":
            wave = z[v.cad//3]
        else:
            j = np.floor(starts/p+phase).astype(int)
            first = np.clip((j+1-phase)*p-starts, 0, 1)
            wave = first*z[j]+(1-first)*z[j+1]
    y = v.values.copy()
    y[:2] += np.median(y[0])*ppm*1.e-6*np.array([[1.], [v.crowd]])*wave
    return Exposure(v.cad, v.t, y, v.crowd), p


def job(task):
    i, rows = task
    originals = [visit(r) for r in rows]
    tic = rows[0]["TICID"]
    idx = (17*i+5) % 76
    results = []
    for law, grid, ppm in TESTS:
        vs = [plant(v, tic, idx, s, law, grid, ppm) for s, v in enumerate(originals)]
        # Run the identical two ordering searches. The horizon fit does not enter them.
        views = {m: represent(vs[0][0], m) for m in MODES}
        for track in ("stream", "frame"):
            r = dict(TICID=tic, group=rows[0]["group"], law=law, grid=grid, ppm=ppm, track=track,
                     planted=idx, passed=False, exact=False)
            results.append(r)
            selected = []
            for mode, obs in views.items():
                if obs is not None:
                    result = evaluate(obs, track, dict(mode=mode, period=obs[2]), discover=True)
                    if result is not None:
                        selected.append(result)
            if not selected:
                continue
            f = max(selected, key=lambda x: x["margin"])
            r.update(mode=f["mode"], mask=f["mask"])
            outcomes = [f]+[evaluate(represent(v, f["mode"]), track, f) for v, _ in vs[1:]]
            exact = track == law and f["mask"] == idx
            passed = True
            for stage, x, (_, p) in zip("ABC", outcomes, vs, strict=True):
                r["true_"+stage] = p
                if x is None:
                    passed = False
                    continue
                r["margin_"+stage] = x["margin"]
                r["period_"+stage] = x["period"]
                passed &= x["passed"]
                exact &= abs(x["period"]/p-1) <= .005
            r.update(passed=passed, exact=passed and exact)
    return results


if __name__ == "__main__":
    lock("injections", FILES, True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        out = [x for results in pool.map(job, targets()) for x in results]
    write("injections", out)
    print(pd.DataFrame(out).groupby(["law", "grid", "ppm", "track"])[["passed", "exact"]].sum().unstack().to_string())
