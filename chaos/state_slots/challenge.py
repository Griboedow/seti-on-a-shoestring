"""Aligned intervention benchmark and independent re-acquisition under extra noise."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import json
import hashlib
from slots import HERE, SCR, events, flux
from survey import panel, library, schedule_for, pin, FROZEN, PLAN, save

CASES = [("binary", f) for f in (.005,.01,.03,.10)]+[("timer",.03),("steady",.03)]
SIGMA = (0., .05, .25, 1.)


def aligned_run(job):
    key, stage, params = job
    f = SCR/f"{key}_{stage}.npz"
    if not f.exists() or params is None:
        return []
    with np.load(f) as z:
        sample = {k:z[k] for k in ("y","next")}
        pred = {k:z[k] for k in ("slots","raw")}
    def score(bits, a):
        return events(sample, pred, params, bits*np.log1p(-a))
    n = len(pred["slots"])
    rng = np.random.default_rng([911, int(key), ord(stage)])
    binary = rng.integers(2, size=n)
    rows = []
    for case, a in CASES:
        bits = binary if case == "binary" else np.arange(n)%2 if case == "timer" else np.ones(n)
        event = score(bits, a)
        rows.append(dict(TICID=int(key), stage=stage, case=case, depth=a, **event))
    return rows


def sample_keys():
    valid = [pd.read_csv(HERE/(v+".csv")).query("covered").set_index("TICID") for v in "ABC"]
    eligible = set.intersection(*(set(df.index) for df in valid))
    keys = []
    for group in ("active","hosts"):
        part = [str(k) for k in eligible if valid[0].loc[k,"group"] == group]
        part.sort(key=lambda k:hashlib.sha256(k.encode()).hexdigest())
        keys.extend(part[:16])
    assert len(keys) == 32
    return keys


def reacquire(job):
    k, params = job
    source = flux(panel("A")[k])
    lib = library(source)
    rows = []
    for stage in "BC":
        x = flux(panel(stage)[k])
        sample, original = schedule_for(x, lib, params, "all")
        idx = original["slots"]
        sent = sample["t"][idx]
        assert np.min(np.diff(sent)) >= 10
        rng = np.random.default_rng([32704, int(k), ord(stage)])
        bits = rng.integers(2, size=len(sent))
        gain = rng.normal(size=x.shape[1])*params["noise"][0]
        depth = -np.log(1.-.03)
        for f in SIGMA:
            y = x.copy()
            y[0, sent] -= bits*depth
            y[0] += gain*f
            actual, result = schedule_for(y, lib, params, "all")
            assert np.array_equal(sample["t"], actual["t"])
            rx = result["slots"]
            acquired = actual["t"][rx]
            if f == 0:
                assert np.array_equal(sent, acquired)
                np.testing.assert_allclose(original["local"][idx], result["local"][rx], atol=1e-10)
            both, a, b = np.intersect1d(sent, acquired, assume_unique=True, return_indices=True)
            residual = actual["y"][0,rx[b]]-result["local"][rx[b]]
            errors = int(((residual < -.5*depth) != bits[a]).sum())
            rows.append(dict(TICID=int(k), group=panel(stage)[k]["group"], stage=stage,
                             sigma=f, sent=len(sent), triggered=len(acquired), matched=len(both),
                             errors=errors, read=len(both)-errors))
    return rows


def aligned_results(df):
    hits = df.groupby(["case","depth","TICID"], as_index=False).agg(
        n=("stage","size"), covered=("complete","min"), passed=("signal","all"))
    hits["eligible"] = (hits.n == 3) & (hits.covered >= 64)
    hits["joint"] = hits.eligible & hits.passed
    return hits.groupby(["case","depth"], as_index=False)[["eligible","joint"]].sum()


def stats(table):
    a = table.groupby("sigma", as_index=False)[["sent","triggered","matched","errors","read"]].sum()
    a["recall"] = a.matched/a.sent
    a["precision"] = a.matched/a.triggered
    a["decoded"] = a["read"]/a.sent
    return a


def run():
    pin("plan.json", PLAN)
    pin("lock.json", FROZEN)
    models = json.loads((HERE/"models.json").read_text())
    jobs = [(k, models[k]) for k in sample_keys()]
    aligned = [(k, s, models[k]) for s in "ABC" for k in sorted(models, key=int)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        out = pd.DataFrame([r for result in pool.map(aligned_run, aligned, chunksize=8) for r in result])
        results = aligned_results(out)
        save("aligned", out)
        save("dimming_sensitivity", results)
        print(results.to_string(index=False), flush=True)
        rows = []
        for i, group in enumerate(pool.map(reacquire, jobs)):
            rows.extend(group)
            if (i+1) % 8 == 0:
                print(i+1, len(jobs), flush=True)
    table = pd.DataFrame(rows)
    save("reacquisition", table)
    save("noise", stats(table))
    print(stats(table).round(5).to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
