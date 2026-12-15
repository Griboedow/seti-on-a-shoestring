"""Boundary discrimination after lag and motion acquisition."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MOTION = HERE.parent/"drifting_echo"
sys.path.insert(0, str(MOTION))
from detector import D, analyze, configuration, likelihood, rotate, split
from survey import local
from challenge_motion import STAGES, TARGETS
from simulate import scene, observe
from stress import fields

CASES = [(kind, a) for kind in ("chaos", "iid") for a in (.20, .40, .80)]
CASES += [(kind, .40) for kind in ("steady", "sine", "angle", "gaussian", "clipped", "timer",
                                  "counter", "biased")]+[("absent", 0.)]
JOBS = [(name, i) for i in range(60, 84) for name in TARGETS]
LOCK = ["protocol.md", "edges.py"]+["../drifting_echo/"+f for f in
        ("detector.py", "survey.py", "challenge_motion.py", "simulate.py", "stress.py")]+[
            "../signed_echo/challenge.py", "../signed_echo/fit.npz",
            "../signed_echo/near.npz", "../signed_echo/far.npz"]


def pin(create=False):
    key = HERE/"plan.json"
    hashes = {}
    for filename in LOCK:
        b = (HERE/filename).read_bytes()
        hashes[filename] = hashlib.sha256(b if filename.endswith(".npz") else
                                           b.replace(b"\r\n", b"\n")).hexdigest()
    if create and not key.exists():
        key.write_bytes((json.dumps(hashes, indent=2)+"\n").encode())
    assert json.loads(key.read_text()) == hashes


def corr(x, y):
    x, y = x-x.mean(), y-y.mean()
    return float((x @ y)/np.sqrt(max((x @ x)*(y @ y), 1e-30)))


def boundary(u, width):
    mid = len(u)//2
    origin = likelihood(u[:mid], width)["origin"]
    held = u[mid:].real
    symbols = split(held-held.mean(), width, (origin-mid) % width)
    a, b = symbols[:, :width//2].mean(axis=1), symbols[:, width//2:].mean(axis=1)
    within = corr(a, b)
    across = corr(b[:-1], a[1:])
    level = (a+b)/2
    periodic = max(abs(corr(level[:-j], level[j:])) for j in range(1, 17))
    edge = within >= .25 and within-across >= .20 and abs(across) <= .25
    return dict(origin=origin, within=within, across=across, periodic=periodic, edge=edge)


def extra(m, field_index, i, stage):
    """Fixed-clock signs with either imbalance or a source-free autonomous counter."""
    rng = np.random.default_rng([2195, field_index, i, stage])
    k = (m["t"]-m["offset"])//m["width"]+1
    count = int(k.max())+1
    first = rng.integers(0, 100000)
    timer = np.fromiter((1 if int(first+j).bit_count() % 2 else -1 for j in range(count)),
                        dtype=float, count=count)
    biased = np.where(rng.random(count) < .8, 1, -1)
    return {key:observe({**m, "bits":values[k]}, .4, "iid")
            for key, values in (("counter", timer), ("biased", biased))}


def trial(job):
    name, i = job
    j = list(TARGETS).index(name)
    models = [scene(name, i, stage) for stage in STAGES]
    other = [{**fields(m, i, j, a), **extra(m, j, i, a)} for a, m in enumerate(models)]
    rows = []
    for case, amp in CASES:
        fixed = None
        keep, track, edges, novel = True, True, True, True
        traces = {}
        for stage, m, alt in zip(STAGES, models, other):
            x = alt[case] if case in ("angle", "gaussian", "clipped", "counter", "biased") else observe(m, amp, case)
            r = analyze(x, fixed)
            if fixed is None:
                fixed = configuration(r)
            u = rotate(x, r)
            best = likelihood(u)
            keep &= local(r, fixed[3]) and best["width"] == fixed[3]
            track &= r["delay"] == m["delay"] and abs(r["hz"]-m["hz"]) < .1
            q = boundary(u, fixed[3])
            edges &= q["edge"]
            novel &= q["periodic"] < .60
            traces.update({stage+"_"+key:value for key, value in q.items()})
        has_clock = case in ("chaos", "iid", "counter", "timer", "biased")
        rows.append(dict(name=name, trial=i, case=case, amp=amp, scale=m["width"],
                         selected=fixed[3], true_clock=has_clock, track=track, original=keep,
                         boundary=bool(keep and edges), final=bool(keep and edges and novel),
                         exact=bool(keep and edges and novel and track and has_clock and
                                    fixed[3] == m["width"]), **traces))
    return rows


def summary(df):
    return df.groupby(["case","amp"], as_index=False, sort=False).agg(
        trials=("trial","size"), gate=("original","sum"), edges=("boundary","sum"),
        kept=("final","sum"), correct_parameters=("exact","sum"))


def replay():
    with ProcessPoolExecutor(max_workers=4) as pool:
        return pd.DataFrame([r for part in pool.map(trial, JOBS) for r in part])


if __name__ == "__main__":
    pin(True)
    rows = replay()
    out = summary(rows)
    for filename, df in (("trials.csv", rows), ("summary.csv", out)):
        path = HERE/filename
        if path.exists():
            pd.testing.assert_frame_equal(df, pd.read_csv(path), check_exact=False, atol=1e-8)
        else:
            df.to_csv(path, index=False, lineterminator="\n", float_format="%.11g")
    print(out.to_string(index=False))
