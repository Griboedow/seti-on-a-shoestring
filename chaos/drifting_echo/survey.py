"""Frozen nonzero differential-frequency search and independent comparisons."""
import sys
import json
import numpy as np
import pandas as pd
from capture import HERE, FIELD, LINES, FIRST, PLAN, LOCK, pin, load, acquire, write
from detector import analyze, configuration, peak


def profile(x):
    p = (abs(x)**2).mean(axis=(1, 2), dtype=float)
    return float(p[0]/p[1:].mean())


def local(r, width):
    return bool(r["width"] == width and r["score"] >= .16 and r["gain"] >= .005 and
                .2 <= r["positive"] <= .8 and .2 <= r["changes"] <= .8 and r["stationary"] <= .35)


def predictions(data):
    rows, rules = [], {}
    for key in LINES:
        x = data[key]
        item = analyze(x[0])
        rules[key] = configuration(item)
        rows.append(dict(line=int(key), contrast=profile(x), **item))
    return pd.DataFrame(rows), rules


def train():
    acquire("A", FIELD[0])
    table, rules = predictions(load("A", FIELD[0]))
    write("selection.csv", table)
    f = HERE/"forecast.json"
    if not f.exists():
        f.write_bytes((json.dumps(rules, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == rules
    pin("lock.json", LOCK, True)
    print(table.round(5).to_string(index=False), flush=True)


def references(stage, on, rules):
    rng = np.random.default_rng(90731+ord(stage))
    rows = []
    original = {k:np.fft.fft(on[k][0].astype(complex)) for k in LINES}
    for _ in range(199):
        results = {}
        for k in LINES:
            z = original[k]
            angles = rng.uniform(-np.pi, np.pi, z.shape[-1])
            y = np.fft.ifft(z*np.exp(1j*angles))
            results[k] = peak(y, rules[k][:3])["score"]
        rows.append({**results, "maximum":max(results.values())})
    return pd.DataFrame(rows)


def evaluate(stage, on, off, rules):
    scores = []
    refs = None if stage == "A" else references(stage, on, rules)
    for k in LINES:
        x, y = on[k], off[k]
        cfg = rules[k]
        main = analyze(x[0], None if stage == "A" else cfg)
        # Reacquire the width as a diagnostic only, never replace the forecast.
        free = analyze(x[0], None if stage == "A" else (*cfg[:3], None))
        control = [peak(b, cfg[:3])["score"] for b in (x[1], x[2], y[0])]
        covered = profile(x) >= 1.30 and profile(x) >= 1.20*profile(y)
        margin = main["score"]-max(control)
        above = int((refs.maximum >= main["score"]).sum()) if refs is not None else -1
        passed = bool(covered and local(main, cfg[3]) and free["width"] == cfg[3] and
                      margin >= .06 and above <= 1)
        scores.append(dict(line=int(k), **main, selected=free["width"], first=control[0],
                           second=control[1], other=control[2], margin=margin,
                           contrast=profile(x), other_contrast=profile(y), covered=covered,
                           exceed=above, tail=(above+1)/200 if above >= 0 else -1., passed=passed))
    return pd.DataFrame(scores), refs


def validate():
    pin("plan.json", PLAN)
    pin("lock.json", LOCK)
    rules = json.loads((HERE/"forecast.json").read_text())
    for stage in FIRST:
        if stage != "A":
            acquire(stage, FIELD[0])
        acquire(stage, FIELD[1])
        table, refs = evaluate(stage, *(load(stage, z) for z in FIELD), rules)
        if refs is not None:
            write(stage+"_null.csv", refs)
        write(stage+"_scores.csv", table)
        print(stage, table[["line", "score", "gain", "selected", "margin", "contrast", "other_contrast",
                            "covered", "tail", "passed"]].round(5).to_string(index=False), flush=True)


if __name__ == "__main__":
    {"train":train, "validate":validate}[sys.argv[1]]()
