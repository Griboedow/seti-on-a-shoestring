"""Fit at most one forecast per previously detected line and test it unchanged."""
from data import (HERE, OBS, PLAN, FROZEN, FIT, TEST, TARGETS, names, pin, acquire, save,
                  np, pd, json, sys)
from receiver import measure, randomized, scan


def read(stage):
    with np.load(HERE/(stage+".npz")) as f:
        return {name: f[name] for name in names(stage)}


def analyze(data, rules=None):
    rows, selected = [], {}
    for key, x in data.items():
        fixed = None if rules is None else rules[key]
        main = measure(x[0], fixed)
        cfg = [main[k] for k in ("delay", "width", "pol")]
        selected[key] = cfg
        lo, hi = [measure(z, cfg) for z in x[1:]]
        power = np.mean(abs(x)**2, axis=(1, 2, 3), dtype=float)
        ratio = float(power[0]/power[1:].mean())
        difference = main["R"]-max(lo["R"], hi["R"])
        rows.append(dict(name=key, **main, lower=lo["R"], upper=hi["R"], edge=difference,
                         contrast=ratio, local_pass=bool(main["shape"] and ratio >= 1.30 and
                                                         difference >= .10)))
    return pd.DataFrame(rows), selected


def train():
    acquire(FIT)
    df, rules = analyze(read(FIT))
    save("fit_scores.csv", df)
    f = HERE/"forecast.json"
    if not f.exists():
        f.write_bytes((json.dumps(rules, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == rules
    pin("lock.json", FROZEN, True)
    print(df.round(4).to_string(index=False), flush=True)


def null(data, rules, stage):
    rng = np.random.default_rng(41149+TEST.index(stage))
    results = {}
    for key in TARGETS:
        results[key] = np.concatenate([
            scan(randomized(data[key][0], min(16, 199-j), rng), rules[key])[1]
            for j in range(0, 199, 16)])
    tab = pd.DataFrame(results)
    tab["maximum"] = tab.max(axis=1)
    return tab


def check(stage, rules):
    acquire(stage)
    data = read(stage)
    df, known = analyze(data, rules)
    assert known == {k: rules[k] for k in data}
    if stage in TEST:
        trials = null(data, rules, stage)
        df["exceed"] = [(trials.maximum >= s).sum() for s in df.R]
        df["tail"] = (1+df.exceed)/200
        save(stage+"_null.csv", trials)
    save(stage+"_scores.csv", df)
    print(df.round(4).to_string(index=False), flush=True)


def combine(scores):
    by_stage = {k: v.set_index("name") for k, v in scores.items()}
    rows = []
    for key in TARGETS:
        a, b, c = [by_stage[k].loc[key] for k in [FIT, *TEST]]
        off = key in by_stage["off"].index
        off_score = float(by_stage["off"].loc[key].R) if off else -1.
        coverage = min(a.contrast, b.contrast, c.contrast) >= 1.30
        passed = bool(a.local_pass and b.local_pass and c.local_pass and
                      b.exceed <= 1 and c.exceed <= 1 and (not off or c.R-off_score >= .10))
        rows.append(dict(name=key, covered=bool(coverage), fit=a.R, near=b.R, far=c.R,
                         has_offset=off, offset_R=off_score, near_tail=b["tail"],
                         far_tail=c["tail"], passed=passed))
    return pd.DataFrame(rows)


def validate():
    pin("plan.json", PLAN)
    pin("lock.json", FROZEN)
    rules = json.loads((HERE/"forecast.json").read_text())
    for stage in (*TEST, "off"):
        check(stage, rules)
    results = combine({s: pd.read_csv(HERE/(s+"_scores.csv")) for s in OBS})
    save("results.csv", results)
    print(results.round(3).to_string(index=False))


if __name__ == "__main__":
    {"train": train, "validate": validate}[sys.argv[1]]()
