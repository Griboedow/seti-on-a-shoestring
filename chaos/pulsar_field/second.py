"""Independent phase trial after measuring a timing error in the first gate."""
from field import (HERE, COARSE, FREQ, IDX, FILES, T, load, select, predict,
                   fetch, lock, np, pd, json, P)
import sys

NEW = {"D": 176, "E": 420, "F": 610}
IDX.update(NEW)
FROZEN = ["second.md", "confirmation.md", "confirm.py", "gate_check.csv", "check_ranges.csv",
          "A_lock.json", "second.py", "D_ranges.csv", "second_forecast.json"]
BANDS = {"low": FREQ[COARSE] < 438, "high": FREQ[COARSE] > 438, "all": COARSE >= 0}


def longitude():
    stats = pd.read_csv(HERE/"gate_check.csv")
    delay = stats.loc[stats.band == "aligned", "displacement_ms"].mean()
    return json.loads((HERE/"pilot.json").read_text())["longitude"]+delay/(1000*P)


def records(x, rule):
    use = ~np.isin(COARSE, rule["excluded"])
    p = (abs(x)**2).reshape(2, 32, -1, T).mean(axis=3, dtype=float)
    p /= np.maximum(p[1].mean(axis=0), 1e-20)
    spin = {}
    for key, keep in BANDS.items():
        a = (p[0]-p[1])[:, use & keep]
        spin[key+"_raw"] = a.mean(axis=1)
        spin[key+"_robust"] = np.median(a, axis=1)
    rows, bins = [], {}
    for key in ("primary", "strongest"):
        item = rule[key]
        u = x[:, :, item["bin"]].astype(complex)
        for g, gate in enumerate(("on", "off")):
            bins[key+"_"+gate+"_i"] = u[g].real
            bins[key+"_"+gate+"_q"] = u[g].imag
        res = predict(u, item["angle"])
        rows.append(dict(track=key, **res))
    return dict(spin=pd.DataFrame(spin), phase=pd.DataFrame(rows), coeff=pd.DataFrame(bins))


def run(stage):
    lock("pilot", FILES)
    if stage != "D":
        lock("D", FROZEN)
    fetch(stage, longitude())
    x = load(stage, longitude())
    f = HERE/"second_forecast.json"
    if stage == "D":
        result = select(x)
        if not f.exists():
            f.write_bytes((json.dumps(result, indent=2)+"\n").encode())
        old = json.loads(f.read_text())
        for key in ["primary", "strongest"]:
            assert old[key]["bin"] == result[key]["bin"]
            assert np.isclose(old[key]["angle"], result[key]["angle"], atol=1e-5)
        assert old["excluded"] == result["excluded"]
        lock("D", FROZEN, True)
    rule = json.loads(f.read_text())
    for name, df in records(x, rule).items():
        df.to_csv(HERE/(stage+"_"+name+".csv"), index=False, lineterminator="\n")
        if name == "spin":
            print(stage, df.mean().round(6).to_dict(), flush=True)
        if name == "phase":
            print(stage, df.round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    for st in sys.argv[1:]:
        assert st in NEW
        run(st)
