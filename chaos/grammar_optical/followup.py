"""Additional diagnostics, separate from the held-out results."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from spectrum import measure
from beta import TIC, FREQ, project
from model import HERE, Exposure, apply
from records import panel, bank, csv, manifests, read_visit, lock
from weak import learn_weak, test_weak
from periods import remove_period
sys.path.insert(0, str(HERE.parent/"grammar_transits"))
from diagnose import btjd, kept, CASES, CAT

WASP = 100100827
ALL = np.r_[FREQ, [
    45.26957, 51.49625, 47.27019, 53.85463, 49.7125, 50.83102, 43.82885,
    65.13492, 44.6834, 49.55926, 42.03524, 41.65028, 48.1378, 45.90034,
    50.2686, 75.6781, 58.3472, 54.2283, 45.4369, 54.4625, 53.5523,
    42.1729, 58.2512, 42.396, 52.9223, 53.68985, 57.0484, 50.6455,
    37.4786, 69.3752, 41.3189, 61.4461, 22.8145, 64.6154, 71.0441,
    52.3034, 47.4101, 76.3167, 45.3553, 53.4991, 69.5526, 56.1099,
]]
FILES = ["followup.py", "followup_plan.md", "spectrum_lock.json", "spectrum.csv",
         "../grammar_transits/diagnose.py", "../../facets/mask.csv", "periods.py"]


def transit():
    d = pd.concat([manifests(s) for s in "AB"])
    rows = d.loc[d.TICID.eq(WASP)].sort_values("sector").to_dict("records")
    assert [r["sector"] for r in rows] == [2, 3, 29, 30, 69, 96]
    f, stats = learn_weak(read_visit(rows[0]))
    assert (f["k"], f["d"], f["mode"]) == (3, 3, 1)
    planets = list(pd.read_csv(CAT).query("tic == @WASP").itertuples())
    assert len(planets) == 1
    results = []
    for r in rows:
        v = read_visit(r)
        t = btjd(r, v)
        for label, offsets in list(CASES.items())[:11]:
            m = kept(t, planets, offsets)
            sub = Exposure(v.cad[m], v.t[m], v.values[:, m], v.crowd)
            result = test_weak(sub, f, [899, r["sector"]])
            c = measure(sub, f) if result["status"] == "usable" else np.nan
            results.append(dict(sector=r["sector"], mask=label, concentration=c,
                                retained=result["clear"] and c <= .45, **result))
    csv("wasp.csv", results)
    x = pd.DataFrame(results)
    print(x.pivot(index="sector", columns="mask", values="margin").round(3).to_string())


def pulsations():
    assert len(ALL) == 54
    f = bank("nearby")[str(TIC)]["memory"]
    results = []
    for stage in "ABC":
        r = next(r for r in panel("nearby", stage) if r["TICID"] == TIC)
        v = read_visit(r)
        slow, info = remove_period(v)
        series = {"observed": v, "slow": slow}
        for frequencies in (FREQ, ALL):
            _, y, _ = project((v.t-.5)/720, v.values[:2], frequencies)
            data = v.values.copy()
            data[:2] = y
            series[str(len(frequencies))] = Exposure(v.cad, v.t, data, v.crowd)
        for label, test in series.items():
            r2 = 1-test.values[0].var()/v.values[0].var()
            results.append(dict(stage=stage, sector=r["sector"], removed=label,
                                freq_day=info["freq_day"] if label == "slow" else np.nan,
                                r2=r2, concentration=measure(test, f), margin=apply(test, f)[0]["margin"]))
    csv("additional_modes.csv", results)
    print(pd.DataFrame(results).round(4).to_string(index=False))


if __name__ == "__main__":
    lock(HERE/"followup_lock.json", FILES)
    pulsations()
    transit()
