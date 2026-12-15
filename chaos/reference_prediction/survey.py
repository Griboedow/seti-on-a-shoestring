"""One-minute intensity sensitivity and a separate search for recurring low slots."""
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from predict import (HERE, SCR, pin, save, rows, choose, residual, summary, LINEAR, LOCAL)
from archive import STARS, LAB, ORDER, FROZEN

STEP = 58.84876
PERIODS = (1200, 1800, 2400)
CLOCKS = [(p, p*j/round(2*p/STEP)) for p in PERIODS for j in range(round(2*p/STEP))]
CHANNELS = ("sap", "pdc")
CONTROL = ["forecast_lock.json", "A_quality.npz"]


def check(stage):
    pin("lab_lock.json", LAB)
    pin("metadata.json", ORDER)
    if stage != "A":
        pin("forecast_lock.json", FROZEN)
        pin("pilot_lock.json", CONTROL)


def quality(stage):
    files = pd.read_csv(HERE/(stage+"_files.csv"))
    out = {}
    for r in files.itertuples():
        with fits.open(SCR/r.product, memmap=False) as f:
            a = f[1].data[:8192]
            flags = np.zeros(8192, bool)
            for column in ("SAP_BKG", "MOM_CENTR1", "MOM_CENTR2"):
                y = np.array(a[column], float)
                changes = np.diff(y, prepend=np.nan)
                dev = abs(changes-np.nanmedian(changes))
                flags |= (dev > 5*1.4826*np.nanmedian(dev)) | ~np.isfinite(dev)
        out[str(r.kic)] = flags
    return out


def series(stage):
    check(stage)
    with np.load(HERE/(stage+".npz"), allow_pickle=False) as f:
        return {k: np.array(f[k], float) for k in f.files}


def pilots(z, h):
    idx, x, y = rows(z, h)
    # Express both history and target relative to the final clean pilot.
    return idx, x-x[:, -1:], y-x[:, -1]


def cent(x):
    a = x-np.median(x)
    return a/max(1.4826*np.median(abs(a)), 1.e-9)


def compute(kic, block, a, visit, stage, quality_flag, frozen=None):
    records, z, offsets = [], [], []
    for channel in CHANNELS:
        key = f"{kic}_{channel}"
        for h in (1, 2):
            train = pilots(np.log(a[key][:4096]), h)
            part = pilots(np.log(visit[key][block]), h)
            if frozen is None:
                models = [choose(train, part, family) for family in (LINEAR, LOCAL)]
            else:
                m = frozen[(frozen.kic == kic) & (frozen.channel == channel) & (frozen.horizon == h)]
                models = m[["model", "bias", "calibration"]].to_dict("records")
            assert len(models) == 2
            which = int(np.argmin([r["calibration"] for r in models]))
            for j, spec in enumerate(models):
                err = residual(train, part, spec)
                records.append(dict(kic=kic, channel=channel, horizon=h, family=("linear", "local")[j],
                                    chosen=(j == which), **spec, **summary(err)))
                if h == 2 and j == which:
                    z.append(cent(err))
                    offsets.append(part[0])
    assert np.array_equal(*offsets)
    index = offsets[0]
    time = visit[f"{kic}_time"][block][index]*86400
    events = np.maximum(*z) < -3
    return records, (time, events, quality_flag[block][index], index)


def gate(data, period, offset):
    t, events, bad, _ = data
    distance = abs((t-offset+period/2) % period-period/2)
    on, off = distance <= STEP/2, distance >= (period-STEP)/2
    n, m = int(on.sum()), int(off.sum())
    if min(n, m) < 16:
        return None
    hit = float(events[on].mean())
    blank = float(events[off].mean())
    flag = float(bad[on].mean()-bad[off].mean())
    diff = hit-blank
    return dict(period=period, offset=offset, n=n, control_n=m, on=hit, off=blank,
                excess=diff, artifact=flag, passed=bool(.20 <= hit <= .75 and diff >= .15 and flag < .10))


def select(data):
    all_gates = (gate(data, p, a) for p, a in CLOCKS)
    return max((g for g in all_gates if g is not None), key=lambda g: g["excess"])


def measure(stage):
    a = series("A")
    visit = a if stage == "A" else series(stage)
    frozen = None if stage == "A" else pd.read_csv(HERE/"receivers.csv")
    rules = None if stage == "A" else pd.read_csv(HERE/"forecast.csv").set_index("kic")
    block = slice(4096, None) if stage == "A" else slice(None)
    receivers, candidates, observations = [], [], {}
    with np.load(HERE/(stage+"_quality.npz")) as q:
        for kic in sorted(STARS):
            values, data = compute(kic, block, a, visit, stage, q[str(kic)], frozen)
            receivers.extend(values)
            g = select(data) if rules is None else gate(data, rules.loc[kic, "period"], rules.loc[kic, "offset"])
            assert g is not None
            candidates.append(dict(kic=kic, **g))
            observations[kic] = data
    return pd.DataFrame(receivers), pd.DataFrame(candidates), observations


def matched(data, clock, rng):
    # Independent random phase by 256-cadence block preserves masks and events.
    t, events, _, index = data
    p, phase = clock
    result = []
    for _ in range(10):
        shift = rng.uniform(0, p, (20, 32))
        distance = abs((t[None, :]+shift[:, index//256]-phase+p/2) % p-p/2)
        hit, blank = distance <= STEP/2, distance >= (p-STEP)/2
        diff = (hit & events).sum(axis=1)/hit.sum(axis=1)-(blank & events).sum(axis=1)/blank.sum(axis=1)
        result.extend(diff)
    return np.array(result[:199])


def reference(measured):
    rng = np.random.default_rng(9458362)
    rules = pd.read_csv(HERE/"forecast.csv").set_index("kic")
    edges, actual = [], []
    for k in sorted(STARS):
        clock = rules.loc[k, ["period", "offset"]].to_numpy(float)
        nulls, observed = [], []
        for stage in "BC":
            data = measured[stage][k]
            nulls.append(matched(data, clock, rng))
            observed.append(gate(data, *clock))
        edges.append(np.minimum(*nulls))
        ok = bool(rules.loc[k, "passed"] and all(g["passed"] for g in observed))
        actual.append(dict(kic=k, weaker=min(g["excess"] for g in observed), all_gates=ok))
    family = np.max(edges, axis=0)
    for row in actual:
        row["p_family"] = (1+int((family >= row["weaker"]).sum()))/200
        row["passed"] = row["all_gates"] and row["p_family"] <= .01
    return pd.DataFrame(actual), pd.DataFrame({**dict(zip(map(str, sorted(STARS)), edges)), "max": family})


if __name__ == "__main__":
    all_data = {}
    for stage in sys.argv[1:]:
        assert stage in ("A", "B", "C")
        check(stage)
        flags = quality(stage)
        f = HERE/(stage+"_quality.npz")
        if not f.exists():
            np.savez_compressed(f, **flags)
        with np.load(f) as old:
            for name in flags:
                np.testing.assert_array_equal(old[name], flags[name])
        models, choices, data = measure(stage)
        all_data[stage] = data
        save("receivers" if stage == "A" else stage+"_receivers", models)
        save("forecast" if stage == "A" else stage+"_test", choices)
        print(stage, choices.round(5).to_string(index=False), flush=True)
        if stage == "A":
            pin("forecast_lock.json", FROZEN, True)
            pin("pilot_lock.json", CONTROL, True)
    if "B" in all_data and "C" in all_data:
        result, nulls = reference(all_data)
        save("results", result)
        save("phase_null", nulls)
        print(result.round(5).to_string(index=False))
