"""Hold a fixed reference, pay for one pilot, or pay for periodic pilots."""
import csv
import json
import numpy as np
from archive import HERE, TIMES, FILES, pin, read, spec, power, frequency, mix
from decide import partial, full, decide, frames, READERS
from study import LAST, table

TIMES["check"] = (85200, 256)
PLAN = ["late_lock.json", "retune.md", "retune.py"]
FINISH = ["retune_plan.json", "check_ranges.json", "check.npz", "retune.csv"]
MODES = ("fixed", "match_once", "once", "match_refresh", "refresh")


def reduce(x, fixed):
    p = power(x[:, ::16])
    f = frequency(p)
    use = np.arange(x.shape[1]) % 16 != 0
    return dict(pilots=p, fixed=mix(x, fixed[:, None], 10), once=mix(x[:, 1:], f[:, :1], 10),
                refresh=mix(x[:, use], np.repeat(f, 16, axis=1)[:, use], 10))


def load_check(online=False, raw=False):
    pin("late_lock.json", LAST)
    pin("retune_plan.json", PLAN, online)
    path = HERE/"check.npz"
    fixed = np.array(json.loads((HERE/"tuning.json").read_text())["frequency_hz"])
    if online or raw:
        x = read("check", online)
        out = reduce(x, fixed)
        if online and not path.exists():
            np.savez_compressed(path, **out)
    with np.load(path) as a:
        data = dict(a)
    for k, shape in dict(pilots=(2, 16, 1000), fixed=(2, 256, 100),
                         once=(2, 255, 100), refresh=(2, 240, 100)).items():
        assert data[k].shape == shape and np.isfinite(data[k]).all()
        if online or raw:
            np.testing.assert_allclose(data[k], out[k], atol=1e-5, rtol=2e-6)
    ledger = json.loads((HERE/"check_ranges.json").read_text())
    for line, station in zip(ledger, FILES, strict=True):
        assert all(line[key] == v for key, v in spec("check", station).items())
    return data


def evaluate(data):
    versions = {"fixed":data["fixed"], "once":data["once"], "refresh":data["refresh"],
                "match_once":data["fixed"][:, 1:],
                "match_refresh":data["fixed"][:, np.arange(256) % 16 != 0]}
    rows = []
    for width in (10, 250):
        for mode in MODES:
            y = frames(versions[mode], width, 10)
            r, good, levels = partial(y)
            rf, gf = full(y)
            for denom in (32, 64, 128):
                for name in ("negative", "passive", "four_reads"):
                    values, live = (rf, gf) if name == "four_reads" else (r, good)
                    success = decide(values, live, *READERS[name], np.pi/denom)
                    both = success.all(axis=1)
                    agree = (success[:, 0] == success[:, 1]) & live.all(axis=0)
                    rows.append(dict(mode=mode, slot_ms=width, divisor=denom, reader=name,
                                     power14=levels[0], power25=levels[1], available=y.shape[1],
                                     scheduled=256000//(4*width), trials=int(both.size),
                                     correct14=int(success[:, 0].sum()), correct25=int(success[:, 1].sum()),
                                     agree=int(agree.sum()), joint=int(both.sum()),
                                     accuracy=float(both.mean()), joint_per_scheduled_s=float(both.sum()/512)))
    return rows


if __name__ == "__main__":
    data = load_check(online=True)
    stats = evaluate(data)
    table("retune.csv", stats)
    pin("retune_lock.json", FINISH, True)
    print(frequency(data["pilots"]))
    for s in stats:
        if s["reader"] == "negative" and s["divisor"] == 64:
            print(s)
