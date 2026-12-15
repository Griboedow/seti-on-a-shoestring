"""Joint transport, packet interval and phase acquisition. Only the audit uses true times."""
import csv
import hashlib
import json
import sys
from collections import defaultdict

import numpy as np

from receiver import BLOCK, LENGTH, Clock, acquire, read, track
from signals import HERE, N, records, pump


def lock(create=False):
    names = ["protocol.md", "signals.py", "receiver.py", "study.py", "pump.py",
             "../pump_window/physics.py", "../pump_window/adaptive.py",
             "../pump_window/dynamics.cl", "../pump_window/choice.json"]
    hashes = {k: hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
              for k in names}
    path = HERE / "plan.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(hashes, sort_keys=True, indent=2)+"\n").encode())
    assert json.loads(path.read_text()) == hashes


def stream(y, p, trial, mode):
    native = np.arange(N)
    compact = mode == "compacted"
    if compact:
        native = native[native % p != 2]
    stride = p - int(compact)
    lead = trial % stride
    t = native[lead:lead+LENGTH+1]
    assert len(t) == LENGTH+1
    signal = np.angle(np.exp(1j*y[t]))
    blank = None
    if mode == "indexed":
        blank = t % p == 2
        signal[blank] = np.nan
    return signal, t, blank, Clock(p, compact, (-lead) % stride)


def evaluate(counters, payload, name, mode, p, trial):
    y, signs = payload
    sig, times, blank, truth = stream(y, p, trial, mode)
    first = sig[:BLOCK]
    winner, raw = acquire(first, None if blank is None else blank[:BLOCK])
    found = read(first, winner, 0)[1]
    end = 2*BLOCK
    for loss in (False, True) if signs is not None else (False,):
        labels = (name, mode, p, int(loss))
        c = counters[labels]
        c["trials"] += 1
        c["mode_correct"] += int(winner.compact == truth.compact)
        c["prefix_correct"] += int(winner == truth)
        c["mean_correct"] += int(raw == truth)
        for used, tag in [(winner, "z"), (raw, "mean")]:
            c[tag+"_multiple"] += int(used.compact == truth.compact and
                                     used.p > p and used.p % p == 0)
        if loss and blank is None:
            a, t = np.delete(sig, BLOCK), np.delete(times, BLOCK)
            target = truth.earlier()
        else:
            a, t = sig[:LENGTH].copy(), times[:LENGTH]
            target = truth
            if loss:
                a[BLOCK+np.flatnonzero(~blank[BLOCK:])[0]] = np.nan
        guard = a[BLOCK:end]
        last = a[end:]
        adjusted = winner if blank is not None else track(guard, winner)
        for tag, clock in [("frozen", winner), ("tracked", adjusted)]:
            _, passed, at, decisions = read(last, clock, end)
            detection = found and passed
            exact = detection and winner == truth and clock == target
            c[tag+"_detected"] += int(detection)
            c[tag+"_exact"] += int(exact)
            if signs is not None:
                c[tag+"_correct"] += 0
                if exact:
                    assert np.all(t[at] % p == 0)
                    assert np.all(t[at+1] == t[at]+1)
                    assert np.all(t[at+clock.end] == t[at]+3)
                    c[tag+"_correct"] += int((decisions == signs[t[at]//p]).sum())
        if signs is not None:
            c["native_ticks"] += int(t[-1]-t[0]+1)
            eligible = np.arange(end, LENGTH-target.end)
            c["scheduled"] += int((t[eligible] % p == 0).sum())
            # Use the old *correct* origin after a slip, even when acquisition failed.
            _, _, at, decisions = read(last, truth, end)
            c["oracle_count"] += len(at)
            c["oracle_correct"] += int((decisions == signs[t[at]//p]).sum())


def simulate(physical):
    counts = defaultdict(lambda: defaultdict(int))
    for p in (4, 6, 8):
        for trial in range(64):
            batch = records(p, trial)
            if physical and p == 4:
                batch["pump"] = pump(trial)
            for name, payload in batch.items():
                for mode in ("full", "compacted", "indexed"):
                    evaluate(counts, payload, name, mode, p, trial)
    clocks, bits = [], []
    for (name, mode, p, loss), c in sorted(counts.items()):
        meta = dict(source=name, mode=mode, p=p, loss=loss)
        if "scheduled" in c:
            b = {k: c.pop(k) for k in ["scheduled", "native_ticks", "oracle_count",
                 "oracle_correct", "frozen_correct", "tracked_correct"]}
            bits.append({**meta, **b})
        clocks.append({**meta, **c})
    return clocks, bits


def save(name, rows, create, physical):
    path = HERE / (name+".csv")
    if create and physical and not path.exists():
        with path.open("x", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as src:
        saved = list(csv.DictReader(src))
    if not physical:
        saved = [r for r in saved if r["source"] != "pump"]
    assert [{k: str(v) for k, v in r.items()} for r in rows] == saved


def run(create=False, physical=True):
    lock()
    for name, rows in zip(("clocks", "signs"), simulate(physical)):
        save(name, rows, create, physical)
    print("Clock and symbol summaries reproduced.")


if __name__ == "__main__":
    if "--lock" in sys.argv:
        lock(True)
    else:
        run("--create" in sys.argv, "--ideal" not in sys.argv)
