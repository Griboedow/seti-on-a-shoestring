"""Reproduce the scores and independently check the timing and omission identities."""
import csv
import hashlib
import json
import sys
from collections import Counter

import numpy as np

from receiver import BLOCK, PERIODS, acquire, read, residual
from signals import DELTA, HERE, N, SIGMA, pump, records, table
from study import lock, run, stream


def stored(name):
    with (HERE / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def manifest():
    for name, digest in json.loads((HERE / "results.json").read_text()).items():
        payload = (HERE / name).read_bytes()
        if name.endswith(".csv"):
            payload = payload.replace(b"\r\n", b"\n")
        assert hashlib.sha256(payload).hexdigest() == digest


def analytic():
    assert sum(2*p-1 for p in PERIODS) == 135
    for p in (4, 6, 8):
        x = table(p)
        periodic_command = np.zeros(2*p)
        periodic_command[1], periodic_command[p+1] = DELTA, -DELTA
        np.testing.assert_allclose(np.roll(x, -1), -2*(x+periodic_command), atol=1e-14)
        for trial in range(p):
            batch = records(p, trial, noisy=False)
            y, bits = batch["message"]
            command = np.zeros(N)
            command[1::p] = DELTA*bits[:len(command[1::p])]
            expected = -2*command[:-3]+4*command[1:-2]-2*command[2:-1]
            np.testing.assert_allclose(np.exp(1j*residual(y, 3)), np.exp(1j*expected),
                                       atol=3e-11, rtol=0)
            # The fixed table has identical absolute residuals on the native clock.
            periodic = residual(batch["periodic"][0], 3)
            np.testing.assert_allclose(np.cos(periodic), np.cos(expected), atol=3e-11)
            for mode in ("full", "compacted", "indexed"):
                signal, native, blank, truth = stream(y, p, trial, mode)
                seen = signal[:BLOCK]
                found, _ = acquire(seen, None if blank is None else blank[:BLOCK])
                assert found == truth
                _, okay, ix, decisions = read(seen, found, 0)
                assert okay
                np.testing.assert_array_equal(decisions, bits[native[ix]//p])
                if mode == "full":
                    _, _, ix, wrong = read(signal[1:BLOCK+1], found, 0)
                    np.testing.assert_array_equal(wrong, -bits[native[ix]//p])
    assert [(a, b) for a in range(1, 16) for b in range(a+1, 17)
            if 2-3*(-2)**a+(-2)**b == 0] == [(1, 3)]


def aliases():
    # After scoring, distinguish multiples in the delivered lists from physical P multiples.
    for mode in ("full", "compacted"):
        for p in (4, 6):
            choices = Counter()
            for trial in range(64):
                y, _ = records(p, trial)["message"]
                signal, _, _, truth = stream(y, p, trial, mode)
                _, raw = acquire(signal[:BLOCK])
                assert raw.compact == truth.compact and raw.stride > truth.stride
                assert raw.stride % truth.stride == 0
                assert raw.offset % truth.stride == truth.offset
                choices[raw.stride] += 1
            print(f"Mean only, {mode}, P={p}, selected delivered spacings {dict(choices)}")


def check_results():
    clocks = {(r["source"], r["mode"], int(r["p"]), int(r["loss"])): r
              for r in stored("clocks.csv")}
    assert len(clocks) == 60
    for (source, mode, _, loss), r in clocks.items():
        if source in ("message", "pump"):
            assert int(r["tracked_exact"]) >= 48
            if loss and mode != "indexed":
                assert r["frozen_exact"] == "0"
            else:
                assert int(r["frozen_exact"]) >= 48
        elif source == "periodic" and mode == "full":
            assert int(r["frozen_detected"]) >= 48
        elif source != "periodic" and mode != "indexed":
            assert int(r["frozen_detected"]) <= 2
    for r in stored("signs.csv"):
        raw = int(r["oracle_correct"])/int(r["oracle_count"])
        if r["loss"] == "1" and r["mode"] != "indexed":
            assert int(r["frozen_correct"]) == 0
            if r["mode"] == "full":
                assert raw < .20
            else:
                assert .45 <= raw <= .55
        else:
            assert raw > .95
    with np.load(HERE / "pump.npz", allow_pickle=False) as archive:
        z = archive["states"]
        assert z.shape == (N, 4) and np.isfinite(z).all()
        assert np.all(np.hypot(z[:, 0], z[:, 1]) >= .1)
        rng = np.random.default_rng(21363)
        np.testing.assert_array_equal(archive["signs"], 2*rng.integers(2, size=N//4)-1)
    assert np.isfinite(pump(0)[0]).all()
    print("Predicted phase-score attenuation:", np.exp(-448*SIGMA**2))


if __name__ == "__main__":
    lock()
    manifest()
    analytic()
    aliases()
    check_results()
    run()
    if "--cpu" in sys.argv:
        from pump import check_cpu
        check_cpu()
