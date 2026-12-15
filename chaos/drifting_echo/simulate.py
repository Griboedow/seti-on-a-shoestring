"""Receiver development on new simulated moving echoes using earlier OH spectra."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from detector import DT, D, K, W, analyze, rotate, likelihood, split, configuration
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"signed_echo"))
from challenge import model, TARGETS

LEVELS = [.10, .20, .40, .80]


def scene(name, i, stage="fit"):
    m = model(name, stage, i+1200)
    rng = np.random.default_rng([81025, i, list(TARGETS).index(name)])
    hz = rng.uniform(.30, 9.85)*rng.choice([-1, 1])
    if stage != "fit":
        rng = np.random.default_rng([81025, i, list(TARGETS).index(name),
                                     {"near":1, "far":2}[stage]])
    s = np.stack([u[..., m["mid"]].reshape(2, -1) for u in m["signals"]])
    n = m["n"][..., m["mid"]].reshape(2, -1)
    t = np.arange(n.shape[1])
    offset = int(rng.integers(8))*m["width"]//8
    block = (t-offset)//m["width"]+1
    bits = rng.choice([-1, 1], size=int(block.max())+1)[block]
    timer = np.array([1, 1, -1, 1, -1, -1, 1, -1])[block % 8]
    sine = np.sqrt(2)*np.cos(np.pi*(t-offset)/m["width"]+np.angle(m["phase"]))
    phase = m["phase"]*np.exp(2j*np.pi*hz*t*DT)
    return dict(s=s, n=n, t=t, phase=phase, bits=bits, delay=m["delay"], width=m["width"],
                hz=hz, timer=timer, sine=sine, offset=offset)


def observe(m, amp, mode):
    signal = m["s"][int(mode != "chaos")]
    b = m[mode] if mode in ("timer", "sine") else 1 if mode == "steady" else m["bits"]
    path = np.roll(signal, m["delay"], axis=1)
    # First 32 lag products are discarded. No circular duplication at the leading edge.
    path[:, :m["delay"]] = 0
    return signal+m["n"]+amp*m["phase"]*b*path


def error(u, r, bits):
    y = split(u.real, r["width"], r["origin"]).sum(axis=1)
    t = D[-1]+r["origin"]+np.arange(len(y))*r["width"]+r["width"]//2
    mismatch = int(np.sum((y >= 0) != (bits[t] > 0)))
    return min(mismatch, len(y)-mismatch)/len(y)


def develop(start=0, stop=12):
    rows = []
    for name in TARGETS:
        for index in range(start, stop):
            s = scene(name, index)
            for a in LEVELS:
                x = observe(s, a, "chaos")
                r = analyze(x)
                corrected = rotate(x, r)
                old = rotate(x, r, False)
                old_r = likelihood(old)
                track = r["delay"] == s["delay"] and abs(r["hz"]-s["hz"]) < .1
                rows.append(dict(name=name, trial=index, amp=a, lag=s["delay"], w=s["width"],
                                 freq=s["hz"], track=track, correct=track and r["width"]==s["width"],
                                 no_tracking=track and old_r["width"]==s["width"],
                                 score=r["score"], gain=r["gain"], selected=r["width"],
                                 error=error(corrected, r, s["bits"]) if track and r["width"]==s["width"] else -1.))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = develop()
    df.to_csv(HERE/"development.csv", index=False, lineterminator="\n")
    print(df.groupby("amp")[["track","correct","no_tracking","score","gain"]].mean())
    print(df.query("amp == .4").groupby(["w","selected"]).size())
