"""Search one interval grid per star on A. Reuse its spacing and origin unchanged."""
from dataclasses import dataclass
import sys
import numpy as np
import pandas as pd
from sources import HERE, STARS, PLAN, pin, table
from fetch import FROZEN

SC = 58.84876
TAU = 2*np.pi
SPACINGS = 8*2**(np.arange(577)/96)
ALIASES = SC*np.array([p/q for p in range(1, 10) for q in range(1, 5)])
SPACINGS = SPACINGS[np.min(abs(SPACINGS[:, None]/ALIASES-1), axis=1) > .006]
CHANNELS = ["even", "odd", "pdc", "slow", "sharp"]


@dataclass
class Panel:
    timing: np.ndarray
    calendar: np.ndarray
    phase: np.ndarray
    amp: np.ndarray
    starts: list
    pairs: np.ndarray

    def intervals(self):
        return self.timing[self.pairs]-self.timing[self.pairs-1]


def panel(frame, kic):
    q = frame[frame.kic == kic]
    cycle = q.cycle.to_numpy()
    files = q["product"].to_numpy()
    edges = np.flatnonzero(np.r_[True, (np.diff(cycle) != 1) | (files[1:] != files[:-1]), True])
    starts = [(int(a), int(b)) for a, b in zip(edges, edges[1:]) if b-a >= 7]
    pairs = np.concatenate([np.arange(a+1, b) for a, b in starts])
    phase = (q.start_cad-q.first_phase*STARS[kic][1]*86400/SC).to_numpy() % 1
    return Panel(q[CHANNELS].to_numpy(), cycle, phase, q.amp.to_numpy(), starts, pairs)


def grid_features(t, d):
    z = np.exp(1j*np.pi*t/d)
    return (z*z).mean(axis=-1), abs(z.mean(axis=-1))


def fit(data):
    x = data.intervals()[:, :2].mean(axis=1)
    m, half = grid_features(x, SPACINGS[:, None])
    # After the balanced-parity cut rank solely by the main circular moment.
    valid = half <= .30
    value = np.where(valid, abs(m), -np.inf) if valid.any() else -half
    i = int(value.argmax())
    return float(SPACINGS[i]), float(np.angle(m[i]))


def codes(z, d, theta):
    return np.rint(z/d-theta/TAU).astype(int)


def score(data, d, theta):
    u = data.intervals()
    x = u[:, :2].mean(axis=1)
    z = np.column_stack((x, u))
    projected = np.cos(TAU*z/d-theta).mean(axis=0)
    _, half = grid_features(x, d)
    labels = codes(z, d, theta)
    bits = labels % 2
    parity = bits[:, 0]
    agree = (bits[:, 1] == bits[:, 2]).mean()
    cell = np.unique(labels[:, 0], return_counts=True)[1]/len(x)
    tail = 1-np.sort(cell)[-2:].sum()
    centered = 2*(parity-parity.mean())
    idx = data.pairs
    cycles = data.calendar[idx]
    pulses = np.bincount(cycles-cycles.min(), centered)
    assert len(pulses) <= 4096
    clock = abs(np.fft.rfft(pulses, n=4096)[1:]).max()/len(idx)
    alias = max(abs((centered*np.exp(1j*TAU*j*data.phase[idx])).mean()) for j in (1, 2, 3))
    shape = np.diff(data.amp)[idx-1]
    amp = abs(centered@(shape-shape.mean()))/max(len(idx)*shape.std(), 1.e-14)
    ok = (len(idx) >= 60 and projected[0] >= .28 and min(projected[1:3]) >= .15
          and projected[3] >= .24 and projected[4] >= .08 and half <= .30 and tail >= .08
          and .30 <= parity.mean() <= .70 and agree >= .70 and clock <= .45
          and alias <= .35 and amp <= .40)
    return dict(n=len(x), runs=len(data.starts), mad_s=np.median(abs(x-np.median(x))),
                half_noise_s=np.std((u[:, 0]-u[:, 1])/2), projected=projected[0],
                **dict(zip(CHANNELS, projected[1:])), half=half, ones=parity.mean(), outside_two=tail,
                agree=agree, clock=clock, cadence=alias, shape=amp, passed=bool(ok))


def train():
    pin("design.json", PLAN)
    frame = pd.read_csv(HERE/"A_cycles.csv")
    rows = []
    for kic in sorted(STARS):
        data = panel(frame, kic)
        d, theta = fit(data)
        rows.append(dict(kic=kic, spacing_s=d, angle=theta, **score(data, d, theta)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    print(len(SPACINGS), "spacings")
    model = train()
    print(model.round(4).to_string(index=False))
    if "--freeze" in sys.argv:
        table(model, "forecast")
        pin("lock.json", FROZEN, True)
