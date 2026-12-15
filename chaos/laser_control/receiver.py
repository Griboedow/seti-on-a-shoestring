"""Frozen small-signal receiver for the driven plugboard data."""
from dataclasses import dataclass
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtr
from archive import ROOT, PILOT, pin

FREQ = (5, 10, 15)
LOOP = 6100
STEPS = np.r_[np.arange(41), 60]
SIGMA, UPSTREAM = .020, .010
NNULL = 999
FROZEN = ["pilot.json", "protocol.md", "receiver.py", "alignment.csv", "training.csv"]


def table(name, rows, check=False):
    df = pd.DataFrame(rows)
    file = ROOT/(name+".csv")
    if not check and not file.exists():
        df.to_csv(file, index=False, float_format="%.14g", lineterminator="\n")
    pd.testing.assert_frame_equal(pd.read_csv(file), df, check_dtype=False, check_exact=False,
                                  rtol=2e-7, atol=1e-10)
    return df


def load(later=False):
    pin("pilot.json", PILOT)
    if later:
        pin("lock.json", FROZEN)
    with np.load(ROOT/"drive.npz") as u, np.load(ROOT/"pilot.npz") as a:
        x = {name: np.column_stack((u[name][:2000], a[name])).astype(float) for name in a}
        if later:
            with np.load(ROOT/"later.npz") as b:
                x = {name: np.column_stack((u[name], np.r_[a[name], b[name]])).astype(float) for name in a}
        return x, {name: u[name].astype(float) for name in u}


def corr(x, y):
    return np.corrcoef(x, y)[0, 1]


def rms(x):
    return np.sqrt(np.mean(np.square(x), axis=0))


def aligned(f, drive):
    """Match one drive replay, excluding both pilot portions under this alignment."""
    a, b = [drive[f"{f:02d}_{mode}"][:LOOP] for mode in ("chaos2", "periodic")]
    seq = np.fft.irfft(np.conj(np.fft.rfft(a-a.mean()))*np.fft.rfft(b-b.mean()))
    shift = int(seq.argmax())
    i = np.arange(LOOP)
    j = (i+shift) % LOOP
    keep = (i >= 2100) & (j >= 2100) & (i < LOOP-60) & (j < LOOP-60)
    pairs = np.column_stack((i[keep], j[keep]))
    parts = np.split(pairs, np.flatnonzero(np.diff(pairs[:, 0]) != 1)+1)
    if len(parts) == 1:
        half = len(pairs)//2
        parts = [pairs[:half-80], pairs[half+80:]]
    assert len(parts) == 2 and min(map(len, parts)) >= 400
    info = []
    for arm, pair in zip("BC", parts):
        i, j = pair.T
        info.append(dict(hz=f, arm=arm, offset=shift, t_chaos=i[0], t_periodic=j[0],
                         rows=len(i), drive_corr=corr(a[i], b[j]), chaos_rms=a[i].std(),
                         periodic_rms=b[j].std(), loop_corr_chaos=corr(a, np.roll(b, -shift))))
    return parts, info


def regress(x, target, train):
    """Predict all horizons with the same pilot-standardized causal history."""
    z = x[train]
    xn = (x-z.mean(0))/z.std(0)
    z = xn[train]
    mean = target[train].mean(0)
    weights = np.linalg.solve(z.T@z+.001*len(z)*np.eye(z.shape[1]), z.T@(target[train]-mean))
    return mean+xn@weights


def balanced(positive, correct):
    return (correct[positive].mean(axis=0)+correct[~positive].mean(axis=0))*.5


def accuracy(q, y, g):
    return balanced(q > 0, np.sign(g)*np.sign(y)*np.sign(q[:, None])*.5+.5)


@dataclass
class Arm:
    f: int
    mode: str
    time: np.ndarray
    q: np.ndarray
    residual: np.ndarray
    drive: np.ndarray
    slope: np.ndarray
    choice: int
    train: np.ndarray

    def rows(self, t):
        k = np.searchsorted(self.time, t)
        assert np.array_equal(self.time[k], t)
        return k

    def scores(self, k):
        a = self.q[k]
        r = self.residual[k]
        err = rms(r-a[:, None]*self.slope)
        j = np.sqrt((err**2+SIGMA**2)/self.slope**2+UPSTREAM**2)
        return accuracy(a, r, self.slope), err, j

    def continued(self, k):
        # A diagnostic with future drive values. Never available to the decoder.
        x = self.drive[:, 1:self.choice+1]
        est = regress(x, self.q, self.train)
        return 1-np.mean((self.q[k]-est[k])**2)/np.mean(self.q[k]**2)


def fit(f, mode, xy, is_drive=False):
    t = np.arange(80, len(xy)-60)
    train = t < 1940
    qtr = int(np.floor(25/f+.5))
    history = t[:, None]-qtr-np.arange(int(np.ceil(150/f)))
    target = t[:, None]+STEPS
    u, y = xy.T
    ux = u[history]
    du = u[target]-regress(ux, u[target], train)
    q = du[:, 0]
    if is_drive:
        r = du
    else:
        r = y[target]-regress(np.c_[ux, y[history]], y[target], train)
    g = (q[train] @ r[train])/(q[train] @ q[train])
    err = rms(r[train]-q[train, None]*g)
    merit = abs(g)/np.sqrt(err**2+SIGMA**2)
    lo = 1 if mode == "chaos2" else 0
    choice = lo+int(np.argmax(merit[lo:-1]))
    return Arm(f, mode, t, q, r, du, g, choice, train)


def prepare(later=False, check=False):
    x, drive = load(later)
    alignment, training, collection = [], [], {}
    for f in FREQ:
        pair, rows = aligned(f, drive)
        alignment.extend(rows)
        ch = x[f"{f:02d}_chaos2"]
        pe = x[f"{f:02d}_periodic"]
        a, b, d = fit(f, "chaos2", ch), fit(f, "periodic", pe), fit(f, "drive", ch, True)
        collection[f] = pair, a, b, d
        for model in (a, b, d):
            k = model.train
            h = model.choice
            acc, err, j = model.scores(k)
            training.append(dict(hz=f, mode=model.mode, quarter_ticks=int(np.floor(25/f+.5)),
                                 selected_ms=10*h, input_rms=rms(model.q[k]),
                                 input_fraction=rms(model.q[k])/(pe if model is b else ch)[:2000, 0].std(),
                                 gain=model.slope[h], residual_rms=err[h], equivalent=j[h],
                                 initial=acc[0], chosen=acc[h], late=acc[-1]))
    table("alignment", alignment, check)
    table("training", training, check)
    return collection


def calibrated(m, k, epoch):
    rows = []
    q = m.q[k]
    for h in sorted({0, m.choice}):
        g, y = m.slope[h], m.residual[k, h]
        noise = rms(y-g*q)
        for out in (.02, .10, .25):
            for up in (0., .01, .05, .20):
                observed = np.sign(g)*np.sign(q)*y
                denom = np.hypot(out, g*up)
                rows.append(dict(hz=m.f, mode=m.mode, arm=epoch, delay_ms=h*10,
                                 selected=int(h == m.choice), read_noise=out, input_noise=up,
                                 rms_equivalent=np.hypot(noise, denom)/abs(g),
                                 correct=balanced(q > 0, ndtr(observed/denom))))
    return rows


def summary(m, k, epoch):
    h = m.choice
    q = m.q[k]
    acc, err, j = m.scores(k)
    g = m.slope[h]
    val = m.residual[k, h]
    return dict(hz=m.f, arm=epoch, mode=m.mode, n=len(k), delay_ms=h*10, input_rms=rms(q),
                initial=acc[0], chosen=acc[h], late=acc[-1], gain=g, fitted_check=(val@q)/(q@q),
                prediction_rms=err[h], initial_equiv=j[0], chosen_equiv=j[h],
                break_even=err[h]/np.sqrt(g*g-1) if abs(g) > 1+1.e-10 else np.nan,
                continuation_r2=m.continued(k) if h else np.nan)


def shifted(m, k, rng):
    n = len(k)
    shift = rng.integers(60, n-60+1, NNULL)
    q = m.q[k]
    h = m.choice
    pred = np.sign(m.slope[h])*np.sign(m.residual[k, h])
    # Rotations of one intact series retain the two marginal distributions.
    matrix = pred[(np.arange(n)[:, None]+shift) % n]
    return balanced(q > 0, .5+.5*matrix*np.sign(q[:, None]))


def report(check=False):
    collection = prepare(True, check)
    rng = np.random.default_rng(20261216)
    results, noise, decisions, repeats, null = [], [], [], [], []
    for f, (parts, a, b, d) in collection.items():
        draw, freq = [], []
        for epoch, indices in zip("BC", parts):
            i, j = indices.T
            ii, jj = a.rows(i), b.rows(j)
            s = [summary(m, k, epoch) for m, k in ((a, ii), (b, jj), (d, ii))]
            for m, k in ((a, ii), (b, jj), (d, ii)):
                noise.extend(calibrated(m, k, epoch))
            results.extend(s)
            ch, pe, dr = s
            draw.append(shifted(a, ii, rng))
            freq.append((ch, pe, dr, corr(a.q[ii], b.q[jj])))
        null.append(np.minimum(*draw))
        late = min(ch["chosen"] for ch, _, _, _ in freq)
        above_now = min(ch["chosen"]-ch["initial"] for ch, _, _, _ in freq)
        above_end = min(ch["chosen"]-ch["late"] for ch, _, _, _ in freq)
        above_period = min(ch["chosen"]-pe["chosen"] for ch, pe, _, _ in freq)
        relative = max(ch["chosen_equiv"]/min(pe["chosen_equiv"], dr["initial_equiv"],
                       dr["chosen_equiv"]) for ch, pe, dr, _ in freq)
        decisions.append(dict(hz=f, min_accuracy=late, min_above_zero=above_now, min_above_end=above_end,
                              min_above_periodic=above_period, worst_noise_ratio=relative,
                              min_drive_innovation_corr=min(v[-1] for v in freq)))
        for m in (a, b):
            t = np.arange(2100, 3840)
            x, y = m.rows(t), m.rows(t+LOOP)
            h = m.choice
            repeats.append(dict(hz=f, mode=m.mode, drive_innovation=corr(m.q[x], m.q[y]),
                                output_innovation=corr(m.residual[x, h], m.residual[y, h]),
                                initial_pass=m.scores(x)[0][h], repeated_pass=m.scores(y)[0][h]))
    maximum = np.max(null, axis=0)
    for row in decisions:
        p = (1+np.sum(maximum >= row["min_accuracy"]))/(NNULL+1)
        delay = (row["min_accuracy"] >= .55 and row["min_above_zero"] >= .03
                 and row["min_above_end"] >= .03 and p <= .05)
        row.update(shift_rank=p, delay_association=int(delay),
                   advantage=int(delay and row["min_above_periodic"] >= .03 and row["worst_noise_ratio"] <= .8))
    table("scores", results, check)
    table("noise", noise, check)
    table("repeats", repeats, check)
    return table("decisions", decisions, check)


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        prepare()
        pin("lock.json", FROZEN, True)
        print(pd.read_csv(ROOT/"training.csv").round(4).to_string(index=False))
    elif sys.argv[1:] == ["score"]:
        print(report().round(4).to_string(index=False))
    else:
        raise SystemExit("use freeze or score")

