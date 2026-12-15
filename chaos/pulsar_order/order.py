"""Learn a four-rotation rule on visit A only."""
import sys
import json
import numpy as np
from fetch import HERE, SCR, pd, hashlib
from scipy.ndimage import uniform_filter1d
sys.path.insert(0, str(HERE.parent/"return_optical"))
from signals import MASK, histograms

NB = 1024
CONDITIONS = ["protocol.md", "fetch.py", "order.py", "../return_optical/signals.py",
              "A_files.csv", "A_pulses.csv", "A_folds.csv", "A_profiles.csv", "rules.csv"]


def checksum(create=False):
    key = HERE/"discovery.json"
    values = {n: hashlib.sha256((HERE/n).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
              for n in CONDITIONS}
    if create and not key.exists():
        key.write_bytes((json.dumps(values, indent=2)+"\n").encode())
    assert json.loads(key.read_text()) == values


def reduce_file(row):
    path = SCR/(row.source+row.visit+".fil")
    x = np.memmap(path, dtype="<u2", offset=359, mode="r").reshape(-1, 256)
    # The first word is a wrapping frame counter. Never bridge missing time.
    assert (np.diff(x[:, 0]) == 1).all()
    med = np.median(x[::20], axis=0)
    sigma = 1.4826*np.median(abs(x[::20]-med), axis=0)
    freq = row.first_mhz+np.arange(256)*row.step_mhz
    shifts = np.rint(4148.808*row.dm*(freq**-2-freq[0]**-2)/row.seconds).astype(int)
    use = (med > 3) & (med < 500) & (sigma > 0) & (sigma < .45*med)
    use &= (x[::20] > med+8*sigma).mean(axis=0) < .02
    use[0] = False
    size = len(x)-shifts.max()
    y = np.zeros((2, size))
    halves = np.arange(256) < 128  # True = high
    counts = np.bincount(halves[use].astype(int), minlength=2)
    assert min(counts) >= 24
    for ch in np.flatnonzero(use):
        k = shifts[ch]
        values = (x[k:k+size, ch].astype(float)-med[ch])/sigma[ch]
        y[int(halves[ch])] += np.clip(values, -5, 8)
    y /= np.sqrt(counts[:, None])
    y -= np.median(y, axis=1)[:, None]
    period = row.period/row.seconds
    phase = (np.arange(size)/period % 1*NB).astype(int)
    profile = np.array([np.bincount(phase, t)/np.bincount(phase) for t in y])
    smooth = uniform_filter1d(profile, 15, axis=1, mode="wrap")
    center = int(smooth.sum(axis=0).argmax())
    lon = (center+.5)/NB
    peaks = smooth.argmax(axis=1)
    bg = smooth[:, abs((np.arange(NB)-center+NB/2) % NB-NB/2) > .10*NB]
    base = np.median(bg, axis=1)
    scatter = 1.4826*np.median(abs(bg-base[:, None]), axis=1)
    sn = (smooth[:, center]-base)/scatter
    offsets = (peaks-center+NB//2) % NB-NB//2
    gate = int(round(.03*period))
    spins = np.arange(int(size/period)+1)
    centers = np.rint((spins[None, :]+lon+np.array([[0], [.5]]))*period).astype(int)
    keep = (centers[0] >= gate) & (centers[1]+gate <= size)
    t = centers[:, keep, None]+np.arange(-gate, gate)
    early = y[:, t[..., :gate]].sum(axis=-1)/np.sqrt(2*gate)
    late = y[:, t[..., gate:]].sum(axis=-1)/np.sqrt(2*gate)
    records = dict(source=row.source, rotation=spins[keep])
    for key, a in [("energy", early+late), ("contrast", late-early)]:
        for i, band in enumerate(("low", "high")):
            for j, g in enumerate(("on", "off")):
                records[f"{key}_{band}_{g}"] = a[i, j]
    summary = dict(source=row.source, rotations=int(keep.sum()), longitude=lon, gate_samples=gate*2,
                   low=int(counts[0]), high=int(counts[1]), low_z=sn[0], high_z=sn[1],
                   low_offset=int(offsets[0]), high_offset=int(offsets[1]),
                   peak_shift_ms=((peaks[1]-peaks[0]+NB//2) % NB-NB//2)*row.period*1e3/NB,
                   detected=bool(min(sn) >= 5))
    print(row.visit, summary, flush=True)
    shape = pd.DataFrame(dict(source=row.source, index=np.arange(NB),
                              low=profile[0], high=profile[1]))
    return pd.DataFrame(records), summary, shape


def counts(x, clock):
    # Rows are low / high on-pulse and low / high off-pulse. Equalize band noise.
    noise = np.std(x[2:], axis=1)
    h = histograms(np.vstack([(x[:2]/noise[:, None]).sum(axis=0), x])[:, None, :],
                   np.array([0]))
    assert h.sum(axis=-1).min() >= 48
    if clock == "stream":
        h = h.sum(axis=1, keepdims=True)
    return h


def fit(h):
    probs = h[0]/h[0].sum(axis=-1, keepdims=True)
    scores = probs @ MASK.T
    return int(np.unravel_index(scores.argmax(), scores.shape)[1])


def score(h, rule):
    f = (h @ MASK[rule])/h.sum(axis=-1)
    origin = int(f[0].argmax())
    a = f[1:3, origin]
    off = float(f[3:].max())
    sep = float((a-(f[1:3].sum(axis=1)-a)/3).min()) if f.shape[1] > 1 else 1.
    return dict(rule=rule, origin=origin, words=int(h[0, origin].sum()),
                combined=f[0, origin], low=a[0], high=a[1], off=off, separation=sep,
                ordered=bool(min(a) >= .65 and min(a)-off >= .10 and sep >= .10))


def sample(df, key):
    return df[[f"{key}_{band}_{g}" for g in ("on", "off")
               for band in ("low", "high")]].to_numpy().T


def evaluate(pulses, folds, frozen=None):
    rows = []
    for row in folds.itertuples():
        df = pulses[pulses.source == row.source]
        for key in ("energy", "contrast"):
            for clock in ("stream", "frame"):
                h = counts(sample(df, key), clock)
                rule = fit(h) if frozen is None else int(frozen.loc[(row.source, key, clock), "rule"])
                result = score(h, rule)
                rows.append(dict(source=row.source, observable=key, clock=clock, **result,
                                 passed=bool(row.detected and result["ordered"])))
    return pd.DataFrame(rows)


def run(visit):
    if visit != "A":
        checksum()
    data = pd.read_csv(HERE/(visit+"_files.csv"))
    pulses, folds, shapes = zip(*(reduce_file(r) for r in data.itertuples()))
    def save(table, name):
        out = HERE/(visit+"_"+name+".csv")
        table.to_csv(out, index=False, lineterminator="\n", float_format="%.12g")
        return pd.read_csv(out)
    df = save(pd.concat(pulses), "pulses")
    stats = save(pd.DataFrame(folds), "folds")
    save(pd.concat(shapes), "profiles")
    frozen = None if visit == "A" else pd.read_csv(HERE/"rules.csv", index_col=[0, 1, 2])
    scores = save(evaluate(df, stats, frozen), "scores")
    print(scores[["source", "observable", "clock", "combined", "low", "high", "off", "passed"]])
    if visit == "A":
        scores[["source", "observable", "clock", "rule"]].to_csv(
            HERE/"rules.csv", index=False, lineterminator="\n")
        checksum(True)


if __name__ == "__main__":
    for st in sys.argv[1:]:
        assert st in ("A", "B", "C")
        run(st)
