"""Reproduce the phase fits from the author's three public beam recordings."""
import argparse
import csv
import hashlib

import numpy as np

from retrieve import ROOT, fetch

PATHS = {1: "Laser velocity", 4: "Shaker force", 5: "Shaker input",
         6: "Shaker voltage", 10: "fl", 11: "fm"}
SLOTS = [0, 1, 3]
W = 1000
REF = ("input", "force", "terminal")
F0 = 67 / 3


def read(key):
    import h5py
    path = fetch(key)
    print(path.name, hashlib.sha256(path.read_bytes()).hexdigest(), flush=True)
    with h5py.File(path) as file:
        def array(kind, index, field):
            obj = file[path.stem][kind][field][index-1, 0]
            return file[obj][:].ravel()
        t = array("X", 1, "Data")
        for idx, name in PATHS.items():
            label = "".join(map(chr, array("Y", idx, "Path")))
            if label != "Model Root/"+name:
                raise ValueError(f"Unexpected channel {idx} in {path.name}: {label}")
        y = np.column_stack([array("Y", j, "Data") for j in PATHS])
        assert len(t) == len(y) and np.isfinite(y).all()
        assert t[0] == 0 and np.all(np.diff(t) > 0)
        return t, y


def project(t, y, mid, harmonic):
    """Fit one tick. Only the amplifier input supplies the local frequency."""
    u = y[:, 2]
    i = np.flatnonzero((u[:-1] <= 0) & (u[1:] > 0))
    if len(i) < 2:
        return None
    crossings = t[i]-u[i]*(t[i+1]-t[i])/(u[i+1]-u[i])
    f = (len(i)-1)/(crossings[-1]-crossings[0])/harmonic
    if not 18 <= f <= 27:
        return None
    h = np.arange(1, 6)
    x = 2*np.pi*f*(t-mid)[:, None]*h
    a = np.column_stack((np.ones(len(t)), np.cos(x), np.sin(x)))
    b = np.linalg.lstsq(a, y[:, :4], rcond=None)[0]
    z = (b[1:6]-1j*b[6:])*np.exp(-2j*np.pi*F0*mid*h[:, None])
    return f, z[[0, 2]]


def ticks(t, y):
    n = len(t)//(4*W)*4
    t = t[:W*n].reshape(n, W)
    y = y[:W*n].reshape(n, W, 6)
    hi, lo = y[:, :, 4], y[:, :, 5]
    high = (hi.min(axis=1) >= .05) & (abs(lo).max(axis=1) <= 1e-5)
    low = (lo.min(axis=1) >= .05) & (abs(hi).max(axis=1) <= 1e-5)
    f = np.full(n, np.nan)
    z = np.full((n, 2, 4), np.nan+0j)
    for j in np.flatnonzero(high | low):
        result = project(t[j], y[j], (j+.5)/10, 3 if high[j] else 1)
        if result is not None:
            f[j], z[j] = result
    return high, low, f, z


def plv(x):
    return abs(np.exp(1j*x).mean())


def summarize(key, t, y):
    high, low, f, z = ticks(t, y)
    q = np.angle(z[:, 0, 0])
    strength = abs(z[:, 0, 0])
    strong, faint = strength >= .15, strength <= .05
    p = np.angle(z[:, 1, [2, 1, 3]])
    eligible = high & (abs(z[:, 1, 2]) >= .04)
    pair = eligible & (abs(z[:, 1, 1]) >= .05) & (abs(z[:, 1, 3]) >= .01)
    low_ok = low & (abs(z[:, 0, 2]) >= .04)
    def full(mask):
        return mask.reshape(-1, 4).all(axis=1)
    def three(mask):
        return mask.reshape(-1, 4)[:, SLOTS].all(axis=1)
    ok = full(pair)
    bright = ok & three(strong)
    dim = ok & three(faint)
    base = full(high)
    ids = np.flatnonzero(base)
    header = dict(record=key, samples=len(t), groups=len(base),
                  unused=len(t)-len(base)*4*W, low_ticks=sum(low), high_ticks=sum(high),
                  low_usable=sum(low_ok), high_usable=sum(eligible),
                  sensor_ticks=sum(pair), high_groups=sum(base),
                  command_groups=sum(full(eligible)), sensor_groups=sum(ok),
                  strong=sum(bright), faint=sum(dim), other=sum(ok & ~bright & ~dim))
    if len(ids):
        a, b = ids[0], ids[-1]+1
        header.update(high_start_s=.4*a, high_end_s=.4*b)
        for tag, idx in (("early", ids[ids+.5 < a+(b-a)*.2]),
                         ("late", ids[ids+.5 >= a+(b-a)*.8])):
            header[tag+"_groups"] = len(idx)
            header[tag+"_strong"] = sum(bright[idx])
            header[tag+"_median_Hz"] = np.nanmedian(3*f.reshape(-1, 4)[idx]) if len(idx) else ""
    rows = []
    for name, mask in (("low_strong", low_ok & strong), ("high_all", eligible),
                       ("high_strong", eligible & strong), ("high_faint", eligible & faint)):
        row = dict(record=key, panel=name, ticks=sum(mask))
        if mask.any():
            a = abs(z[mask])
            inds = np.flatnonzero(mask)
            row.update(start_s=.1*inds[0], end_s=.1*(inds[-1]+1),
                       runs=1+sum(np.diff(inds)>1),
                       median_f_Hz=np.median(f[mask]), laser_m_s=np.median(a[:, 0, 0]),
                       input_ratio=np.median(a[:, 1, 2]/a[:, 0, 2]),
                       force_ratio=np.median(a[:, 1, 1]/a[:, 0, 1]),
                       force_lock=plv(3*q[mask]-p[mask, 1]))
            for i, label in ((2, "input_V"), (1, "force_N"), (3, "terminal_V")):
                for j, h in enumerate((1, 3)):
                    row[label+str(h)] = np.median(a[:, j, i])
        rows.append(row)
    data = {}
    qi = q.reshape(-1, 4)[:, SLOTS]
    pi = p.reshape(-1, 4, 3)
    for state, good in (("strong", bright), ("faint", dim)):
        idx = np.flatnonzero(good)
        if len(idx) == 0:
            continue
        x = qi[idx]
        y = pi[idx].transpose(2, 0, 1)
        # Keep derived packet contrasts and averaged phasors, no sampled traces.
        data[f"r{key}_{state}"] = pack(x, y)
    return header, rows, data


def pack(x, y):
    r = x @ [2, -3, 1]
    d0, d1 = np.diff(y, n=2, axis=2).transpose(2, 0, 1)
    minus = 3*x-y[:, :, SLOTS]
    plus = 3*x+y[:, :, SLOTS]
    m = np.exp(1j*minus).mean(axis=-1)
    p = np.exp(1j*plus).mean(axis=-1)
    a = np.exp(1j*(y-y[0])).mean(axis=-1)
    change = np.cos(minus[:, :, 1]-minus[:, :, 0])
    return np.stack((np.broadcast_to(r, d0.shape), d0, d1, change,
                     m.real, m.imag, p.real, p.imag, a.real, a.imag), axis=1)


def write_csv(name, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT/name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".11g") if isinstance(v, (float, np.floating))
                             else v for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    headers, stats, packets = [], [], {}
    for key in ([4] if args.development else [4, 6, 7]):
        h, a, d = summarize(key, *read(key))
        headers.append(h)
        stats.extend(a)
        packets.update(d)
        if args.development:
            print(h, a)
            return
    write_csv("support.csv", headers)
    write_csv("amplitude.csv", stats)
    np.savez_compressed(ROOT/"contrasts.npz", **packets)


if __name__ == "__main__":
    main()
