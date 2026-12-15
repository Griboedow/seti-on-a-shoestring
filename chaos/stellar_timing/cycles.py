"""Estimate arrival time with continuous Fourier shifts on complete pulsations."""
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from fetch import read, selection
from sources import table, HERE, STARS

N = 12
F = np.arange(1, N+1)
DAY = 86400.
TAU = 2*np.pi


def fit(theta, y):
    phi = TAU*theta[:, None]*F
    x = np.column_stack((np.ones(len(y)), np.cos(phi), np.sin(phi)))
    b = np.linalg.lstsq(x, y, rcond=None)[0]
    return (b[1:N+1]-1j*b[N+1:])/b[0]


def coefficients(row, expected):
    rec, (t, cadence, sap, pdc) = read(row)
    assert rec["sha256"] == expected
    p = row.period
    phase = t/p
    cyc = np.floor(phase).astype(int)
    start = np.flatnonzero(np.r_[True, np.diff(cyc) != 0, True])
    for a, b in zip(start[:-1], start[1:]):
        if b-a < .90*p*DAY/58.85:
            continue
        u = phase[a:b]-cyc[a]
        if np.max(np.diff(np.r_[0., u, 1.])) > .04:
            continue
        even = (cadence[a:b] % 2 == 0)
        z = sap[a:b]
        y = pdc[a:b]
        coeff = [fit(u[m], z[m]) for m in (even, ~even)] + [fit(u, y)]
        yield dict(kic=row.kic, product=row.product, cycle=int(cyc[a]), n=b-a,
                   start_cad=int(cadence[a]), first_phase=u[0],
                   amp=abs((coeff[0][0]+coeff[1][0])/2)), np.stack(coeff)


def template(z):
    w = z[:, :2].mean(axis=1)
    return w.mean(axis=0)


def timing(coeff, ref, p):
    # The rotating factors undo the phase lag of a delayed template.
    indices = [slice(None)]*3 + [slice(0, 3), slice(3, None)]
    full = coeff[:2].mean(axis=0)
    out = []
    for c, s in zip([*coeff, full, full], indices, strict=True):
        weight = (c*ref.conj())[s]
        freq = F[s]*TAU
        center = 0 if len(out) < 3 else np.mean(out[:2])
        radius = .22 if len(out) < 3 else .04
        grid = center+np.linspace(-radius, radius, 45)
        def cost(x):
            return -(weight*np.exp(1j*freq*x)).real.sum()
        values = (np.exp(1j*grid[:, None]*freq)*weight).real.sum(axis=1)
        pos = grid[int(values.argmax())]
        step = grid[1]-grid[0]
        out.append(minimize_scalar(cost, bounds=(pos-step, pos+step),
                                   method="bounded", options={"xatol": 1.e-10}).x)
    return np.array(out)*p*DAY


def reduce(stage):
    entries = []
    shapes = []
    files = pd.read_csv(HERE/(stage+"_files.csv")).set_index("product")
    for kic, rows in selection(stage).groupby("kic"):
        samples = []
        for r in rows.itertuples():
            samples.extend(coefficients(r, files.loc[r.product, "sha256"]))
        meta, z = zip(*samples)
        z = np.stack(z)
        if stage == "A":
            ref = template(z)
            shapes.extend(dict(kic=kic, harmonic=j+1, real=q.real, imag=q.imag) for j, q in enumerate(ref))
        else:
            src = pd.read_csv(HERE/"A_template.csv")
            src = src[src.kic == kic]
            ref = (src.real+1j*src.imag).to_numpy()
        sec = np.array([timing(c, ref, STARS[kic][1]) for c in z])
        frame = pd.DataFrame(meta)
        frame[["even", "odd", "pdc", "slow", "sharp"]] = sec
        entries.append(frame)
        assert set(frame["product"]) <= set(files.index)
    return pd.concat(entries, ignore_index=True), pd.DataFrame(shapes)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        data, profile = reduce(key)
        if key == "A":
            table(profile, "A_template")
        table(data, key+"_cycles")
        print(data.groupby("kic").agg({"cycle": "size", "n": "sum"}), flush=True)
