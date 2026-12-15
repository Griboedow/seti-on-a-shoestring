"""A weighted two-frequency sector receiver on the uncompressed sample clock."""
import numpy as np
from exposure import regions

TAU = 2*np.pi
ORDERS = range(2, 17)
NTRIAL = 24


def hist(labels, w, m):
    rows = labels + m * np.arange(len(labels))[:, None]
    counts = np.bincount(rows.ravel(), weights=np.broadcast_to(w, labels.shape).ravel(),
                         minlength=m * len(labels))
    return counts.reshape(-1, m) / (w.sum() or 1.)


def avg(x, w):
    return (x*w).sum(axis=-1) / (w.sum() or 1.)


def at_order(y, w, cut, m):
    """y is [trial, frequency group, original chronological index]."""
    phi = None
    report = {}
    for i, (ix, wt, covered, neff) in enumerate(regions(w, cut)):
        z = np.exp(1j*m*y[..., ix])
        z2 = z*z
        z4 = z2*z2
        a = avg(z2[..., :-1] * z[..., 1:].conj(), wt[1])
        b = avg(z4[..., :-2] * z[..., 2:].conj(), wt[2])
        if i == 0:
            phi = np.angle(a)
        u = np.exp(-1j*phi)
        one = (a*u).real.min(axis=1)
        two = (b*u**3).real.min(axis=1)
        width = np.maximum.reduce([abs(avg(v, wt[0])) for v in (z, z2, z4)]).max(axis=1)
        allowed = max(.25, 2.3/np.sqrt(neff[0] or 1))
        ok = (one >= .35) & (two >= .18) & (width <= allowed) & covered
        report.update({f"one_{i}": one, f"two_{i}": two, f"width_{i}": width,
                       ("early" if not i else "late"): ok})
        labels = np.floor((m*y[..., ix] - phi[..., None])/TAU).astype(int) % m
        first, second = labels.transpose(1, 0, 2)
        if i == 0:
            shift = hist((first - second) % m, wt[0], m).argmax(axis=1)
        else:
            second = (second + shift[:, None]) % m
            aa, bb = hist(first, wt[0], m), hist(second, wt[0], m)
            agreement = avg(first == second, wt[0])
            base = (aa*bb).sum(axis=1)
            largest = np.maximum(aa.max(axis=1), bb.max(axis=1))
            same = (agreement >= .7 - 1e-12) & (agreement - base >= .15 - 1e-12) & (largest <= .75 + 1e-12)
            report.update(shift=shift, agreement=agreement, expected=base, largest=largest, labels=same)
    report["angles"] = report["early"] & report["late"]
    report["passed"] = report["angles"] & report["labels"]
    return report, phi


def choose(early):
    return np.where(early.any(axis=1), early.argmax(axis=1) + 2, 0)


def oracle(y, w, cut, m, phi, offset, labels):
    # The integer lift uses a simulated origin that a blind observer does not have.
    lift = np.rint((m*offset[..., 0] - phi) / TAU).astype(int)
    decoded = np.floor((m*y[..., cut:] - phi[..., None])/TAU).astype(int)
    recovered = (decoded - lift[..., None]) % m
    ok = (recovered == labels[..., cut:]).all(axis=1)
    keep = w[cut:] > 0
    return ok[:, keep].sum(axis=1), int(keep.sum()), len(keep)
