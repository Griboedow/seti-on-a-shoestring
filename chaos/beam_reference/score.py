"""Report phase comparisons from reduced packet contrasts, without network access."""
import numpy as np

from measure import REF, ROOT, write_csv


def rms_deg(angle):
    return np.rad2deg(np.sqrt(np.mean(np.angle(np.exp(1j*angle))**2)))


def sensitivity(r, d0, d1):
    eps = np.array([[-1], [1]])*np.pi/6
    n = 3*(d1+eps)
    l = 2*d0+d1+eps
    def winning(obs, mine, other):
        return int(np.sum(np.cos(obs-mine)-np.cos(obs-other) > 1e-12))
    return winning(3*(r+eps), n, l), winning(3*r+eps, l, n)


def metrics(key, panel, ref, a):
    r, d0, d1, inc, mr, mi, pr, pi, ar, ai = a
    n, l = 3*d1, 2*d0+d1
    row = dict(record=key, panel=panel, reference=ref, groups=len(r),
               ordinary=abs(np.mean(mr+1j*mi)), opposite=abs(np.mean(pr+1j*pi)),
               increment=inc.mean(), vs_input=abs(np.mean(ar+1j*ai)),
               D1_deg=rms_deg(d1), D3_deg=rms_deg(d1-d0),
               raw=np.cos(r).mean(), corrected=np.cos(r-d1).mean(),
               shifted=np.cos(r-np.roll(d1, -1)).mean() if len(r) >= 2 else "",
               doubler=np.cos(3*r-n).mean(), lock=np.cos(3*r-l).mean(),
               bound=2*np.abs(np.sin(d1-d0)).mean())
    if panel == "strong" and ref == "input":
        row["simulated_trials"] = 2*len(r)
        row["doubler_hits"], row["lock_hits"] = sensitivity(r, d0, d1)
    return row


def scores():
    rows = []
    with np.load(ROOT/"contrasts.npz") as packets:
        for name in packets.files:
            key, panel = name[1:].split("_")
            for ref, a in zip(REF, packets[name], strict=True):
                rows.append(metrics(int(key), panel, ref, a))
    return rows


if __name__ == "__main__":
    write_csv("phase.csv", scores())
