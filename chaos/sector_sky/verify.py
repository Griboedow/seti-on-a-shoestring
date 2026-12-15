"""Independent phase arithmetic and trial audit, without raw telescope archives."""
import sys
import numpy as np
import pandas as pd
import experiment
from screen import HERE, N, TARGETS, MODES, angles, bounds, inputs, measure, save, control


def scalar(x,m):
    sections = bounds(len(x))
    phase = np.angle(x)
    limits = []
    for lo,hi in zip(sections,sections[1:]):
        h = m*phase[lo:hi]
        if not lo:
            axis = np.angle(np.exp(1j*(2*h[:-1]-h[1:])).sum(axis=0))
        v = np.cos(2*h[:-1]-h[1:]-axis).mean(axis=0)
        w = np.cos(4*h[:-2]-h[2:]-3*axis).mean(axis=0)
        c = max(np.max(abs(np.exp(1j*j*h).mean(axis=0))) for j in (1,2,4))
        limits.append(min(v.min()-.35,w.min()-.18,.25-c))
    a,b = (np.floor((phase-axis/m)*m/angles.TAU).astype(int)%m).T
    k = sections[1]
    shift = max(range(m),key=lambda j:np.sum((a[:k]-b[:k])%m==j))
    a,b = a[k:],(b[k:]+shift)%m
    pa = np.array([np.mean(a==j) for j in range(m)])
    pb = np.array([np.mean(b==j) for j in range(m)])
    return np.array([limits[0],min(limits),shift,np.mean(a==b),pa@pb,max(*pa,*pb)])


def check(full):
    experiment.run(full=full)
    data = pd.read_csv(HERE/"placements.csv")
    assert len(data)==len(TARGETS)*3*N*len(MODES)
    assert not data.duplicated(["target","m","mode","trial"]).any()
    assert (data.exact==(data.accepted&(data.chosen==data.m))).all()
    assert (data.accepted==(data.labels&~data.veto)).all() and (data.angular|~data.labels).all()
    assert not data[data["mode"].isin(["zero","different","independent"])].accepted.any()
    for i,k in enumerate(TARGETS):
        for j,(_,x) in enumerate(inputs(k)["sky"]):
            s = measure(np.angle(x.T[None]))
            for m in range(2,17):
                values = [s[t][0,m-2] for t in ("early","margin","shift","agreement","expected","largest")]
                np.testing.assert_allclose(scalar(x,m),values,rtol=0.,atol=2.e-12)
            g = experiment.cases(x,4,[40219,i,4,j])
            ideal,quarter,full_phase,*rest = list(g)
            # The full residual operation preserves the original magnitudes and
            # is a direct rotation relative to a constant origin.
            whole = np.angle(x.sum(axis=0))
            expected = x.T*np.exp(1j*((4*quarter-full_phase)/3-whole[:,None]))
            np.testing.assert_allclose(abs(x.T)*np.exp(1j*full_phase),expected,rtol=2.e-11,atol=2.e-10)
            sample = np.exp(1j*ideal[0].T)
            q = measure(ideal[:1])
            for m in (2,4,8):
                np.testing.assert_allclose(scalar(sample,m),
                    [q[t][0,m-2] for t in ("early","margin","shift","agreement","expected","largest")],
                    rtol=0.,atol=2.e-12)
    print("Calibrations, direct angle and sector comparisons, controls and exposure counts verified.")


if __name__=="__main__":
    check("--all" in sys.argv)
