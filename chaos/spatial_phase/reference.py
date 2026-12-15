"""A different receiver, with just one focused track as a putative repeated command."""
import sys
import numpy as np
from source import pin, SAMPLE, MODES, STATIONS
from measure import ORDERS, unit, plan, lock, save

HALF = np.pi/8
TOL = 1.e-12


def design(create=False):
    plan()
    lock()
    pin("pair_plan",["results_lock.json","reference.md","reference.py"],create)


def grid(x):
    origin = np.angle(np.mean(unit(x[:400])**8))/8
    return np.exp(1j*(origin+2*HALF*np.rint((np.angle(x)-origin)/(2*HALF))))


def ideal():
    delta = ((np.arange(125)+.5)/125*2-1)*HALF
    center = np.arange(8)*2*HALF
    angle = center[:,None]+delta
    moments = np.exp(1j*angle.ravel()[:,None]*ORDERS).mean(axis=0)
    assert abs(moments).max()<2.e-14
    assert (np.rint(angle/(2*HALF))==np.arange(8)[:,None]).all()
    return angle


def outside(x):
    return (x < -HALF)|(x >= HALF)


def oracle(v,flag):
    # For increasing axis, signed offset decreases. At a boundary the cell
    # retains its state on the left. Simultaneous events therefore move as one.
    edges = np.unique((np.angle(v)[:,None]+np.array([-HALF,HALF]))%(2*np.pi))
    widths = np.diff(np.r_[edges,edges[0]+2*np.pi])
    assert np.min(widths)>1.e-11
    mid = edges+.5*widths
    def loss(a):
        e = np.angle(v*np.exp(-1j*a[:,None]))
        return (outside(e)!=flag).sum(axis=1)
    scores = loss(mid)
    # At exactly a transition, resolve ±π/8 using the declared half-open rule.
    e = np.angle(v*np.exp(-1j*edges[:,None]))
    for p in (HALF,-HALF):
        e[abs(e-p)<TOL] = p
    boundary = (outside(e)!=flag).sum(axis=1)
    np.testing.assert_array_equal(boundary,np.roll(scores,1))
    return int(scores.min())


def paired(z,p,flag):
    x = unit(z)
    axis = np.angle(np.mean(x[:400]*p[:400].conj()))
    ref = p[400:].conj()
    turns = np.arange(600)
    shift = (turns[None,:]-turns[:,None])%600
    a = x[400:]*np.exp(-1j*axis)
    y = a*ref
    score = (a*ref[shift]).real.mean(axis=1)
    rank = np.mean(score>=score[0]-TOL)
    angle = np.angle(y)
    assert np.min(abs(abs(angle)-HALF))>TOL
    pred = outside(angle)
    wrong = flag.reshape(1000,3)[400:].any(axis=1)
    counts = (wrong[shift]!=pred).sum(axis=1)
    baseline = oracle(y,wrong)
    assert baseline<=counts[0]
    return (dict(axis=axis,real=score[0],rank=rank,strong=rank<=.01 and score[0]>=.70,
                 inside=int((~pred).sum()),bad=wrong.sum(),missed=np.sum(wrong&~pred),
                 extra=np.sum(pred&~wrong),disagree=counts[0],rate=counts[0]/600,
                 flag_rank=np.mean(counts<=counts[0]),oracle=baseline),angle)


def split(z,angle):
    v = unit(z)**8
    projection = (v[400:]*np.exp(-1j*np.angle(v[:400].mean()))).real
    j = np.argmin(projection.reshape(3,200).mean(axis=1))
    part = np.digitize(abs(angle),[HALF/2,HALF])
    for name,pick in [("all",np.ones(600,bool)),("BCD"[j],np.arange(600)//200==j)]:
        for i,k in enumerate(["inner","outer","beyond"]):
            s = (part==i)&pick
            yield dict(group=name,region=k,n=int(s.sum()),total=int(pick.sum()),
                       original=projection[s].sum()/pick.sum(),
                       paired=np.cos(8*angle[s]).sum()/pick.sum())


def results(create=False):
    pin("pair_lock",["pair_plan.json","paired.csv","components.csv"],create)


def run(create=False):
    design()
    ideal()
    with np.load(SAMPLE) as f:
        v,b = f["symbols"],f["flags"]
    ref = grid(v[0,0,0])
    rows = []
    for g,m,a in np.ndindex(2,2,3):
        if (g,m,a)==(0,0,0):
            continue
        z = v[g,m,a]
        r,angle = paired(z,ref,b[g,m,a+2])
        rows.append(dict(setup=g+1,mode=MODES[m],deg=STATIONS[a],**r))
        if (g,m,a)==(1,1,0):
            parts = list(split(z,angle))
    print(save("paired",rows,create).round(5).to_string(index=False))
    print(save("components",parts,create).round(5).to_string(index=False))
    results(create)


if __name__=="__main__":
    if "--lock" in sys.argv:
        design(True)
    else:
        run("--create" in sys.argv)
