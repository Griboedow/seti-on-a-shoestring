"""Receiver calibration on stored intensity codes before masking or peak selection."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from acquire import HERE, inputs
from receiver import trains, check, valid, prepare, design
from search import raw, locked

CASES = [("driven", a, .12) for a in (4,12,32)]+[("driven",32,d) for d in (.04,.08)]
CASES += [(s,32,.12) for s in ("single","shuffled","modes","smooth","repeating","shared","flattened")]


def parameters(g,tile):
    return float(np.random.default_rng([71025,g,tile]).uniform(.4,.6))


def pulse_sequence(seed, p, kind, d):
    rng = np.random.default_rng(seed)
    t = np.cumsum(rng.integers(13,26,165))+rng.random()*4
    t = t[t < 2044]
    n = len(t)
    bits = rng.integers(2, size=n)
    if kind == "repeating":
        bits = np.resize(np.roll([1,1,0,1,0,0,1],int(rng.integers(7))), n)
    u = np.empty(n)
    u[0] = rng.random()
    for i in range(1,n):
        v = u[i-1]
        f = v/p if v < p else (1-v)/(1-p)
        u[i] = (1-2*d)*f + (d if kind == "single" else 2*d*bits[i])
    if kind == "modes":
        u = np.clip(.25+.50*bits+rng.normal(0,.04,n),0,1)
    if kind == "smooth":
        u = .5+.5*np.sin(2*np.pi*(np.arange(n)/8.31+rng.random()))
    if kind == "shuffled":
        rng.shuffle(u)
    if kind == "flattened":
        u = np.minimum(u,.62)
    return t, .25+.75*u, bits


def add(z, seed, p, kind, d, a):
    t, level, bits = pulse_sequence(seed,p,kind,d)
    i = t.astype(int)
    # Independent sub-sample start per pulse, preserving the nominal interval grid.
    frac = np.random.default_rng([*seed, 9]).random(len(i))
    y = z.astype(float)
    for j,w in enumerate((1-frac,frac)):
        block = y[i+j]
        v = np.clip(np.rint(block+(w*a*level)[:,None]),0,255)
        y[i+j] = np.where(block < 0,block,v)
    return y, (i,bits)


def decode(scan, truth, fit):
    """Compare fitted signs only on matched consecutive injected peaks."""
    if fit is None:
        return (0,0)
    sequences = prepare(valid(scan))
    if sequences is None:
        return (0,0)
    m = fit[0]
    paired = [(x,y) for x,y in zip(scan,truth,strict=True) if x is not None]
    n,correct = 0,0
    for (peaks,(t,bits)),s in zip(paired,sequences,strict=True):
        if len(peaks.t) < 2:
            continue
        dist = abs(peaks.t[:,None]-t[None,:])
        ix = np.argmin(dist,axis=1)
        close = dist.min(axis=1)<=2
        ok = close[:-1] & close[1:] & (np.diff(ix)==1)
        sign = s[1:] > design(s[:-1],len(m["nodes"])) @ m["nodes"]
        n += int(ok.sum())
        correct += int(np.sum(ok & (sign == bits[ix[1:]])))
    return n,correct


def experiment(block, off, g, tile, p, kind, a, d):
    row, labels = [], []
    for i,scan in enumerate(block):
        if i%2 and kind != "shared":
            row.append(off[i])
            labels.append(None)
            continue
        inserted = [add(w,[25193,g,tile,i,j],p,kind,d,a) for j,w in enumerate(scan)]
        row.append(trains([v[0] for v in inserted]))
        labels.append([v[1] for v in inserted])
    result, fit = check(row,None,[26433,g,tile])
    matched,correct = 0,0
    if kind == "driven" and result["passed"]:
        for i in (2,4):
            n,c = decode(row[i],labels[i],fit)
            matched += n
            correct += c
    return dict(group=g,tile=tile,model=kind,amplitude=a,offset=d,peak=p,
                **{k:result[k] for k in ("covered","feasible","train_passed","a_passed",
                   "b_passed","c_passed","preliminary","ge_b","ge_c","passed","ac_b","ac_c","irregular")},
                matched=matched,correct=correct)


def group(job):
    files, lookup = job
    g = files[0]["group"]
    data = raw(files,lookup)
    out = []
    for tile in [(9*g+j)%32 for j in (0,8,16,24)]:
        block = [np.ascontiguousarray(x[:,:,16*tile:16*(tile+1)]) for x in data]
        off = {i:trains(block[i]) for i in (1,3,5)}
        p = parameters(g,tile)
        out.extend(experiment(block,off,g,tile,p,*case) for case in CASES)
    return out


def totals(rows):
    for name,a,d in CASES:
        part = [r for r in rows if r["model"] == name and float(r["amplitude"]) == a
                and float(r["offset"]) == d]
        yield dict(model=name,amplitude=a,offset=d,attempts=len(part),**{
            k:sum(int(r[k]) for r in part) for k in
            ("covered","feasible","preliminary","passed","irregular","matched","correct")})


if __name__ == "__main__":
    locked()
    seq = inputs.schedule()
    lookup = {r["key"]: r["sha256"] for r in inputs.read(HERE/"manifest.csv")}
    jobs = [(seq[i:i+6],lookup) for i in range(0,len(seq),6)]
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(group,jobs))
    rows = [r for result in out for r in result]
    inputs.save(HERE/"trials.csv",rows)
    inputs.save(HERE/"recovery.csv",list(totals(rows)))
    for r in totals(rows):
        print(r)
