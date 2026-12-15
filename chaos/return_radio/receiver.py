"""A two-ridge intensity return model. No clock or prespecified generating map."""
from dataclasses import dataclass
import numpy as np
from scipy.signal import find_peaks


@dataclass
class Train:
    t: np.ndarray
    area: np.ndarray


def extract(array):
    z = np.asarray(array, dtype=float)
    ok = np.isfinite(z).all(axis=0) & (z.min(axis=0) >= 0) & (z.max(axis=0) <= 255)
    ok &= ((z == 0) | (z == 255)).mean(0) < .05
    ok &= (z != np.median(z, axis=0)).mean(0) >= .05
    if ok.sum() < 12:
        return None
    p = z[:, ok].mean(axis=1)
    area = p[:-2]+p[1:-1]+p[2:]
    area -= np.median(area)
    sigma = 1.4826*np.median(abs(area))
    if sigma <= 0:
        return None
    ix = find_peaks(area, height=5*sigma, distance=8)[0]
    return Train(ix+1, area[ix])


def trains(x):
    return [extract(win) for win in x]


def valid(scan):
    return [w for w in scan if w is not None]


def prepare(scan):
    count = sum(max(0,len(r.t)-1) for r in scan)
    if count < 48:
        return None
    all_values = np.concatenate([r.area for r in scan])
    lo, hi = np.quantile(all_values, [.02, .98])
    if hi <= lo:
        return None
    return [np.clip((r.area-lo)/(hi-lo), -.2, 1.2) for r in scan]


def paired(parts):
    return np.concatenate([z[:-1] for z in parts]), np.concatenate([z[1:] for z in parts])


def design(x, n):
    index = np.clip(x, 0, 1)*(n-1)
    i = np.minimum(index.astype(int), n-2)
    a = np.zeros((len(x),n))
    a[np.arange(len(x)),i] = 1-(index-i)
    a[np.arange(len(x)),i+1] = index-i
    return a


def posterior(diff, offset, sigma):
    # The two coincident densities at offset zero give the single-ridge model.
    u = diff[:,None]-np.array([-offset,offset])
    q = .475/(np.sqrt(2*np.pi)*sigma)*np.exp(-.5*(u/sigma)**2)
    density = q.sum(axis=1)+.05/1.4
    return q/density[:,None], np.log2(density)


def fit(x, y, knots, split):
    mat = design(x, knots)
    penalty = .01*np.eye(knots)
    def regression(weights, target):
        return np.linalg.solve(mat.T@(weights[:,None]*mat)+penalty, mat.T@target)
    beta = regression(np.ones(len(y)), y)
    residual = y-mat@beta
    offset = float(np.mean(abs(residual))) if split else 0.
    sd = max(.015, float((abs(residual)-offset).std() if split else residual.std()))
    for _ in range(24):
        prob, _ = posterior(y-mat@beta, offset, sd)
        wt = prob.sum(axis=1)
        sign = prob[:,1]-prob[:,0]
        beta = regression(wt, wt*y-sign*offset)
        residual = y-mat@beta
        if split:
            offset = max(0., float(sign@residual)/max(1e-10, wt.sum()))
        mse = np.sum(prob*(residual[:,None]-[-offset, offset])**2)/max(1e-10, wt.sum())
        sd = max(.015, float(np.sqrt(mse)))
    return dict(nodes=beta.tolist(), offset=offset, sigma=sd)


def learn(seq):
    x,y = paired(seq)
    return [fit(x,y,9,True), fit(x,y,9,False), fit(x,y,2,True)]


def score(seq, models):
    if seq is None or models is None:
        return None
    x,y = paired(seq)
    ll = []
    for m in models:
        diff = y-design(x,len(m["nodes"]))@m["nodes"]
        ll.append(float(posterior(diff, m["offset"], m["sigma"])[1].mean()))
    best = models[0]
    knots = np.array(best["nodes"])
    t = np.linspace(0,1,len(knots))
    bend = float(np.mean((knots-np.polyval(np.polyfit(t, knots, 1),t))**2)**.5)
    delta = y-design(x,len(knots))@knots
    upper = delta > 0
    close = abs(abs(delta)-best["offset"]) <= 2*best["sigma"]
    cell = np.clip((4*x).astype(int),0,3)*2+upper
    support = np.bincount(cell[close],minlength=8).reshape(4,2)
    occupied = int((support.min(axis=1) >= 3).sum())
    separation = best["offset"]/best["sigma"]
    gain = ll[0]-max(ll[1:])
    passed = int(gain >= .10 and separation >= 1.5 and bend >= .06 and occupied >= 3)
    return dict(gain=gain, single=ll[0]-ll[1], linear=ll[0]-ll[2], sep=separation,
                bend=bend, bins=occupied, passed=passed)


def gate(row, fit):
    parts = [valid(scan) for scan in row]
    result = {}
    sections = [parts[0][:2], parts[0][2:], *parts[1:]]
    for key, seq in zip(("train","a","off_a","b","off_b","c","off_c"), sections, strict=True):
        data = prepare(seq)
        if key == "train" and fit is None and data is not None:
            fit = learn(data)
        r = score(data, fit)
        result[key+"_pairs"] = sum(max(0, len(w.t)-1) for w in seq)
        result[key+"_usable"] = int(data is not None)
        for k in ("gain", "single", "linear", "sep","bend","bins","passed"):
            result[key+"_"+k] = r[k] if r else ""
    covered = int(all(len(z)>=3 for z in parts))
    feasible = int(covered and all(result[k+"_usable"] for k in ("train", "a", "b", "c")))
    preliminary = int(feasible and all(result[k+"_passed"] for k in ("train","a","b","c"))
                      and not any(result[k+"_passed"] for k in ("off_a","off_b","off_c")))
    return dict(**result, covered=covered, feasible=feasible, preliminary=preliminary), fit


def repetition(scan, fit):
    knots = fit[0]["nodes"]
    total, products = 0., np.zeros(16)
    for s in prepare(valid(scan)):
        if len(s)<3:
            continue
        b = (s[1:] > design(s[:-1], len(knots))@knots).astype(float)
        b -= b.mean()
        total += b@b
        products += [b[j:]@b[:-j] for j in range(1,17)]
    return float(np.max(abs(products))/total) if total > 0 else 1.


def check(row, fit, seed):
    rng = np.random.default_rng(seed)
    record, fit = gate(row, fit)
    count = []
    if record["preliminary"]:
        for i,k in ((2,"b"),(4,"c")):
            seq = prepare(valid(row[i]))
            count.append(sum(score([rng.permutation(v) for v in seq], fit)["gain"] >= record[k+"_gain"]
                             for _ in range(99)))
    record.update(ge_b=count[0] if count else "", ge_c=count[1] if count else "",
                  passed=int(record["preliminary"] and not any(count)))
    ac = [repetition(row[i],fit) for i in (2,4)] if record["passed"] else []
    record.update(ac_b=ac[0] if ac else "", ac_c=ac[1] if ac else "",
                  irregular=int(bool(ac) and max(ac)<.35))
    return record, fit
