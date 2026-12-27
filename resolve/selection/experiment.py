"""Resample individual event positions from fixed total-light selection pools."""
import os
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"

from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"epochs"))
from data import load, EVENTS, study, np, pd
from wing import CACHE, inputs, fits
from scipy.linalg import block_diag
from scipy.sparse import csr_matrix


def fits_data():
    d, X, H = load()
    d["cadence"] = d.cadence.astype(int)
    with fits.open(CACHE/next(inputs())[0]) as hd:
        raw = hd[1].data
        dt = hd[1].header["TIMEDEL"]
        t = raw["TIME"].astype(float)
    i = np.arange(len(t))
    ok = np.isfinite(t)
    t = np.interp(i, i[ok], t[ok]-dt*i[ok])+dt*i
    boxes = []
    for e in EVENTS.itertuples():
        x = t-e.bkjd
        duration = e.duration_hours/48
        a = np.minimum(x+dt/2, duration)-np.maximum(x-dt/2, -duration)
        boxes.append(e.depth_ppm*1.e-6*np.maximum(a, 0)/dt)
    full = np.column_stack(boxes)
    np.testing.assert_allclose(full[d["index"]], H, atol=1.e-13)
    return d, X, full, t


def Q(X, fold):
    return block_diag(*[study.projection(X[fold == k]) for k in np.unique(fold)])


def pools(data, side):
    d, X, full, t = data
    half = d.fold.to_numpy()//4 == side
    q = Q(X[half], d.fold.to_numpy()[half])
    event = np.flatnonzero(full[d["index"][half]].sum(axis=0))
    O = full[d["index"][half]][:, event]
    O -= q@(q.T@O)
    g = O.sum(axis=1)
    E = g@g
    pair = d[["total", "wing"]].to_numpy()
    seen = g@pair[half]/E
    observed = np.linalg.lstsq(O, pair[half]-pair[half].mean(axis=0), rcond=None)[0][:, 0]
    saved = pd.read_csv(HERE.parent/"epochs/events.csv").query('mask=="all"')
    np.testing.assert_allclose(observed, saved.total.iloc[event], atol=1.e-7)
    quiet = half & d.quiet.to_numpy()
    r = d.loc[quiet].reset_index(drop=True)
    q = Q(X[quiet], r.fold.to_numpy())
    rows = np.full(len(t), -1)
    rows[r["index"]] = np.arange(len(r))
    clean = np.convolve(full.sum(axis=1), np.ones(5), "same") == 0
    catalog = []
    for j, k in enumerate(event):
        source = np.flatnonzero(full[:, k])
        depth = full[source, k]
        midpoint = np.argmin(abs(t-EVENTS.bkjd.iloc[k]))
        starts = np.arange(side*2154, (side+1)*2154-len(source)+1)
        locations = starts[:, None]+np.arange(len(source))
        good = ((starts+midpoint-source[0])*8//len(t) == midpoint*8//len(t)) & clean[locations].all(axis=1)
        val = ((rows[locations] >= 0)*depth**2).sum(axis=1)
        starts = starts[good & (val >= .5*(depth@depth))]
        for start in starts:
            catalog.append((k+1, start, start+len(source)-1, O[:, j]@O[:, j], observed[j]))
    c = pd.DataFrame(catalog, columns=["event","start","end","reference","actual"])
    p = np.repeat(np.arange(len(c)), c.end-c.start+1)
    offs = np.arange(len(p)) - np.repeat((c.end-c.start+1).cumsum()-(c.end-c.start+1), c.end-c.start+1)
    cells = rows[c.start.to_numpy()[p]+offs]
    e = c.event.to_numpy()[p]-1
    v = full[np.argmax(full > 0, axis=0)[e]+offs, e]
    use = cells >= 0
    i, j, v = p[use], cells[use], v[use]
    depth = .88*v
    w, s, a, b = [r[k].to_numpy()[j] for k in ("wing_dot","wing_fraction","A_fraction","A_dot")]
    gains = [-np.log1p(-depth), (w-depth*b)/(s-depth*a)-w/s-np.log1p(-depth*a/s)]
    project, diag = [], []
    for values in [v, *gains]:
        z = csr_matrix((values, (i, j)), shape=(len(c), len(r)))
        project.append(z@q)
        diag.append(np.bincount(i, weights=v*values, minlength=len(c)))
    y = pair[quiet] - pair[quiet].mean(axis=0)
    y -= q@(q.T@y)
    num = csr_matrix((v,(i,j)),shape=z.shape)@y
    norm = diag[0] - (project[0]**2).sum(axis=1)
    t0 = num[:, 0]/norm
    plus = (diag[1] - (project[0]*project[1]).sum(axis=1))/norm
    c["total_zero"], c["total_injected"] = t0, t0+plus
    c["energy"] = norm/c.reference
    return c, num, np.column_stack(diag), project, E, seen


def simulate(prep, side, rng):
    c, num, diag, project, E, seen = prep
    table = c[c.energy.between(.7, 1.3)].copy()
    out, pools, samples = [], [], []
    for source in ["zero","injected"]:
        key = "total_"+source
        for mode in ["all","matched","deep"]:
            pool = []
            for e, frame in table.groupby("event"):
                if mode == "matched":
                    frame = frame[(frame[key]-frame.actual).abs() <= .15]
                if mode == "deep":
                    frame = frame[frame[key] >= frame[key].quantile(.9)]
                pools.append(dict(half=side, source=source, mode=mode, event=e, count=len(frame)))
                pool.append(frame.index.to_numpy())
            assert len(pool) == 14
            if min(map(len,pool)) < 10:
                continue
            start = c.start.to_numpy()
            end = c.end.to_numpy()
            chunks, count, attempts = [], 0, 0
            while count < 4096 and attempts < 100000:
                m = min(2048, 100000-attempts)
                draws = np.column_stack([rng.choice(p, m) for p in pool])
                attempts += m
                order = np.take_along_axis(draws, start[draws].argsort(axis=1), axis=1)
                draws = draws[(end[order[:, :-1]] < start[order[:, 1:]]).all(axis=1)]
                if not len(draws):
                    continue
                z = project[0][draws].sum(axis=1)
                energy = diag[draws, 0].sum(axis=1) - (z*z).sum(axis=1)
                good = (energy >= .8*E) & (energy <= 1.2*E)
                chunks.append(draws[good])
                count += good.sum()
            if count < 500:
                continue
            ids = np.vstack(chunks)[:4096]
            # Nonoverlap makes raw cross-products additive. Restore the full
            # nuisance cross-terms after summing each projected schedule.
            z = project[0][ids].sum(axis=1)
            gram = diag[ids].sum(axis=1)
            for k, basis in enumerate(project):
                gram[:, k] -= (z*basis[ids].sum(axis=1)).sum(axis=1)
            base = num[ids].sum(axis=1)
            total = (base[:, 0]+(gram[:, 1] if source == "injected" else 0))/gram[:, 0]
            series = base[:, 1]/gram[:, 0]
            models = [("zero", series)] if source == "zero" else [("column", series), ("A", series+gram[:, 2]/gram[:, 0])]
            trial = pd.DataFrame(start[ids], columns=[str(k) for k in sorted(table.event.unique())])
            trial["half"], trial["source"], trial["mode"] = side, source, mode
            trial["total"] = total
            for label, wing in models:
                trial[label] = wing
                low, med, high = np.quantile(wing, [.01,.5,.99])
                out.append(dict(half=side, mode=mode, model=label, n=len(wing), observed=seen[1],
                                actual_total=seen[0], total=np.median(total), low=low, median=med, high=high,
                                above=sum(wing >= seen[1]), below=sum(wing <= seen[1])))
            samples.append(trial)
    return pd.DataFrame(out), pd.DataFrame(pools), pd.concat(samples), table


if __name__ == "__main__":
    rng = np.random.default_rng(139139)
    data = fits_data()
    result = [simulate(pools(data, i), i, rng) for i in [0,1]]
    for key, items in zip(["results","pools","trials","locations"], zip(*result)):
        frame = pd.concat(items, ignore_index=True)
        if key == "results":
            print(frame.round(4).to_string(index=False))
        if key in ("locations", "trials"):
            frame.to_csv(HERE/(key+".csv.gz"), index=False, float_format="%.10g",
                         compression={"method":"gzip", "mtime":0})
        else:
            frame.to_csv(HERE/(key+".csv"), index=False, float_format="%.10g")
