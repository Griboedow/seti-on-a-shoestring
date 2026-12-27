"""Recompute the aggregate decisions offline. With --raw, refit all stars by SVD."""
from measure import HERE, LIGHT, TARGET, META, IDS, HASHES, np, pd, fits, sys, path, hashlib
from scipy.interpolate import BSpline
from scipy.linalg import qr

close = np.testing.assert_allclose
SAMPLES = pd.read_csv(HERE / "samples.csv.gz")
assert SAMPLES.shape[0] == 23*4308


def ranks():
    target = pd.read_csv(HERE / "target.csv")
    controls = pd.read_csv(HERE / "controls.csv")
    stars = pd.read_csv(HERE / "stars.csv")
    for gate in ["matched", "broad"]:
        parts = []
        for j in [0, 1]:
            data = SAMPLES[SAMPLES.side == j].copy()
            ratio = data.energy/data.epic.map(data[data["shift"] == 0].set_index("epic").energy)
            mask = ratio.between(.8, 1.2) if gate == "matched" else ratio >= .6
            parts.append(data[mask].set_index(["epic", "shift"]))
        diff = parts[0].join(parts[1], how="inner", suffixes=("", "_late"))
        diff["score"] -= diff.score_late
        for frame, interval in zip([*parts, diff], ["early", "late", "difference"]):
            d = frame.loc[TARGET]
            row = target[(target.gate == gate) & (target.interval == interval)].iloc[0]
            assert len(d) == row.shifts+1
            q = d.iloc[1:]
            c = d.score.iloc[0]
            close([row.actual, row.q99, row.upper], [c, q.score.quantile(.99), (d.score >= c).mean()])
            if interval == "difference":
                grid = (q.score+q.star_A-q.star_A_late).abs()
                limit = grid.quantile(.99)
                close([row.abs99_A, row.upper_abs_A, row.change_early, row.change_late],
                      [limit, (1+sum(grid >= abs(c)))/len(d), ((q.score+q.star_A).abs() > limit).mean(),
                       ((q.score-q.star_A_late).abs() > limit).mean()])
            else:
                sim = q.score+q.star_A
                close([row.low_A, row.high_A, row.recovery, row.lower_A],
                      [sim.quantile(.01), sim.quantile(.99), (sim > row.q99).mean(), (1+sum(sim <= c))/len(d)])
            for s in stars[(stars.gate == gate) & (stars.interval == interval)].itertuples():
                z = frame.loc[s.epic].score
                close([s.score, s.shifts, s.upper], [z.iloc[0], len(z)-1, (z >= z.iloc[0]).mean()])
            for r in controls[(controls.gate == gate) & (controls.interval == interval)].itertuples():
                ids = [i for i in IDS if i != TARGET and (r.sample == "bright" or META.flat[i] > .8)]
                z = frame.loc[ids, :].copy()
                z = z.groupby(level=1).filter(lambda a: len(a) >= len(ids)/2)
                center = z.score.groupby(level=1).median()
                obs = z.xs(0, level=1).score
                leave = [obs.drop(i).median() for i in ids]
                close([r.observed, r.shifts, r.positive, r.upper, r.min_omit, r.max_omit],
                      [center[0], len(center)-1, sum(obs > 0), (center >= center[0]).mean(), min(leave), max(leave)])
                base = center.drop(index=0).to_numpy()
                for key in ["full", "half", "reverse", "zero"]:
                    trial = z.score if key == "zero" else z.score+z[key]
                    scores = trial.groupby(level=1).median().drop(index=0)
                    majority = (trial > 0).groupby(level=1).mean().drop(index=0) > .5
                    rank = 1+(base[:, None] >= scores.to_numpy()).sum(axis=0)
                    close(getattr(r, key), np.mean((rank <= .01*len(center)) & majority))
                    if key == "full":
                        close(r.full05, scores.quantile(.05))
                assert r.below_full == (r.observed < r.full05 and r.full >= .8 and
                                        max(r.zero, r.reverse) <= .05 and r.shifts >= 200)
    print("All 138 individual ranks, 12 ensemble comparisons and six target tests verified")


def basis(X):
    # Scale the active spline columns, including barely sampled edges.
    # Preserve the original pivoted rank cutoff before reprojecting by SVD.
    r, order = qr(X, mode="r", pivoting=True)
    X = X[:, order[np.abs(r.diagonal()) > abs(r[0, 0])*1.e-11]]
    u, s, _ = np.linalg.svd(X/np.linalg.norm(X, axis=0), full_matrices=False)
    return u


def images():
    with fits.open(path(TARGET)) as hd:
        raw = hd[1].data
        t = raw["TIME"].astype(float)
        dt = hd[1].header["TIMEDEL"]
        j = np.arange(len(raw))
        m = np.isfinite(t)
        t[~m] = j[~m]*dt + np.interp(j[~m], j[m], (t-j*dt)[m])
    h = np.zeros(len(t))
    for e in pd.read_csv(HERE.parents[1] / "smear/events.csv").itertuples():
        a = np.minimum(t+dt/2, e.bkjd+e.duration_hours/48)
        b = np.maximum(t-dt/2, e.bkjd-e.duration_hours/48)
        h += np.maximum(a-b, 0)/dt*e.depth_ppm*1.e-6
    silent = np.convolve(h, np.ones(5), "same") == 0
    shifts = np.array([np.roll(h.reshape(2, -1), j, axis=1).ravel() for j in range(len(h)//2)]).T
    shifts[~silent, 1:] = 0

    for epic in IDS:
        assert hashlib.sha256(path(epic).read_bytes()).hexdigest() == HASHES.sha256[epic]
        with fits.open(path(epic)) as hd:
            raw = hd[1].data
            cols = hd[1].header["1CRV5P"]+np.arange(hd[2].data.shape[1])
            mask = (hd[2].data & 1) != 0
            singles = mask & ~np.isin(cols, [META.column[epic], META.column[epic]+1])
            merged = mask & (cols == META.column[epic]+1)
            y = raw["FLUX"].astype(float)
            wing = np.c_[y[:, singles], y[:, merged].sum(axis=1)]
            ok = (raw["QUALITY"] == 0) & (wing.sum(axis=1) > 0) & np.isfinite(wing).all(axis=1)
            xyz = np.c_[raw["POS_CORR1"], raw["POS_CORR2"], np.arange(len(raw))].astype(float)
            ix = np.flatnonzero(ok & np.isfinite(xyz).all(axis=1) & np.isfinite(raw["TIME"]))
            dates = raw["TIME"][ix].astype(float)
        knots = np.r_[np.repeat(dates[0], 4), np.arange(dates[0]+1, dates[-1]), np.repeat(dates[-1], 4)]
        spline = BSpline(knots, np.eye(len(knots)-4), 3)(dates)
        a, b = xyz[ix, :2].T/.1
        z = dates-dates.mean()
        X = np.c_[spline, a, b, a*a, a*b, b*b, a**3, a*a*b, a*b*b, b**3, a*z, b*z]
        flux = wing[ix].sum(axis=1)
        shape = wing[ix]/flux[:, None]
        fold = ix*8//len(h)
        loss = np.zeros(len(ix))
        G = np.zeros((len(ix), shifts.shape[1]))
        for k in range(8):
            test = fold == k
            train = silent[ix] & ((ix < min(ix[test])-49) | (ix > max(ix[test])+49))
            data = shape-shape[train].mean(axis=0)
            coord = (xyz[ix]-xyz[ix[train]].mean(axis=0))/xyz[ix[train]].std(axis=0)
            features = np.hstack([data, *[data*c[:, None] for c in coord.T]])
            u = basis(X[train])
            y = np.c_[features[train], np.log(flux[train])]
            err = y-u@(u.T@y)
            P, Z = err[:, :-1], err[:, -1]
            S = P.T@P
            v = np.diag(S)
            w = np.linalg.solve(S+np.diag(.01*np.maximum(v, .01*np.median(v))), P.T@Z)
            loss[test] = features[test]@w-np.log(flux[test])
            for sel, jj in [(test, 0), (test & silent[ix], slice(1, None))]:
                mat = basis(X[sel])
                Q = shifts[ix[sel], jj]
                G[sel, jj] = Q-mat@(mat.T@Q)
        for side in [0, 1]:
            ref = SAMPLES[(SAMPLES.epic == epic) & (SAMPLES.side == side)]
            m = (fold//4 == side)
            R = G[m]
            E = (R*R).sum(axis=0)
            assert ref.n.eq(m.sum()).all()
            close(E, ref.energy, rtol=1.e-7, atol=1.e-14)
            keep = E >= .6*E[0]
            score = (loss[m]-loss[m].mean())@R[:, keep]/E[keep]
            close(score, ref.score[keep], atol=2.e-6)
            a, b = np.nonzero(shifts[ix[m]])
            amount = shifts[ix[m][a], b]*.88
            for key, multiplier in [("half", .5), ("full", 1.), ("reverse", -1.)]:
                before = flux[m][a]
                delta = np.log(before)-np.log(before*(1-multiplier*amount))
                trial = np.bincount(b, weights=delta*R[a, b], minlength=len(E))
                close(trial[keep]/E[keep], ref[key][keep], atol=1.e-7)
            if epic == TARGET:
                saved = pd.read_csv(LIGHT / "cadences.csv").loc[m].iloc[a]
                after = saved.wing_fraction-amount*saved.A_fraction
                delta = ((saved.wing_dot-amount*saved.A_dot)/after-saved.wing_dot/saved.wing_fraction
                         + np.log(saved.wing_fraction)-np.log(after))
                trial = np.bincount(b, weights=delta*R[a, b], minlength=len(E))
                close(trial[keep]/E[keep], ref.star_A[keep], atol=1.e-7)
    print("All 23 stamps refit by SVD, every eligible placement and injection checked")


if __name__ == "__main__":
    ranks()
    if "--raw" in sys.argv:
        images()
