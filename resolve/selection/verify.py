"""Reassemble and reproject the saved schedules directly from their cadences."""
from experiment import HERE, fits_data, np, pd, study
from scipy.linalg import block_diag

d, X, H, times = fits_data()
T = pd.read_csv(HERE/"trials.csv.gz")
P = pd.read_csv(HERE/"pools.csv")
R = pd.read_csv(HERE/"results.csv")
L = pd.read_csv(HERE/"locations.csv.gz")
close = np.testing.assert_allclose
assert np.all(L.energy.between(.7,1.3))
for rec in P.itertuples():
    loc = L[L.event == rec.event]
    val = loc["total_"+rec.source]
    if rec.mode == "matched":
        loc = loc[(val-loc.actual).abs() <= .15]
    if rec.mode == "deep":
        loc = loc[val >= val.quantile(.9)]
    assert len(loc) == rec.count
    trial = T[(T.half == rec.half) & (T.source == rec.source) & (T["mode"] == rec.mode)]
    assert trial[str(rec.event)].isin(loc.start).all()

for rec in R.itertuples():
    trial = T[(T.half == rec.half) & (T["mode"] == rec.mode) & T[rec.model].notna()]
    w = trial[rec.model]
    assert len(w) == rec.n and (w >= rec.observed).sum() == rec.above and (w <= rec.observed).sum() == rec.below
    close([w.quantile(.01), w.median(), w.quantile(.99), trial.total.median()],
          [rec.low, rec.median, rec.high, rec.total])

for half in [0,1]:
    used = (d.fold.to_numpy()//4 == half) & d.quiet.to_numpy()
    idx = np.flatnonzero(used)
    rows = d.loc[used, "index"].to_numpy()
    cols = np.arange(half*14, (half+1)*14)
    block = [study.projection(X[used & (d.fold.to_numpy() == k)]) for k in range(half*4,half*4+4)]
    q = block_diag(*block)
    base = pd.read_csv(HERE.parent/"epochs/coverage.csv").energy.iloc[half]
    wing, total, f, u, a, b = [d[k].to_numpy()[idx, None] for k in
            ["wing","total","wing_fraction","wing_dot","A_fraction","A_dot"]]
    quiet = np.convolve(H.sum(axis=1), np.ones(5), "same") == 0
    sample = T[T.half == half]
    for start in range(0,len(sample),256):
        group = sample.iloc[start:start+256]
        mat = np.zeros((len(H), len(group)))
        for j in cols:
            v = H[H[:, j] > 0, j]
            sites = group[str(j+1)].to_numpy(int)
            assert np.all(sites//2154 == half)
            off = np.arange(len(v))[:, None]+sites
            assert np.all(quiet[off]) and np.all(mat[off,np.arange(len(group))] == 0)
            mat[off,np.arange(len(group))] = v[:, None]
        m = mat[rows]
        proj = m-q@(q.T@m)
        norm = (proj*proj).sum(axis=0)
        assert np.all((norm >= .8*base)&(norm <= 1.2*base))
        def score(y):
            return (proj*y).sum(axis=0)/norm
        dep = .88*m*(group.source == "injected").to_numpy()[None,:]
        close(score(total-np.log(1-dep)), group.total, atol=1.e-7)
        close(score(wing), group.column.fillna(group.zero), atol=1.e-7)
        changed = wing+(u-dep*b)/(f-dep*a)-u/f+np.log(f)-np.log(f-dep*a)
        injected = group.A.notna().to_numpy()
        close(score(changed)[injected], group.A[injected], atol=1.e-7)
print("All pools, selections, event overlaps, projected energies, total and wing scores verified",len(T))
