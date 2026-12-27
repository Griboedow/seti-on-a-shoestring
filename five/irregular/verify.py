"""Audit the main measurement without cyclic FFTs and count independent hosts."""
from study import HERE, CACHE, TARGET, fits, np, pd, load, inputs, verify
from scipy.linalg import orth

filename, digest, _ = next(inputs())
path = CACHE / filename
verify(path, digest)
main = pd.read_csv(HERE / "summary.csv")
record = main.iloc[0]
h, ii, x, y, response, _, _ = load(path, None, None)
assert record["name"] == TARGET and len(ii) == record.n
assert (record.col, record.first_row) == (550, 229)
assert len(main) == 13 and not main.eligible.iloc[1:].any()
assert len(np.unique(ii)) == len(ii) and np.isfinite(y).all()

# Rebuild the calibrated and raw row sums and use one joint least-squares fit.
with fits.open(path) as hd:
    hdr = hd[1].header
    col = 550 - int(hdr["1CRV5P"])
    start = 229 - int(hdr["2CRV5P"])
    cal = np.nan_to_num(hd[1].data["FLUX"][ii].astype(float))
    raw = np.maximum(0, hd[1].data["RAW_CNTS"][ii].astype(float))
    assert np.all(np.diff(hd[1].data["CADENCENO"]) == 1)


def measure(pixels, take):
    t = pixels.sum((1, 2))
    z = -np.column_stack([t, pixels[:, :, col]]) / np.median(t)
    design = np.column_stack([h[ii], x])[take]
    return np.linalg.lstsq(design, z[take], rcond=1e-11)[0][0]


by_row = pd.read_csv(HERE / "rows.csv").query('name == @TARGET')
a, *parts = measure(cal, slice(None))
np.testing.assert_allclose(parts, by_row.depth_in_total_units, atol=1e-7)
np.testing.assert_allclose([a, sum(parts[start:start+3])/record.share], [record.A, record.B], atol=1e-7)
ra, *rp = measure(raw, slice(None))
np.testing.assert_allclose([ra, sum(rp[start:start+3])/record.raw_share], [record.raw_A, record.raw_B], atol=1e-7)
print("Core share of direct deficit, calibrated and raw", sum(parts[start:start+3])/a,
      sum(rp[start:start+3])/ra)
print("Two prominent rows, calibrated and raw", (parts[3]+parts[9])/a, (rp[3]+rp[9])/ra)
for half, value in [(ii < len(h)//2, record.early), (ii >= len(h)//2, record.late)]:
    ah, *ph = measure(cal, half)
    np.testing.assert_allclose(ah-sum(ph[start:start+3])/record.share, value, atol=1e-7)

# Shift each box train explicitly, using an SVD basis for nuisance projection.
q = orth(x, rcond=1e-11)
score = []
for k in range(0, len(h), 128):
    shift = np.arange(k, min(k+128, len(h)))
    trial = h[(ii[:, None]-shift) % len(h)]
    assert np.all((trial**2).sum(axis=0) >= .5 * (h[ii]**2).sum())
    resid = trial - q @ (q.T @ trial)
    score.append((resid / np.linalg.norm(resid, axis=0)).T @ (y[:, :2]-y[:, :2].mean(axis=0)))
d, b = np.vstack(score).T
assert len(d) == record.shifts
assert (d >= d[0]).sum() == (d-b >= d[0]-b[0]).sum() == 1

trials = pd.read_csv(HERE / "trials.csv").query('name == @TARGET')
assert len(trials) == 256
# Refit a subset after modifying the measured projection inputs explicitly.
for r in trials.iloc[::16].itertuples():
    shifted = np.roll(h, r.shift)[ii]
    loss = shifted*a
    signals = y[:, [0,1,1]] + np.column_stack([loss, loss*response, np.zeros(len(ii))])
    recovered = np.linalg.lstsq(np.column_stack([shifted, x]), signals, rcond=1e-11)[0][0]
    np.testing.assert_allclose(recovered, [r.A, r.uniform_B, r.outside_B], atol=1e-7)
assert trials.outside_flag.sum() == 256 and trials.uniform_flag.sum() == 0

extra = pd.read_csv(HERE / "extra_controls.csv")
assert len(extra) == 22
eligible = extra[(extra.uniform_hits <= 12) & (extra.outside_hits >= 205) &
                 (extra.overlap >= 12) & (extra.rank_A <= .01) & (extra.flatness >= .8)]
assert len(eligible) == 16 and eligible.name.nunique() == 6
assert (eligible.B < .5*eligible.A).all() and (eligible.rank_difference <= .01).all()
matched = eligible[(eligible.hd_uniform <= 12) & (eligible.hd_outside >= 205)]
assert len(matched) == 9 and matched.name.nunique() == 3
print("Direct regression, 4,308 shifts, injection spot checks and host counts verified.")
