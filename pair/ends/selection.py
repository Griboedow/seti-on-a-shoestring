"""Exploratory conditioning on the directly measured summed deficit."""
from paired import HERE, samples, data, project, verify, fits, np, pd
from scipy.ndimage import maximum_filter1d

_, _, file, digest, planet = next(samples())
verify(file,digest)
h, ii, q, y, group = data(file,planet)
with fits.open(file) as hd:
    total = np.nan_to_num(hd[1].data["FLUX"][ii].astype(float)).sum((1,2))
# Keep a fourth column for the shared four-channel projector. Only the first three enter this diagnostic.
y = np.column_stack([y[:,:2], -total/np.median(total), y[:,2]])
y -= y.mean(axis=0)
shift, good, u, rec = project(h, ii, q, y, group)
ok = good.copy()
buffer = maximum_filter1d(h, size=5, mode="wrap")>0
for i,k in enumerate(shift):
    bad = np.unique(group[np.roll(buffer, -k) & (h>0)])
    ok[i,bad] = False
assert not ok[0].any()
seen = u[0,:,2]
paired = (u[0,:,:2] > 0).all(axis=1)
assert paired.sum()==26
records = []
for name, lo, hi in [("unchanged",0,0), ("lower_only",.7,0), ("upper_only",0,.7), ("split",.35,.35)]:
    trial = u[:,:,:3] + rec[:,:,None]*np.array([lo,hi,lo+hi])
    pair = (trial[:,:,:2]>0).all(axis=2)
    cut = ok & (trial[:,:,2]>=.5)
    matched = ok & (abs(trial[:,:,2]-seen)<=.1)
    for j in range(len(seen)):
        row = dict(model=name,event=j+1,observed=seen[j],paired=paired[j])
        for kind,index in [("all",ok),("cut",cut),("matched",matched)]:
            row[kind] = index[:,j].sum()
            row[kind+"_both"] = (index[:,j] & pair[:,j]).sum()
        records.append(row)
df = pd.DataFrame(records)
df.to_csv(HERE/"selection.csv", index=False, float_format="%.10g")
print("Observed with cut", paired[seen>=.5].sum(), (seen>=.5).sum())
for name,r in df.groupby("model"):
    g = r[r.matched>=10]
    print(name, r[["all","all_both","cut","cut_both"]].sum().tolist(),len(g),g.paired.mean(),
          (g.matched_both/g.matched).mean())
assert np.all(ok.sum(axis=0) > 0)
saved = pd.read_csv(HERE / "events.csv").query('name == "HD 139139"')
np.testing.assert_allclose(saved[["lower","upper"]], u[0,:,:2], atol=1e-8)
