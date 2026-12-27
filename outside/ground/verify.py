"""Cross-check measured gaps and log-flux coefficients without archive access."""
from ground import ROOT, PROJECT, observations, np, pd
from lhs import design

events = pd.read_csv(PROJECT/"smear/events.csv")
hd = observations("hd",234.27559,-19.14292)
raw = hd.hjd.to_numpy()-2454833
gap = [min(abs(raw-e.bkjd))*24-.5*e.duration_hours for e in events.itertuples()]
reported = pd.read_csv(ROOT/"closest.csv")
assert len(hd)==251 and hd.usable.all() and len(events)==28
assert min(gap)>1.6 and max(abs(reported.edge_hours-gap))<.025
assert reported.inside.sum()==0 and np.argmin(gap)==1

lhs = observations("lhs",91.3751525,60.8194011)
x,y,block,_ = design(lhs,0)
assert len(y)==len(lhs)==252 and lhs.usable.all() and len(np.unique(block))==25
# Remove both predictor and response means explicitly instead of fitting intercepts.
def fit(keep):
    z = np.c_[x[keep,:6],y[keep]]
    for year in x[keep,6:].T:
        rows = year>0
        z[rows] -= z[rows].mean(axis=0)
    return np.linalg.lstsq(z[:,:6],z[:,6],rcond=None)[0][:3]


b = np.stack([fit(block!=i) for i in range(-1,25)])
tab = pd.read_csv(ROOT/"waves.csv").query("seconds==0")
assert np.allclose(b[0],tab.log_flux.iloc[:3],atol=1e-8)
assert np.allclose(b[1:].std(axis=0)*np.sqrt(24),tab.block_se.iloc[:3],atol=1e-8)
print("Maximum double cosine in deletions",b[1:,2].max())
print("Omitting brightest epoch",fit(y<y.max()))
print("Brightest HJD",lhs.iloc[y.argmax()].hjd)
print("HD nearest without time correction",min(gap))
print("Checks passed")
