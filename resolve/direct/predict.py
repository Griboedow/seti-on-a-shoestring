"""Out-of-visit predictions and the opposite phases of two frozen W2 clocks."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
METHODS = ["constant","double","orbit","seasonal"]
AMP = .0047


def times():
    c = pd.read_csv(PROJECT/"epoch/fits.csv").query(
        "mode=='joint' and band=='rv' and not elliptic").iloc[0]
    h = pd.read_csv(PROJECT/"floor/target.csv").sort_values("mjd")
    cycles = (h.mjd-(c.epoch-2400000.5))/c.period
    h["bjd"] = c.epoch+(np.rint(cycles-h.phase)+h.phase)*c.period
    assert (h.bjd-2400000.5-h.mjd).abs().max()<.01
    clocks = pd.read_csv(PROJECT/"pair/clock/clocks.csv").query(
        "family=='orbit' or (family=='annual' and offset==-2)")
    freq = 1/c.period-np.array([0.,2./365.25])
    np.testing.assert_allclose(freq,clocks.frequency,rtol=0,atol=1.e-11)
    return h[["scan_id","bjd"]],h.bjd.iloc[0],freq,clocks.peak_rad.values


def dates(start,freq,peaks):
    lo,hi = Time(["2027-01-01","2028-01-01"],scale="tdb").jd
    delta = freq[0]-freq[1]
    phase = (peaks[0]-peaks[1])/(2*np.pi)
    event = start+(np.arange(100)+.5+phase)/delta
    rows = []
    for t in event[(event>=lo)&(event<hi)]:
        n = np.round((t-start)*freq[0]-peaks[0]/(2*np.pi))
        peak = start+(n+peaks[0]/(2*np.pi))/freq[0]
        u = 2*np.pi*(peak-start)*freq-peaks
        x,y = np.cos(u)
        assert abs(x-1)<1e-10 and abs(y+1)<.0001
        assert abs(np.cos(2*np.pi*(t-start)*delta-2*np.pi*phase)+1)<1e-12
        rows.append(dict(opposition_bjd=t,peak_bjd=peak,peak_tdb=Time(peak,format="jd",scale="tdb").iso,
                         orbit=x,seasonal=y,contrast=AMP*(x-y)))
    return rows


def centered(data,visit):
    z = np.eye(visit.max()+1)[visit]
    return data-z@((z.T@data)/z.sum(axis=0)[:,None])


def predict(x,y,visit):
    """Refit the nuisance double wave when an unconstrained amplitude is negative."""
    out = []
    for v in np.unique(visit):
        test = visit==v
        train = ~test
        errors = [(y[test]**2).sum(axis=0)]
        for col in [None,2,3]:
            a = x[:,[0,1] if col is None else [0,1,col]]
            b = np.linalg.pinv(a[train])@y[train]
            sse = ((y[test]-a[test]@b)**2).sum(axis=0)
            if col is not None:
                sse = np.where(b[-1]<0,errors[1],sse)
            errors.append(sse)
        out.append(errors)
    return np.array(out)


def winners(sse):
    a,b,c,d = sse
    return np.array([(c<np.minimum.reduce([a,b,d])),(d<np.minimum.reduce([a,b,c]))])


def main():
    timing,start,freq,peaks = times()
    target = pd.read_csv(ROOT/"target.csv")
    fits,omits,draws = [],[],[]
    for name,radius,key in [("primary",3.5,"surface"),("catalog",3.5,"catalog"),("small",2.,"surface")]:
        d = target[target.filled & (target.radius==radius)].merge(timing,on="scan_id",validate="1:1")
        v,group = np.unique(d.visit,return_inverse=True)
        theta = 2*np.pi*(d.bjd.values[:,None]-start)*freq-peaks
        a = 2*theta[:,0]
        x = centered(np.column_stack([np.cos(a),np.sin(a),np.cos(theta)]),group)
        flux = (d[key]/d.groupby("visit")[key].transform("mean")-1).values[:,None]
        pred = predict(x,flux,group)[:,:,0]
        for j,i in enumerate(v):
            use = group==j
            power = np.sum((x[use,2]-x[use,3])**2)
            fits.append(dict(data=name,visit=i,scans=use.sum(),separation=power,**dict(zip(METHODS,pred[j]))))
        for i in [-1,*v]:
            keep = d.visit.values!=i
            sse = predict(x[keep],flux[keep],group[keep]).sum(axis=0)[:,0]
            one,two = winners(sse)
            omits.append(dict(data=name,omit=i,orbit_win=one,seasonal_win=two,**dict(zip(METHODS,sse))))
            if i==-1:
                np.testing.assert_allclose(pred.sum(axis=0),sse)
        rng = np.random.default_rng(1817)
        random = flux*rng.choice([-1,1],(len(v),4096))[group]
        null = predict(x,random,group).sum(axis=0)
        for k,signal in enumerate(["neither","orbit","seasonal"]):
            sse = null if not k else predict(x,random+AMP*x[:,[k+1]],group).sum(axis=0)
            one,two = winners(sse)
            draws.append(dict(data=name,signal=signal,n=len(one),orbit=one.sum(),
                              seasonal=two.sum(),undecided=(~(one|two)).sum()))
    for filename,rows in [("predictions",fits),("deletions",omits),("recovery",draws),
                          ("opposition",dates(start,freq,peaks))]:
        pd.DataFrame(rows).to_csv(ROOT/(filename+".csv"),index=False,float_format="%.14g")


if __name__=="__main__":
    main()
