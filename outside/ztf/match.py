"""Offline cross-match from image start times, light curves and 289 later W2 scans."""
from coverage import ROOT,W,POS,position,pd,np

K = np.log(10)/2.5


def match(label,images):
    d = pd.read_csv(ROOT/"measurements.csv")
    d = d[d.object==label].copy()
    a,b = position(label,d.mjd)
    d["sep"] = 3600*np.hypot((d.ra-a)*np.cos(np.deg2rad(b)),d.dec-b)
    d = d[d.sep<=1.5].sort_values("sep").drop_duplicates("filefracday")
    d["clean"] = (d.catflags==0)&(d.chi<=4)&(d.magerr>0)&(d.magerr<.1)&np.isfinite(d.mag)
    d = d.rename(columns={"mjd":"reported_mjd","ra":"measured_ra","dec":"measured_dec"})
    d = images.merge(d,on="filefracday").sort_values("mjd")
    assert np.max(abs((d.mjd-d.reported_mjd)*86400-d.exptime/2))<.01
    return d


def count(label,d):
    delta = (d.mjd.to_numpy()[:,None]-W.mjd.to_numpy())*1440
    i = np.abs(delta).argmin(axis=0)
    minutes = delta[i,np.arange(len(i))]
    out = pd.DataFrame(dict(selection=label,scan=W.scan_id,minutes=minutes,
                   filefracday=d.filefracday.to_numpy()[i]))
    print(label,len(d),d.mjd.min(),d.mjd.max())
    for limit in [15,60,1440]:
        n = np.abs(delta)<=limit
        print(limit,n.any(axis=0).sum(),"scans",n.any(axis=1).sum(),"images")
    return out


def describe(label,clean):
    rows = []
    for e in clean[clean.minutes.abs()<=15].itertuples():
        base = clean[(clean.oid==e.oid)&(abs(clean.mjd-e.mjd).between(1,90))]
        y = -K*base.mag
        offset = -K*e.mag-y.median()
        scatter = 1.4826*np.median(np.abs(y-y.median()))
        rows.append((label,e.filefracday,e.scan,e.minutes,e.mag,e.magerr,
                     len(base),offset,scatter,max(scatter,K*e.magerr)))
    return rows


if __name__=="__main__":
    images = pd.read_csv(ROOT/"images.csv",dtype={"scan":str})
    delta = (images.mjd.to_numpy()[:,None]-W.mjd.to_numpy())*1440
    assert np.max(abs(np.min(abs(delta),axis=1)-images.minutes.abs()))<1e-5
    frames = pd.read_csv(ROOT.parents[1]/"phase/neowise.csv").query(
        "source=='LHS1817' and band==2")
    frames = frames[frames.scan_id.isin(W.scan_id)]
    assert frames.scan_id.nunique()==len(W)
    seconds = (frames.mjd.to_numpy()-images.mjd.to_numpy()[:,None])*86400
    gap = abs(seconds)-(images.exptime.to_numpy()[:,None]+7.7)/2
    print("Nearest shutter gap in seconds",gap.min())
    for i,j in zip(*np.where(abs(seconds)<900)):
        print(frames.scan_id.iloc[j],frames.frame_num.iloc[j],seconds[i,j]/60,gap[i,j])
    assert 323<gap.min()<324
    scans = [count("images",images)]
    contrasts = []
    for label in POS:
        d=match(label,images)
        print(d.groupby("filtercode").agg({"mjd":"size","mag":"median","sep":"median","clean":"sum"}))
        clean=d[d.clean]
        scans.extend([count(label,d),count(label+"_clean",clean)])
        contrasts.extend(describe(label,clean))
    summary = pd.DataFrame(contrasts,columns=
        "object filefracday scan minutes mag magerr baseline log_shift mad scale".split())
    print(summary.to_string(index=False))
    summary.to_csv(ROOT/"encounters.csv",index=False,float_format="%.8f")
    pd.concat(scans).to_csv(ROOT/"nearest.csv",index=False,float_format="%.6f")
