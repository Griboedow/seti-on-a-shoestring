"""Compare the frame covering the CCD sequence with both flanking medians."""
from images import ROOT,SCR,np,pd,save,item,verify
Y,X = np.indices((21,21))

def mad(y):
    return 1.4826*np.median(np.abs(y-np.median(y)))

def aperture(a,j,added=0.):
    if a['quality'][j]!=0 or not np.isfinite(a['x'][j]+a['y'][j]):
        return None
    x,y = X-a['x'][j],Y-a['y'][j]
    f = a['flux'][j].astype(float)
    if added:
        kernel = np.exp(-.5*(x*x+y*y)/.9**2)
        f += added*kernel/kernel.sum()
    bad = a['mask'][j]
    steps = (np.arange(8)+.5)/8-.5
    ap = np.mean([(x+u)**2+(y+v)**2<=2.5**2 for u in steps for v in steps],axis=0)
    if (bad & (ap>0)).any():
        return None
    ann = (x*x+y*y>=25)&(x*x+y*y<=81)&~bad
    if ann.sum()<90:
        return None
    sky = np.median(f[ann])
    flux = np.sum(ap[~bad]*(f[~bad]-sky))
    var = np.sum((ap[~bad]*a['err'][j][~bad])**2)
    var += (1.253*ap.sum()*mad(f[ann]))**2/ann.sum()
    return float(flux),float(np.sqrt(var))

def analyze(r,a):
    valid = (a['start'][6]+2/86400. <= r.tdb+r.lo_sec/86400. and
             a['end'][6]-2/86400. >= r.tdb+r.hi_sec/86400.)
    if not valid:
        return dict(reason='timing')
    readings = [aperture(a,j) if abs(a['time'][j]-a['time'][6])<=3.5/24. else None for j in range(13)]
    if readings[6] is None:
        return dict(reason='central mask')
    f,err = readings[6]
    sides = [np.array([v[0] for v in flank if v is not None]) for flank in (readings[:6],readings[7:])]
    n = min(map(len,sides))
    if n<4:
        return dict(reason='baseline')
    left,right = map(np.median,sides)
    residual = np.concatenate([v-np.median(v) for v in sides])
    noise = max(err,mad(residual))*np.sqrt(1+np.pi/(2.*n))
    assert np.isfinite(noise) and noise>0
    low,high = (f-max(left,right))/noise,(f-min(left,right))/noise
    predicted = r.forecast/noise
    fake = [(aperture(a,6,2*r.forecast*level)[0]-max(left,right))/noise for level in (1,5,20)]
    return dict(reason='ok',before=left,after=right,central=f,noise=noise,
                predicted=predicted,low=low,high=high,visible=low>=5,testable=predicted>=5,
                missing=predicted>=5 and predicted-high>=5 and fake[0]>=5,
                injected=fake[0],injected5=fake[1],injected20=fake[2])

def run():
    verify()
    files = pd.read_csv(ROOT/'images.csv',keep_default_na=False)
    rows = []
    for r in pd.read_csv(ROOT/'predictions.csv').itertuples():
        a = item(r)
        check = files[(files.source_id==r.source_id)&(files.event==r.event)]
        assert check.sha256.tolist()==a['sha256'].tolist()
        rows.append(dict(source_id=r.source_id,event=r.event,**analyze(r,a)))
    d = pd.DataFrame(rows)
    print(d.reason.value_counts())
    usable = d[d.reason=='ok']
    print(usable[['testable','visible','missing']].sum())
    print('recovered',(usable[['injected','injected5','injected20']]>=5).sum())
    print(usable.nlargest(4,'predicted')[['source_id','predicted','low','high']].to_string(index=False))
    save(d,'validation.csv')
    verify()

if __name__ == '__main__':
    run()
