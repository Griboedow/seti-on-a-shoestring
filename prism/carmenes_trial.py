"""Test the fixed K2-18 b clock after the independent wavelength checks."""
from carmenes_grid import *

def run():
    assert json.loads(cs.LOCK.read_text())==cs.fingerprints()
    m=pd.read_csv(ROOT/'carmenes_selection.csv')
    m=m[m.accepted].reset_index(drop=True)
    m['dp_id']=m.file
    assert len(m)==63 and m.night.is_unique
    with np.load(SCR/'carmenes_grid.npz') as data:
        y=data['y']
        assert len(y)==len(m)
        diagnostic(m,{k:data[k] for k in GRIDS})
        registration(y)
    p=pd.read_csv(ROOT.parent/'doppler'/'orbits.csv')
    planet=next(r for r in p.itertuples() if r.pl_name=='K2-18 b')
    x=next(r for r in pd.read_csv(ROOT/'predictions.csv').itertuples() if r.planet==planet.pl_name)
    assert x.q==51073 and abs(x.phi+.20765466577899103)<1.e-12
    rows=[]
    for split,ix in zip(['all','early','late'],[np.arange(len(m)),*np.array_split(np.arange(len(m)),2)]):
        d,n=confirm.trial(x,planet,y[ix],m.iloc[ix].reset_index(drop=True),0.,411935,split)
        if split=='all':n.to_csv(ROOT/'carmenes_nightly.csv',index=False)
        rows.append(d)
        print(datetime.now(timezone.utc),split,d['minimum'],d['adjusted_3'],d['passed'],flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'carmenes_checked.csv',index=False)
    injected=[]
    for amp in [.0001,.0003,.0005,.001,.002,.003,.005,.01,.03]:
        d,_=confirm.trial(x,planet,y,m,amp,411935)
        injected.append(d)
        print(datetime.now(timezone.utc),amp,d['minimum'],d['adjusted_3'],d['passed'],flush=True)
    pd.DataFrame(injected).to_csv(ROOT/'carmenes_injections.csv',index=False)

if __name__=='__main__':
    import json
    run()
