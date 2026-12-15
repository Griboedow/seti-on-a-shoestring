"""Choose coverage without looking at fluxes, then reuse the original image fits."""
from pathlib import Path
import sys,time,csv,hashlib
import numpy as np,pandas as pd,requests
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'edge'))
import observe

def save(q,name):
    q.to_csv(ROOT/name,index=False,lineterminator='\n')

def query(session,t,rel):
    path=SCR/(str(t.id)+'_'+rel+'.csv')
    if not path.exists():
        req=dict(COLLECTION='spherex_'+rel,POS=f'circle {t.ra25:.8f} {t.dec25:.8f} 0.00002',
                 RESPONSEFORMAT='CSV')
        for j in range(5):
            try:
                time.sleep(3.+20*j)
                r=session.get(observe.collect.URL,params=req,timeout=(20,125))
                r.raise_for_status()
                if not r.content.startswith(b's_ra,'):raise ValueError(r.content[:90])
                path.write_bytes(r.content)
                break
            except (requests.RequestException,ValueError):
                if j==4:raise
    obs={}
    with path.open(encoding='utf-8') as f:
        for x in csv.DictReader(f):
            if not x['energy_bandpassname'].endswith('6'):continue
            u=x['access_url']
            assert u.startswith('https://irsa.ipac.caltech.edu/ibe/data/spherex/'+rel+'/level2/'),u[:110]
            obs[x['obs_id']]=dict(id=t.id,release=rel,det=6,obs_id=x['obs_id'],mjd=float(x['t_min']),url=u)
    return sorted(obs.values(),key=lambda z:z['mjd']),hashlib.sha256(path.read_bytes()).hexdigest()

def select():
    d=pd.read_csv(ROOT/'ranked.csv',dtype={'id':str})
    assert d.id.is_unique and d.distance.is_monotonic_increasing
    s=observe.collect.session()
    checks=[]
    chosen=[]
    for t in d.itertuples():
        a,ka=query(s,t,'dr1')
        b,kb=query(s,t,'qr3')
        assert not {x['obs_id'] for x in a}.intersection(x['obs_id'] for x in b)
        use=min(len(a),len(b))>=12
        checks.append(dict(id=t.id,dr1=len(a),qr3=len(b),selected=use,hash_dr1=ka,hash_qr3=kb))
        if use:
            for v in [a,b]:
                for j in np.rint(np.linspace(0,len(v)-1,min(len(v),22))).astype(int):
                    chosen.append(dict(**v[j],key=f'm5_{len(chosen):04d}'))
        print(observe.collect.now(),len(checks),sum(r['selected'] for r in checks),len(chosen),flush=True)
        if sum(r['selected'] for r in checks)==32:break
    raw=pd.DataFrame(chosen)
    assert not raw.duplicated(['id','obs_id']).any()
    save(pd.DataFrame(checks),'coverage.csv')
    save(d[d.id.isin(raw.id)],'targets.csv')
    save(raw,'selection.csv')

def run():
    assert (ROOT/'selection.csv').exists()
    observe.ROOT=ROOT
    observe.collect.SCR=observe.SCR=SCR
    observe.stars=pd.read_csv(ROOT/'targets.csv',dtype={'id':str}).set_index('id')
    observe.main()
if __name__=='__main__':
    if '--plan' in sys.argv:select()
    else:run()
