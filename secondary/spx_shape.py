"""Use real control stars to estimate residuals of the profile at two radii."""
import json
import numpy as np
import pandas as pd
from spx_pair import project
from spx_fit import stamp, common, ROOT, OLD, NEIGHBOUR
from spx_score import control
from spx_data import SCR, ID
from stellar import target
from astropy.time import Time


def radii():
    # Use one sky geometry for all stars and both releases. A single-source
    # fit defines the origin, which removes the first-order centroid signal.
    b = common.position(target(),Time(2025.85,format='jyear'))
    return (np.array([OLD,NEIGHBOUR])-b)*[3600*np.cos(np.radians(b[1])),3600]


def diagnose(r,star,geometry):
    p = ROOT.parent/'colour'/'scratch'/(r.key+'.fits') if r.id!=ID else None
    xy,kernel,data,noise,jac,_ = stamp(r,star,p)
    origin = np.array([r.dx,r.dy])
    def profile(delta):
        return common.response(xy,origin+delta,kernel)
    nuisance = [profile(np.zeros(2)),np.ones(len(data)),*xy]
    for h in .001*np.eye(2):
        nuisance.append((profile(h)-profile(-h))/.002)
    a = np.stack(nuisance,axis=1)
    d = project(a,data/noise,noise)
    out = []
    for name,sky in zip(['old','neighbour'],geometry):
        for angle in range(0,360,15):
            c,s = np.cos(np.radians(angle)),np.sin(np.radians(angle))
            move = (sky@np.array([[c,s],[-s,c]]))@np.linalg.inv(jac)
            template = profile(move)*r.flux/noise
            z = project(a,template,noise)
            out.append(dict(id=r.id,key=r.key,release=r.release,det=r.det,position=name,
                            angle=angle,numer=z@d,denom=z@z))
    return out


def run():
    cache = SCR/'shape'
    cache.mkdir(exist_ok=True)
    catalog = pd.read_csv(ROOT.parent/'colour'/'targets.csv',dtype={'id':str}).set_index('id')
    geometry = radii()
    b = target()
    controls = control.data()
    samples = [control.within(control.pool(controls,det),det) for det in [5,6]]
    if (ROOT/'photometry.csv').exists():
        q = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
        samples += [control.within(q[q.accepted],det) for det in [5,6]]
    raw = []
    for r in pd.concat(samples,ignore_index=True).itertuples():
        p = cache/(r.key+'.json')
        if not p.exists():
            obs = diagnose(r,b if r.id==ID else catalog.loc[r.id],geometry)
            p.write_text(json.dumps(obs,default=lambda o:o.item()))
        raw.extend(json.loads(p.read_text()))
    if len(samples)==2:
        print('Cached',len(raw)//48,'comparison stars exposures')
        return
    a = pd.DataFrame(raw)
    rows = []
    for (star,rel,det,loc),g in a.groupby(['id','release','det','position']):
        n = g.key.nunique()
        if n<7:
            continue
        x = g.groupby('angle').numer.sum()/g.groupby('angle').denom.sum()
        ref = x.drop(0)
        rows.append(dict(id=star,release=rel,det=det,position=loc,n=n,ratio=x.loc[0],
                         contrast=x.loc[0]-ref.median(),rank=1+int((ref>=x.loc[0]).sum()),
                         min_other=ref.min(),max_other=ref.max(),median_other=ref.median()))
    t = pd.DataFrame(rows)
    t.to_csv(ROOT/'shape_controls.csv',index=False,float_format='%.9g')
    rows = []
    for r in t[t.id==ID].itertuples():
        g = t[(t.id!=ID)&(t.det==r.det)&(t.position==r.position)]
        rows.append(dict(release=r.release,det=r.det,position=r.position,n=r.n,controls=len(g),
                         ratio=r.ratio,contrast=r.contrast,rank=r.rank,median=g.ratio.median(),
                         higher=int((g.ratio>=r.ratio).sum()),higher_contrast=int((g.contrast>=r.contrast).sum()),
                         higher_in_any_direction=int((g[['ratio','max_other']].max(axis=1)>=r.ratio).sum())))
    tab = pd.DataFrame(rows)
    tab.to_csv(ROOT/'shape_summary.csv',index=False,float_format='%.9g')
    print(tab.round(4).to_string(index=False))


if __name__ == '__main__':
    run()
