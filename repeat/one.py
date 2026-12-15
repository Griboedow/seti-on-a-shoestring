"""Score one frozen optical wavelength on a separate set of HARPS observing nights."""
from acquire import *
import stack as st

def planet():
    q=pd.read_csv(DOP/'orbits.csv')
    p=next(q[q.hostname==NAME].itertuples())
    assert p.pl_name=='GJ 1214 b' and abs(st.WAVE[J]-6764.762066679)<1.e-8
    for part in ('early','late'):
        d=pd.read_csv(DOP/'results'/f'GJ_1214_b_{part}.csv')
        assert d.idx.iat[4]==J
    return p

def evaluate():
    q=sequence()
    p=planet()
    m,f,v,rel,sig=st.filtered(p,q)
    assert np.isfinite(m.berv).all() and np.all(np.diff(m.bjd)>0)
    d=st.velocity_stats(p,m,v,rel)
    idx=np.array([J])
    ax=np.arange(J-125,J+126)
    local=pd.DataFrame(dict(index=ax,delta_km_s=ax-J,air_A=st.WAVE[ax]))
    scores={}
    for mode,speed in [('planet',v),('reverse',-v),('stellar',np.zeros_like(v)),('earth',m.berv.values)]:
        flux=st.shift_rows(f,speed,ax)
        local[mode]=st.combine(flux)[0]
        d[mode+'_z']=flux[:,125]
        scores[mode]=float(local[mode].iat[125])
    vals=d.planet_z.values
    pos,n=st.curve(f,v)
    assert abs(pos[J]-scores['planet'])<1.e-5
    draws=st.controls(f,v,idx)[0]
    pw,ps=st.p_rate(pos,pos[J]),st.p_upper(draws,pos[J])
    ok=int(np.isfinite(draws).sum())
    first,last=[float(np.nansum(g)/np.sqrt(max(1,np.isfinite(g).sum()))) for g in np.split(vals,[len(vals)//2])]
    loo=np.array([st.combine(np.delete(vals,i)[:,None])[0][0] for i in range(len(vals))])
    d['without_this_night']=loo
    d['planet_center_A']=st.WAVE[J]*np.exp(v/st.C)
    d['observatory_center_A']=st.WAVE[J]*np.exp((v-m.berv.values)/st.C)
    d.to_csv(ROOT/'contributions.csv',index=False,float_format='%.14g',lineterminator='\n')
    local.to_csv(ROOT/'profile.csv',index=False,float_format='%.14g',lineterminator='\n')
    groups=[]
    for name,g in d.groupby('proposal'):
        z=g.planet_z.dropna()
        groups.append(dict(programme=name,n=len(z),positive=int((z>0).sum()),score=z.sum()/np.sqrt(len(z))))
    pd.DataFrame(groups).to_csv(ROOT/'programmes.csv',index=False,lineterminator='\n')
    success=bool(n[J]>=.70*len(d) and ok>=10000 and max(pw,ps)<.01 and min(first,last)>0 and
                 scores['planet']>max(scores[k] for k in ('reverse','stellar','earth')))
    result=dict(nights=len(d),used=int(n[J]),positive=int((vals>0).sum()),first=first,last=last,
      scores=scores,p_wave=float(pw),p_shuffle=float(ps),shuffles=ok,
      loo_min=float(loo.min()),loo_max=float(loo.max()),passes=success)
    (ROOT/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(result,flush=True)

if __name__=='__main__':evaluate()
