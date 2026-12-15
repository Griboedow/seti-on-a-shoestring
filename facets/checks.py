"""Independent 3-D reflection and direct least-squares tests with uneven coverage."""
from model import *

def check():
    rng=np.random.default_rng(283255)
    errors=[];solved=[];sizes=[]
    for p in CAT.itertuples():
        g=Geometry(p)
        if not len(g.index):continue
        sizes.append(len(g.index))
        # Draw from the actual discrete phases, with extra samples around each edge.
        c=rng.choice(g.centers,120)
        phi=np.mod(c+g.half*rng.uniform(-1.5,1.5,len(c)),1.)
        s=np.sin(np.deg2rad(p.incl))
        z=np.cos(np.deg2rad(p.incl))
        def direction(a):
            return np.array([s*np.cos(2*np.pi*a),-s*np.sin(2*np.pi*a),np.full(len(a),z)]).T
        n=direction(phi)
        m=direction(c)-np.array([1.,0.,0.])
        m/=np.linalg.norm(m,axis=1)[:,None]
        area=(n*m).sum(axis=1)
        k=n-2*area[:,None]*m
        impact=np.linalg.norm(k[:,1:],axis=1)*p.aR
        mu=np.sqrt(np.clip(1.-impact**2,0.,1.))
        theory=np.where((k[:,0]>0)&(area>0)&(impact<=1),
            area/(direction(c)*m).sum(axis=1)*(1-.30*(1-mu)-.22*(1-mu)**2),0.)
        errors.extend(abs(g.light(c,phi)-theory))
        n=rng.poisson(5,size=N)
        n[abs((PHI+.25)%.5-.25)<clear(p)/p.pl_orbper]=0
        j=rng.integers(len(g.index))
        shape=g.h[j].toarray().ravel()
        noise=rng.normal(size=N)
        pattern=B@rng.normal(size=9)
        values=np.stack([noise,pattern,pattern+37.5*shape],axis=1)
        fit,support,den=g.solve(n,n[:,None]*values)
        row=fit[g.index[j]]
        if np.isfinite(row).all():
            mat=np.column_stack([B,shape])
            check=np.linalg.lstsq(np.sqrt(n[:,None])*mat,np.sqrt(n[:,None])*values,rcond=None)[0][-1]
            assert np.allclose(row[1:],[0.,37.5],atol=1.e-7)
            solved.append(abs(check-row).max())
    assert max(errors)<1.e-7 and max(solved)<1.e-7
    star=CAT.iloc[0]
    state=raw(star.tic,star.t0)
    geom=Geometry(star)
    j=geom.index[len(geom.index)//3]
    a,n1=evaluate(geom,state,['pdc','sap'])
    b,n2=evaluate(geom,state,['pdc','sap'],pulse=(j,100.))
    assert n1==n2 and np.all(np.isfinite(a[j])) and np.all(np.isfinite(b[j]))
    report=dict(rays=len(errors),max_ray_error=float(max(errors)),solves=len(solved),max_solve_error=float(max(solved)),
         min_centres=int(min(sizes)),max_centres=int(max(sizes)),early_example=star.pl_name,
         early_sector=int(star.t0),early_bin=int(j),injected=100.,pdc_change=float(b[j,0]-a[j,0]),sap_change=float(b[j,1]-a[j,1]))
    print(report)
    import json
    (ROOT/'checks.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':check()
