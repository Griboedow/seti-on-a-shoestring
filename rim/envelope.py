"""Bound the first harmonic over positive superpositions of illuminated surfaces."""
from heat import *
from scipy.optimize import linprog

def envelope(z,width,bands,objective):
    # Normalize columns by the net W3 flux. Work in units of each stellar flux.
    base=z[['base_'+s for s in BANDS]].iloc[0].to_numpy(dtype=float)
    q=z[['net_'+s for s in BANDS]].to_numpy(dtype=float)
    u=z[['cos_'+s for s in BANDS]].to_numpy(dtype=float)
    norm=q[:,1:2]/base[1]
    normal=q/(norm*base)
    cosine=u/(norm*base)
    sigma=obs['sigma']
    lo=10**(-.4*(obs['mag']+width*sigma))/base
    hi=10**(-.4*(obs['mag']-width*sigma))/base
    # Test if every component can reach a common fraction of the observed
    # amplitudes. For fixed fraction, the inequalities are linear in area.
    y=pd.read_csv(ROOT.parent/'phase'/'harmonics.csv')
    y=y[(y.source=='LHS1817')&(y.run=='four')].set_index('band')
    goal=y.loc[[2,3,4],'frac'].to_numpy()
    idx=np.array(bands)
    amp=np.array(objective)
    G=np.concatenate([normal[:,idx].T,-normal[:,idx].T])
    Y=np.r_[hi[idx]-1,1-lo[idx]]
    def solve(frac):
        target=frac*goal[amp]
        a=np.vstack([G,(target*normal[:,amp]-cosine[:,amp]).T])
        b=np.r_[Y,-target]
        opt=linprog(np.ones(len(z)),A_ub=a,b_ub=b,bounds=(0,None),method='highs',
                    options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
        if opt.status==2:return None
        if not opt.success:raise RuntimeError(opt.message)
        return opt.x
    start=solve(0)
    if start is None:return dict(feasible=False)
    left,right=0.,16.
    chosen=start
    assert solve(right) is None
    for _ in range(25):
        mid=.5*(left+right)
        trial=solve(mid)
        if trial is None:right=mid
        else:left,chosen=mid,trial
    mean=1+chosen@normal
    ratio=(chosen@cosine)/mean
    assert np.min(ratio[amp]/goal[amp])>=left-2.e-6
    assert (mean[idx]<=hi[idx]+2.e-7).all() and (mean[idx]>=lo[idx]-2.e-7).all()
    active=chosen>1.e-7
    a=z[active]
    scale=chosen/(q[:,1]/base[1])
    sol=dict(feasible=True,fraction=left,n=active.sum(),h_equiv=scale.sum(),
         terms=' '.join(f'{r.mode}-{r.faces}-{r.multiple:.4f}' for r in a.itertuples()),
         weights=' '.join(f'{v:.8f}' for v in scale[active]))
    for j,key in enumerate(BANDS):
        sol['amplitude_'+key]=ratio[j]
        sol['mag_'+key]=-2.5*np.log10(mean[j]*base[j])
    return sol

def main():
    data=pd.read_csv(ROOT/'grid.csv.gz')
    rows=[]
    for mass in MASSES:
        for mode in ['rim','patch']:
            z=data[(data.wd_mass==mass)&(data['mode'].isin([mode,'isotropic']))].copy()
            for width in [1,2,3]:
                for label,bands,objective in [('joint',[0,1,2],[0,1]),('all',[0,1,2],[0,1,2]),
                       ('no_W4',[0,1],[0,1]),('W2',[0,1,2],[0]),('W3',[0,1,2],[1]),('W4',[0,1,2],[2])]:
                    rows.append(dict(wd_mass=mass,mode=mode,width=width,test=label,
                                     **envelope(z,width,bands,objective)))
            print('finished',mass,mode,flush=True)
            pd.DataFrame(rows).to_csv(ROOT/'limits.csv',index=False,float_format='%.11g')
    df=pd.DataFrame(rows)
    print(df.groupby(['mode','width','test']).fraction.max().unstack().round(4).to_string())
    print(df.query("wd_mass==.8 and test=='joint'")[['mode','width','fraction','terms','amplitude_W2','amplitude_W3','mag_W2','mag_W3','mag_W4']].round(5).to_string(index=False))

if __name__=='__main__':main()
