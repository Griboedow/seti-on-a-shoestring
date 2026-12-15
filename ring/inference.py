"""Propagate empirical colours and the orbital envelope through an emission test."""
import json
import numpy as np
import pandas as pd
from scipy.special import logsumexp

from inputs import ROOT, photometry
from physical import AU, RS, LS, C, TUNIT, Grains, binary, contributions, net_spectrum

SEED = 1817
Q = np.unique(np.r_[np.geomspace(.55,18,291),1.,1.5,2.,3.,5.])
I = [0,2]


def percentiles(values):
    return np.percentile(values,[16,50,84]).tolist()


def mag(flux):
    return -2.5*np.log10(flux)


def flux(mag):
    return 10**(-.4*mag)


def draws(obs,n):
    return np.random.default_rng(SEED+1).multivariate_normal(np.zeros(3),obs['cov'],n)


def stats_at_radius(obs,b,bb,grains,mode='CB',factor=1.,use_hw=False):
    """Fit W3 for each draw, then measure W2 and W4 prediction discrepancies."""
    base,ratios = contributions(obs,b,bb)
    r = b[{'CB':'hw' if use_hw else 'crit','WD':'s_wd','M':'s_m','point':'crit'}[mode]]*factor
    f,l,t = grains.ensemble(b,r,mode)
    net = net_spectrum(f,ratios)
    n = len(r)
    m = obs['mag'] + (draws(obs,n) if n>1 else np.zeros((1,3)))
    area = (flux(m[:,1])-base[:,1])/net[:,1]
    assert np.all(area>0) and np.all(area*f[:,0]<flux(obs['K']))
    pred = mag(base+net*area[:,None])
    result = dict(radius_au=r,T_min=t.min(axis=1),T_max=t.max(axis=1),
                  area_m2=area*np.pi*RS**2,effective_radius_Rsun=np.sqrt(area),
                  fraction=l*area/(b['lm']+b['lwd']),fraction_K=area*f[:,0]/flux(obs['K']),
                  area_over_aperture=area*(RS/(r*AU))**2,
                  pred_W2=pred[:,0],pred_W4=pred[:,2],delta_W2=pred[:,0]-m[:,0],
                  delta_W4=pred[:,2]-m[:,2],tau_width_0p1=area*(RS/(r*AU))**2/.2)
    if mode=='CB' and grains.beta==0:
        result['PR_yr_10um'] = 4*np.pi*3000*1e-5*C**2*(r*AU)**2 / (3*LS*(b['lm']+b['lwd']))/(365.25*86400)
    return {k:percentiles(x) for k,x in result.items()}


def likelihood(obs,b,bb,grains,mode='CB',q=Q,use_hw=False):
    """Marginal colour likelihood with a common flat prior on true total W3.

    Integrate over its measurement uncertainty using Gauss-Hermite nodes.
    The conditional Gaussian covariance propagates the shared Ks anchor.
    """
    base,ratios = contributions(obs,b,bb)
    cov = obs['cov']
    x,w = np.polynomial.hermite.hermgauss(12)
    eps = x*np.sqrt(2*cov[1,1])
    cond_mu = eps[:,None]*cov[1,I]/cov[1,1]
    cond_cov = cov[np.ix_(I,I)]-np.outer(cov[I,1],cov[1,I])/cov[1,1]
    cinv=np.linalg.inv(cond_cov)
    w3 = flux(obs['mag'][1]+eps)[:,None]-base[:,1]
    logw = np.log(w[:,None]/np.sqrt(np.pi))
    radii = b[{'CB':'hw' if use_hw else 'crit','WD':'s_wd','M':'s_m','point':'crit'}[mode]]
    out = []
    for mult in q:
        r = radii*mult
        f,l,t = grains.ensemble(b,r,mode)
        net = net_spectrum(f,ratios)
        area = w3/net[None,:,1]
        ok = ((area>0)&(area*f[None,:,0] < flux(obs['K']))
              &(area*l[None,:] < (b['lm']+b['lwd'])[None,:]))
        pred = base[None,:,I]+net[None,:,I]*area[:,:,None]
        resid = mag(np.maximum(pred,1e-30))-obs['mag'][I]-cond_mu[:,None,:]
        chi2 = np.einsum('ijk,kl,ijl->ij',resid,cinv,resid)
        single = resid[:,:,1]**2/cond_cov[1,1]
        logp = [logsumexp(np.where(ok,logw-.5*d,-np.inf))-np.log(len(r)) for d in [chi2,single]]
        amp = (flux(obs['mag'][1])-base[:,1])/net[:,1]
        good = (amp>0)&(amp*f[:,0]<flux(obs['K']))&(l*amp<b['lm']+b['lwd'])
        assert good.any()
        out.append((mult,np.median(r),*logp,np.median((l*amp/(b['lm']+b['lwd']))[good]),
                    *np.median(mag((base+net*amp[:,None])[good])[:,I],axis=0)))
    return pd.DataFrame(out,columns=['q','radius_au','logL_all','logL_W34','fraction','W2','W4'])


def describe(df,key='all'):
    x = np.log(df.q.values)
    y = df['logL_'+key].values
    dy = np.exp(y-y.max())
    def integral(a,b):
        xx=np.r_[a,x[(a<x)&(x<b)],b]
        return np.trapezoid(np.interp(xx,x,dy),xx)
    # A prior on the radius scale is required to interpret the interval.
    cdf = np.r_[0,np.cumsum(np.diff(x)*(dy[1:]+dy[:-1])/2)]
    out = dict(q_mode=df.q.iloc[y.argmax()],logL_max=y.max(),logL_edge=np.interp(0,x,y),
               q_16_50_84=np.exp(np.interp([.16,.5,.84],cdf/cdf[-1],x)).tolist(),
               mass_in_20pct=integral(np.log(.8),np.log(1.2))/cdf[-1],
               mass_below_edge=integral(x.min(),0)/cdf[-1])
    for q in [1.,1.5,2.,3.,5.]:
        out[f'relL_q{q:g}']=np.exp(np.interp(np.log(q),x,y)-y.max())
    keep=x>=0
    cdf_stable=cdf[keep]-cdf[keep][0]
    out['q_stable_16_50_84']=np.exp(np.interp([.16,.5,.84],cdf_stable/cdf_stable[-1],x[keep])).tolist()
    out['stable_mass_within_20pct']=integral(0,np.log(1.2))/cdf_stable[-1]
    for q in [2.,5.,10.]:
        out[f'edge_to_mean_stable_1_to_{q:g}']=out['relL_q1']*np.log(q)/integral(0,np.log(q))
    return out


def color_test(obs,bb,b):
    """Invert only W3-W4, allowing draws outside the temperatures in the grid."""
    base,ratios = contributions(obs,b,bb)
    m = obs['mag']+draws(obs,len(b['m']))
    ex = flux(m)-base
    t = np.geomspace(80,2600,1000)
    net = net_spectrum(bb.spectrum(t),ratios)
    color = mag(net[:,1]/net[:,2])
    assert np.all(np.diff(color)<0)
    ok = (ex[:,1]>0)&(ex[:,2]>0)
    c = mag(ex[ok,1]/ex[ok,2])
    temperature = np.interp(c,color[::-1],t[::-1])
    r = (TUNIT/temperature)**2 * np.sqrt((b['lm']+b['lwd'])[ok])
    return dict(nonpositive_excess=1-np.mean(ok),too_hot=np.mean(c<color[-1]),
                too_cold=np.mean(c>color[0]),net_W3_minus_W4=percentiles(c),
                grey_point_T=percentiles(temperature),grey_point_radius=percentiles(r),
                grey_point_q=percentiles(r/b['crit'][ok]))


def coincidence(obs,bb,b):
    """How often would noisy grey belts yield a W3-W4 radius this close?"""
    n = 120000
    base,ratios = contributions(obs,b,bb)
    q = np.geomspace(.55,12.,1501)
    f,_,_=bb.ensemble(b,b['crit']*q)
    net=net_spectrum(f,ratios)
    template = net[:,2]/net[:,1]
    assert np.all(np.diff(template)>0)
    def fit(m):
        e = flux(m)-base
        return np.interp(e[:,2]/e[:,1],template,q)
    observed = fit(obs['mag'][None,:])[0]
    rng = np.random.default_rng(2026)
    u = rng.uniform(size=n)
    eps = rng.multivariate_normal(np.zeros(3),obs['cov'],n)
    result = dict(q_observed=observed,n=n)
    for upper in [1.,2.,5.,10.]:
        true = upper**u
        y = flux(obs['mag'][1])-base[0,1]
        # Hold true total W3 fixed, assign the area required at each radius.
        f4 = base[0,2]+y*np.interp(true,q,template)
        m = np.stack([np.full(n,obs['mag'][0]),np.full(n,obs['mag'][1]),mag(f4)],axis=1)+eps
        test = fit(m)
        delta = obs['expected']-m
        # A local approximation to the pre-existing excess selection.
        selected = (delta[:,1]>=.15)&(delta[:,2]>=3*.11104053314)
        result[f'up_to_{upper:g}'] = dict(selection_rate=selected.mean(),
            inferred_q=percentiles(test),p_within_20pct=(abs(test-1)<.20).mean(),
            p_within_20pct_selected=(abs(test[selected]-1)<.20).mean(),
            p_as_close=(abs(test-1)<=abs(observed-1)).mean(),
            p_as_close_selected=(abs(test[selected]-1)<=abs(observed-1)).mean())
    return result


def plain(obj):
    if isinstance(obj,np.ndarray):
        return obj.tolist()
    if isinstance(obj,np.generic):
        return obj.item()
    raise TypeError(type(obj))


def run():
    obs=photometry()
    bb=Grains()
    modest=Grains(10.,1.)
    small=Grains(2.,1.)
    steep=Grains(2.,2.)
    w4=Grains(w4_factor=1.033)
    b=binary(obs,32768,None)
    representative={str(m):binary(obs,1,m) for m in [.50,.64,1.03,1.11]}
    results={'observations':obs,'binary':{k:percentiles(v) for k,v in b.items()},
             'W34_only':color_test(obs,bb,b),'coincidence':coincidence(obs,bb,representative['0.64'])}
    results['endpoints']={}
    for name,b0 in representative.items():
        one = {k:v.item() for k,v in b0.items()}
        one.update({k:v[1] for k,v in stats_at_radius(obs,b0,bb,bb).items()})
        results['endpoints'][name]=one
    results['W3_predictions']={}
    for key,grain,mode,factor in [('grey',bb,'CB',1.),('grey_1.5',bb,'CB',1.5),('grey_2',bb,'CB',2.),
                                 ('M_star',bb,'M',1.),('WD',bb,'WD',1.),('knee10',modest,'CB',1.),
                                 ('knee2',small,'CB',1.),('knee2_beta2',steep,'CB',1.)]:
        results['W3_predictions'][key]=stats_at_radius(obs,b,bb,grain,mode,factor)
    # The full luminosity-weighted grid uses a smaller, seeded nuisance sample.
    small_b=binary(obs,512,None)
    curves=[]
    results['radius_models']={}
    for name,o,grain,mode,hw,mass in [
          ('grey',obs,bb,'CB',False,None),('point',obs,bb,'point',False,None),
          ('knee10',obs,modest,'CB',False,None),('knee2',obs,small,'CB',False,None),
          ('knee2_beta2',obs,steep,'CB',False,None),
          ('HW99',obs,bb,'CB',True,None),('W4_stretch',obs,w4,'CB',False,None),
          ('independent',photometry(independent=True),bb,'CB',False,None),
          ('match_GK',photometry('GK'),bb,'CB',False,None),
          ('match_MG',photometry('MG'),bb,'CB',False,None),
          ('light_WD',obs,bb,'CB',False,.64),('heavy_WD',obs,bb,'CB',False,1.03)]:
        bv=small_b if mass is None else binary(obs,512,mass)
        grid = Q
        if name=='knee2_beta2':
            grid = np.unique(np.r_[Q[Q>=.8],np.geomspace(18,200,120)])
        if name=='knee2':
            grid = np.unique(np.r_[Q,np.geomspace(18,60,65)])
        df=likelihood(o,bv,w4 if name=='W4_stretch' else bb,grain,mode,q=grid,use_hw=hw)
        df['name']=name
        curves.append(df)
        result={key:describe(df,key) for key in ['all','W34']}
        results['radius_models'][name]=result
        print(name, np.round([result['all'][i] for i in ['q_mode','relL_q1','logL_max']],3),
              np.round(result['all']['q_16_50_84'],3),flush=True)
    for mode in ['WD','M']:
        df = likelihood(obs,small_b,bb,bb,mode,q=[1.])
        df['name']='around_'+mode
        curves.append(df)
        results['W3_predictions']['WD' if mode=='WD' else 'M_star']['logL_all']=float(df.logL_all.iloc[0])
    pd.concat(curves,ignore_index=True).to_csv(ROOT/'curves.csv',index=False,float_format='%.9g')
    (ROOT/'summary.json').write_text(json.dumps(results,default=plain,indent=2,allow_nan=False)+'\n',encoding='utf-8')


if __name__=='__main__':
    run()
