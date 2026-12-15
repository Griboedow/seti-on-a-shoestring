"""Diagnose whether transit masking creates bright shoulders on Kepler-27's slopes."""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from coefficients import KIC
from orbit import HERE,SCR,CAT,DIRS,SPLITS,load,weights,survey,terms,write

ROW = DIRS[KIC]
P = CAT.loc[ROW.dst]
COEF = pd.read_csv(HERE/"k27_coefficients.csv")
PRIMARY = "PDCSAP_FLUX"
FIELDS = [PRIMARY,"SAP_FLUX","SAP_BKG","MOM_CENTR1","MOM_CENTR2","POS_CORR1","POS_CORR2"]


def median(y):
    return pd.Series(y).rolling(49,center=True,min_periods=7).median().to_numpy()


def line(y,mask,sigma=None):
    """Moving linear regression in cadence number, with intercept at the center."""
    h = 24 if sigma is None else int(np.ceil(3*sigma))
    x = np.arange(-h,h+1)
    w = np.ones_like(x,dtype=float) if sigma is None else np.exp(-.5*(x/sigma)**2)
    def conv(v,k):
        return np.convolve(v,(w*x**k)[::-1],mode="same")
    f = np.where(mask,y,0.)
    s0,s1,s2 = [conv(mask.astype(float),k) for k in (0,1,2)]
    y0,y1 = conv(f,0),conv(f,1)
    det = s0*s2-s1**2
    ok = det>1.e-5
    if sigma is None:
        ok &= s0>=7
    level = np.divide(s2*y0-s1*y1,det,out=np.full_like(f,np.nan),where=ok)
    slope = np.divide(s0*y1-s1*y0,det,out=np.full_like(f,np.nan),where=ok)
    return level,slope


def exposure_map(q):
    d = COEF[COEF.quarter==q.number]
    coef = np.zeros((4,len(q.t)))
    for i,field in enumerate(["direct","first","second","both"]):
        np.add.at(coef[i],d.index0.to_numpy(),d[field].values)
    return coef


def baseline(q,y,method):
    raw = np.where(q.good,y,np.nan)
    if method=="median":
        return median(raw)
    if method=="local_line":
        return line(y,q.good)[0]
    assert method=="bridged_median"
    available = ((q.fields["SAP_QUALITY"]==0)&np.isfinite(q.fields["SAP_FLUX"])&
                 np.isfinite(q.fields[PRIMARY]))
    holes = (~q.good)&available
    # The original masks remain in force in every numerator and denominator.
    temp = raw.copy()
    temp[holes] = np.interp(q.t[holes],q.t[q.good],y[q.good])
    return median(temp)


def detrend(q,method,ppm=0.):
    y = q.fields[PRIMARY].copy()
    y += weights(q)*np.nanmedian(y[q.good])*ppm*1.e-6
    m = baseline(q,y,method)
    support = np.isfinite(median(np.where(q.good,y,np.nan)))&q.good
    d = np.where(support,y-m,np.nan)
    scale = 1.4826*np.nanmedian(abs(d-np.nanmedian(d)))
    assert np.array_equal(np.isfinite(d),support)
    return np.clip(d/scale,-5,5),scale


def summary(total):
    a,_ = total.finish()
    raw = np.divide(total.num,np.sqrt(total.weight2),out=np.zeros_like(total.num),where=total.weight2>0.)
    return dict(episodes=a["episodes"],weight2=a["weight2"],positive=a["positive"],
         contrast=total.num[0],direct=a["direct"],first=a["first"],second=a["second"],both=a["both"],
         score=raw[0],z_descriptive=(raw[0]-raw[1:].mean())/raw[1:].std(),
         rank_descriptive=(1+np.sum(raw[1:]>=raw[0]-1.e-10))/len(raw))


def reductions(split,quarters):
    for method in ["median","local_line","bridged_median"]:
        for amp in (0.,300.,1000.):
            for omit in ([(),(10,),(15,),(10,15)] if split=="late" and amp==0 and method=="median" else [()]):
                full,direct = survey.Total(),survey.Total()
                for q in quarters:
                    if q.number in omit:
                        continue
                    f,scale = detrend(q,method,amp)
                    if method=="median" and amp==0:
                        assert np.allclose(f,survey.residual(q)[0],equal_nan=True)
                    c = terms(q,ROW,f)
                    w = weights(q)
                    full.add(q,w,c)
                    d = c.copy()
                    d[1:] *= 0.
                    direct.add(q,w,d)
                direct_result = summary(direct)
                yield dict(split=split,method=method,ppm=amp,excluded=",".join(map(str,omit)) or "none",
                       **summary(full),direct_rank=direct_result["rank_descriptive"],
                       direct_z=direct_result["z_descriptive"])


def diagnostics(split,quarters):
    for field in FIELDS:
        total = survey.Total()
        for q in quarters:
            f,_ = survey.residual(q,field)
            total.add(q,weights(q),terms(q,ROW,f))
        yield dict(split=split,field=field,**summary(total))


def smooth(q,sigma):
    """Train only on unmasked samples disjoint from all four sets of weights."""
    used = (exposure_map(q)>0).any(axis=0)
    train = q.good&(~used)
    y = q.fields[PRIMARY]
    f,scale = survey.residual(q)
    level,slope = line(y,train,sigma/survey.CADENCE)
    assert np.isfinite(level[used]).all()
    medt = median(np.where(q.good,q.t,np.nan))
    shift = (q.t-medt)/survey.CADENCE
    test = np.clip((level-median(np.where(q.good,level,np.nan)))/scale,-5.,5.)
    estimate = np.clip(shift*slope/scale,-5.,5.)
    return dict(level=level,scale=scale,resid=f,train=train,test=test,estimate=estimate,shift=shift)


def predicted(split,q,sigma):
    info = smooth(q,sigma)
    d = COEF[COEF.quarter==q.number]
    direct = d[d.direct>0]
    for event,g in d.groupby("episode"):
        i = g.index0.to_numpy()
        d0 = direct[direct.episode==event]
        middle = np.average(d0.bkjd,weights=d0.direct)
        t = (middle-P.koi_time0bk+P.koi_period/2)%P.koi_period-P.koi_period/2
        base = dict(split=split,quarter=q.number,episode=event,sigma_days=sigma,middle_bkjd=middle,
                    c_phase_days=t)
        for label,field in [("actual","resid"),("smooth","test"),("tangent","estimate")]:
            for term in ("direct","contrast"):
                base[label+"_"+term] = g[term].values@info[field][i]
        yield base


def compare_shoulders(split,q):
    # The baselines are trained far from the two shoulders of the same gap.
    y = q.fields[PRIMARY]
    f,scale = survey.residual(q)
    g,_ = detrend(q,"local_line")
    used = (exposure_map(q)>0).any(axis=0)
    x = (q.t-median(np.where(q.good,q.t,np.nan)))
    for period in range(int(np.ceil((q.t.min()-P.koi_time0bk)/P.koi_period)),
                        int(np.floor((q.t.max()-P.koi_time0bk)/P.koi_period))+1):
        center = P.koi_time0bk+period*P.koi_period
        dt = q.t-center
        before,after = [(dt*sign>=.70)&(dt*sign<1.)&q.good&(~used) for sign in (-1,1)]
        if min(before.sum(),after.sum())<6:
            continue
        dy = np.median(y[after])-np.median(y[before])
        time = np.median(q.t[after])-np.median(q.t[before])
        slope = dy/time/scale
        for sign in (-1,1):
            ii = (dt*sign>=.27)&(dt*sign<.51)&np.isfinite(f)
            if ii.sum()<7:
                continue
            yield dict(split=split,quarter=q.number,cycle=period,center_bkjd=center,side=sign,
                       n=ii.sum(),in_contrast=bool(np.any(used[ii])),slope_sigma_day=slope,
                       mask_offset_hour=x[ii].mean()*24,linear_prediction=slope*x[ii].mean(),
                       median_residual=f[ii].mean(),line_residual=g[ii].mean())


def profiles(split,q):
    if q.number not in (5,10,15):
        return
    t0 = {5:529.84,10:968.44,15:1407.06}[q.number]
    tc = P.koi_time0bk+np.rint((t0-P.koi_time0bk)/P.koi_period)*P.koi_period
    take = abs(q.t-tc)<=1.05
    y = q.fields[PRIMARY]
    mask = q.good&take
    zero = np.nanmedian(y[mask])
    f,scale = survey.residual(q)
    info = smooth(q,.4)
    d = dict(split=split,quarter=q.number,t_c=tc,bkjd=q.t[take],hours=(q.t[take]-tc)*24,
              good=q.good[take],weight=weights(q)[take],scale=scale,
              relative_ppm=np.where(q.good,(y/zero-1)*1.e6,np.nan)[take],
              model_ppm=(info["level"][take]/zero-1)*1.e6,
              filtered_smooth=np.where(q.good,info["test"],np.nan)[take],
              bias_hours=info["shift"][take]*survey.CADENCE*24)
    for m in ("median","bridged_median","local_line"):
        d[m+"_base_ppm"] = (baseline(q,y,m)[take]/zero-1)*1.e6
        d[m+"_residual"] = detrend(q,m)[0][take]
    yield pd.DataFrame(d)


def main():
    variants,aux,windows,gaps,profiles_data = [],[],[],[],[]
    for split in SPLITS:
        quarters = load(KIC,split)
        variants.extend(reductions(split,quarters))
        aux.extend(diagnostics(split,quarters))
        for q in quarters:
            for sigma in [.25,.4,.6]:
                windows.extend(predicted(split,q,sigma))
            gaps.extend(compare_shoulders(split,q))
            profiles_data.extend(profiles(split,q))
    for label,rows in [("reductions",variants),("diagnostics",aux),("trend",windows),("shoulders",gaps)]:
        write(pd.DataFrame(rows),"k27_"+label+".csv")
    write(pd.concat(profiles_data),"k27_profiles.csv")
    print(pd.DataFrame(variants).query('split=="late"').round(4).to_string(index=False))
    print(pd.DataFrame(windows).groupby(["split","sigma_days"]).sum(numeric_only=True).iloc[:,-6:].round(3))
    d = pd.DataFrame(gaps).query("not in_contrast")
    for field in ["median_residual","line_residual"]:
        print("Independent shoulders",len(d),field,spearmanr(d.linear_prediction,d[field]).statistic)


if __name__=="__main__":
    main()
