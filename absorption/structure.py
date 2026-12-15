"""Explore how much of the SpeX difference follows multiple CO band heads."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from mearth import plan,spectrum
from carbon import lines,strongest,erase
from sampling import ROOT,raw,fid,convolve,d6_data,d6_ratio,RELEASES,d3_metadata,d3_ratio


def project(x,y,shape,degree):
    # Positive coefficient means deeper lines. Fit only the structure left
    # after removing an independent log continuum of the specified degree.
    basis = np.vander((x-2.33)/.1,degree+1)
    m = np.column_stack([basis,y,shape])
    residual = m-basis@np.linalg.lstsq(basis,m,rcond=None)[0]
    d,t = residual[:,-2],residual[:,-1]
    return (d@t)/(t@t),np.corrcoef(d,t)[0,1]


def sodium(s):
    # Independent integration of the 2.2 micron doublet in Newton Table 4.
    w,flux = s['wave'],s['fnu']/s['wave']**2
    left = (w>=2.1930)&(w<=2.1970)
    right = (w>=2.2140)&(w<=2.2200)
    x = np.linspace(2.2040,2.2110,101)
    continuum = np.interp(x,[np.median(w[left]),np.median(w[right])],
                          [np.median(flux[left]),np.median(flux[right])])
    return 1.e4*np.trapezoid(1-np.interp(x,w,flux)/continuum,x)


def trends(q,t):
    peers = q.iloc[1:]
    good = ((t.name==t.file_object)&(t.propagated_arcsec<5.)).to_numpy()[1:]
    tests = []
    for label,subset in [('all',peers),('strict',peers[good]),('omit_strongest',peers[peers.Na_A<8.])]:
        for proxy in ['Na_A','Na_remeasured_A']:
            x = subset[proxy].to_numpy()
            for name in ['coefficient','head','d3']:
                y = subset[name].to_numpy()
                a,b = np.polyfit(x,y,1)
                pred = a*q[proxy].iloc[0]+b
                diff = q[name].iloc[0]-pred
                errors = []
                for i in range(len(x)):
                    k,m = np.polyfit(np.delete(x,i),np.delete(y,i),1)
                    errors.append(y[i]-(k*x[i]+m))
                tests.append(dict(subset=label,proxy=proxy,metric=name,n=len(x),spearman=spearmanr(x,y).statistic,
                                  slope=a,intercept=b,target=q[name].iloc[0],predicted=pred,residual=diff,
                                  cv_rms=np.sqrt(np.mean(np.square(errors))),cv_larger=sum(abs(np.array(errors))>=abs(diff))))
    a = pd.DataFrame(tests)
    a.to_csv(ROOT/'sodium.csv',index=False,float_format='%.9g')
    print(a[a.proxy=='Na_A'].round(5).to_string(index=False))


def shift_check(x,v,template,na):
    """Assess whether the sodium-linked changes line up with the CO template."""
    peers = v[1:]
    slope = np.polyfit(na[1:],peers,1)[0]
    keep = (x>2.286)&(x<2.383)
    rows = []
    for speed in np.arange(-1800.,1801.,25.):
        trial = np.interp(x[keep]/(1.+speed/299792.458),x,template)
        p,r = project(x[keep],v[0,keep],trial,2)
        a,b = project(x[keep],slope[keep],trial,2)
        rows.append(dict(shift_kms=speed,coefficient=p,correlation=r,
                         Na_coefficient=a,Na_correlation=b))
    out = pd.DataFrame(rows)
    print(out.loc[[out.correlation.idxmax(),out.Na_correlation.idxmax(),72]].round(5))
    out.to_csv(ROOT/'shift_check.csv',index=False,float_format='%.8g')


def run():
    q = plan()
    t = pd.read_csv(ROOT/'mearth.csv')
    assert (t.name==q.short).all()
    x = np.arange(2.27,2.401,.00050)
    names = q.short.to_numpy()
    y,sodium_ew = [],[]
    for r in q.itertuples():
        s,h = spectrum(r)
        sodium_ew.append(sodium(s))
        ok = (s['wave']>=2.26)&(s['wave']<=2.41)&(s['snr']>4)
        w = s['wave'][ok]
        assert w.min()<x.min() and w.max()>x.max()
        val = np.log(np.interp(x,w,s['fnu'][ok])*x*x)
        y.append(val-np.median(val))
    y = np.stack(y)
    v = np.stack([yi-np.median(np.delete(y,i,axis=0),axis=0) for i,yi in enumerate(y)])
    a,_ = d6_data()
    b = d3_metadata()
    model = raw(fid('ACES'))
    points = pd.DataFrame(dict(wave=x,bandwidth=x/2000))
    base = convolve(model,points)[0]
    orig = convolve(model,a)[0]
    orig3 = convolve(model,b)[0]
    data = lines()
    near,far = strongest(data,2),strongest(data,1)
    combined = np.r_[near.wave,far.wave]
    rows = []
    records = pd.DataFrame(dict(name=names,Na_A=pd.to_numeric(q.EWNa),Na_remeasured_A=sodium_ew,Ca_A=pd.to_numeric(q.EWCa),
               water=pd.to_numeric(q['H2O-K2']),head=t['head'],d3=t.d3_dr1,FeH_Na=pd.to_numeric(q['[Fe/H]'])))
    # Wavelengths of the blue edges of the R branches, derived from Li 2015.
    for j in range(4):
        x0 = near[near.vlow==j].wave.min()
        cont = (x>x0-.0135)&(x<x0-.0035)
        head = (x>x0+.0035)&(x<x0+.0165)
        records['depth_'+str(j+2)] = 1.-np.exp(np.median(y[:,head],axis=1)-np.median(y[:,cont],axis=1))
    for radius in [6,12,18]:
        rep,mask = erase(model,combined,radius,0)
        template = np.log(base/convolve(rep,points)[0])
        diff = orig-convolve(rep,a)[0]
        diff3 = orig3-convolve(rep,b)[0]
        for degree in [1,2,3]:
            slopes,corr = np.array([project(x,u,template,degree) for u in v]).T
            row = dict(radius_kms=radius,continuum_degree=degree,coefficient=slopes[0],corr=corr[0],
                       lower=np.sum(slopes[1:]<slopes[0]),higher=np.sum(slopes[1:]>slopes[0]),
                       p16=np.quantile(slopes[1:],.16),median=np.median(slopes[1:]),p84=np.quantile(slopes[1:],.84))
            for rel in RELEASES:
                # Scale the line-window changes by the K residual coefficient
                # at both wavelengths. Deliberately only a dimensional toy.
                row['d6_'+rel] = d6_ratio(a,1+slopes[0]*diff/orig,rel)[0]
                row['delta3_'+rel] = (d3_ratio(b,orig3+slopes[0]*diff3,rel)[0]-d3_ratio(b,orig3,rel)[0])
            rows.append(row)
            if radius==12 and degree==2:
                records['coefficient'] = slopes
                records['correlation'] = corr
                shift_check(x,v,template,records.Na_A.to_numpy())
                # Export residuals relative to controls, never the input spectra.
                u = v[0]
                nc = np.polyval(np.polyfit(x,u-slopes[0]*template,degree),x)
                pd.DataFrame(dict(micron=x,residual=u-nc,template=slopes[0]*template)).to_csv(
                             ROOT/'structure_curve.csv',index=False,float_format='%.8g')
    out = pd.DataFrame(rows)
    out.to_csv(ROOT/'structure.csv',index=False,float_format='%.8g')
    records.to_csv(ROOT/'structure_stars.csv',index=False,float_format='%.8g')
    trends(records,t)
    print(out.round(5).to_string(index=False))
    p = records.iloc[1:]
    for k in ['head','d3','coefficient','correlation','depth_2','depth_3','depth_4','depth_5']:
        val = records[k].iloc[0]
        print(k,'target',round(val,5),'med',round(p[k].median(),5),'N higher',sum(p[k]>val),
              'Spearman Na',round(spearmanr(p[k],p.Na_A).statistic,3))


if __name__=='__main__':
    run()
