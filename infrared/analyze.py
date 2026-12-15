"""Screen IR motion catalogues for sources consistent with a single cool blackbody.

The fitted temperature is a colour temperature, not a physical temperature for
an atmosphere with molecular bands. The metric is a compatibility score, not
a discovery significance. Run after fetch.py, or use the provided cache.
"""
import xml.etree.ElementTree as ET
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from fetch import DATA, ROOT, viz, number, motion_list, red_motion, new_list, cones

FLOOR = dict(W1=.03, W2=.03, W3=.05, W4=.12, J=.15, JM=.15)
TEMP = np.arange(180., 1201., 1.)

def synth():
    vega = fits.getdata(DATA/'vega.fits',1)
    m = {}
    for band in FLOOR:
        if band.startswith('W'):
            wave,trans = np.loadtxt(DATA/('RSR-'+band+'.txt'), usecols=(0,1)).T
            wave = wave*1e4  # microns to Angstrom
            photon = True
        else:
            p = ET.parse(DATA/('2MASS.J.xml' if band=='J' else 'MKO_J.xml'))
            wave,trans = np.array([[float(e.text) for e in row] for row in p.findall('.//{*}TR')]).T
            photon = p.find('.//{*}PARAM[@name="DetectorType"]').attrib['value']=='1'
        if photon:
            trans = trans*wave
        v = np.interp(wave,vega['WAVELENGTH'],vega['FLUX'])
        # An arbitrary common flux factor cancels once W2 is subtracted.
        b = (wave[None,:]/1.e4)**(-5) / np.expm1(1.438776877e8/(wave[None,:]*TEMP[:,None]))
        m[band] = -2.5*np.log10(np.trapezoid(b*trans,wave,axis=1)/np.trapezoid(v*trans,wave))
    return {k:x-m['W2'] for k,x in m.items()}

MODELS = synth()

def fit(obs):
    # For each T, the range of allowed common normalisations in each passband
    # must overlap. For intervals defined on the real line this is equivalent
    # to requiring overlap for every pair. Find the smallest error multiplier
    # k such that observations +/- k*uncertainty admit a common normalization.
    if len(obs) < 2:
        return np.nan, np.nan
    m = np.stack([s[0]-MODELS[k] for k,s in obs.items()])
    e = np.array([s[1] for s in obs.values()])
    q = np.zeros_like(TEMP)
    for i in range(len(e)):
        for j in range(i):
            q = np.maximum(q,np.abs(m[i]-m[j])/(e[i]+e[j]))
    i = np.argmin(q)
    return q[i], TEMP[i]

def assess(d):
    df = d.copy()
    result = []
    for _,r in df.iterrows():
        obs = {}
        for b in FLOOR:
            if b in r and np.isfinite(r[b]) and np.isfinite(r['e_'+b]) and 0 < r['e_'+b] <= .22:
                obs[b]=(r[b],np.hypot(r['e_'+b],FLOOR[b]))
        t = np.interp(r.W1-r.W2, MODELS['W1'][::-1], TEMP[::-1])
        selected = bool(r.W1-r.W2 >= .6 and r.W1>=8 and r.W2>=7 and {'W1','W2'}<=obs.keys() and r['quality'])
        k_all, temp = fit(obs)
        k_wise, _ = fit({b:v for b,v in obs.items() if b.startswith('W')})
        j_band = 'JM' if 'JM' in obs else 'J'
        result.append(dict(selected=selected, bands=','.join(obs), n_bands=len(obs),
                         w3_test='W3' in obs, j_test=j_band in obs,
                         T12=t, W3_pred=r.W2+np.interp(t,TEMP,MODELS['W3']),
                         J_pred=r.W2+np.interp(t,TEMP,MODELS[j_band]),
                         k_wise=k_wise,k_all=k_all,T_all=temp))
    return pd.concat([df.reset_index(drop=True),pd.DataFrame(result)],axis=1)

def clean_aw(x):
    number(x,'_r RAJ2000 DEJ2000 W1mag e_W1mag W2mag e_W2mag W3mag e_W3mag W4mag e_W4mag snr1 snr2 snr3 snr4 chi2W1 chi2W2 chi2W3 chi2W4 nb ex')
    return x.rename(columns={k:k.replace('mag','') for k in x if 'mag' in k})

def good_aw(t):
    return (t.ex==0)&(t.nb==1)&(t.ccf=='0000')&(t.chi2W1<2)&(t.chi2W2<2)&(t.chi2W3<2)

def historical():
    m = red_motion()
    a = clean_aw(cones(m,'red',1.0))
    d = m[['WISEA','survey','pmRA','pmDE','e_pmRA','e_pmDE','Jmag','e_Jmag']].rename(
        columns={'WISEA':'name','Jmag':'J','e_Jmag':'e_J'})
    d = d.merge(a,how='left',left_index=True,right_on='row')
    # An exact name match is mandatory for this historical AllWISE data set.
    d['quality'] = good_aw(d)&(d.name==d.AllWISE)
    return assess(d)

def recent():
    k = new_list()
    d = k[['CWISE','W1','W2','e_W1','e_W2','PM','e_PM','SpType','Candid']].copy().rename(columns={'CWISE':'name'})
    d['name']=d.name.fillna(d.Candid)
    d['J'] = k.J2MASS.combine_first(k.JDENIS)
    d['e_J'] = k.e_J2MASS.where(k.J2MASS.notna(),k.e_JDENIS)
    d['JM'] = k.JUHS.combine_first(k.JVHS)
    d['e_JM'] = k.e_JUHS.where(k.JUHS.notna(),k.e_JVHS)
    d.loc[d.JM.notna(),['J','e_J']]=np.nan
    a = clean_aw(cones(k,'untimely',2.5))
    a['unique'] = ~a.row.duplicated(keep=False)
    a = a.sort_values('_r').drop_duplicates('row').rename(columns={'W1':'W1aw','e_W1':'e_W1aw','W2':'W2aw','e_W2':'e_W2aw'})
    d = d.merge(a,how='left',left_index=True,right_on='row')
    reliable = good_aw(d)&(d.unique==True)&(d._r<1.5)&((d.W2aw-d.W2).abs()<.5)
    d.loc[~reliable,['W3','e_W3','W4','e_W4']]=np.nan
    d['quality'] = d.PM >= 5*d.e_PM
    return assess(d)

def local():
    x=viz('census')
    x=x[x.NcTR=='1'].copy()
    cols='W1mag e_W1mag W2mag e_W2mag W3mag e_W3mag W4mag e_W4mag Jmag e_Jmag JMKO e_JMKO Gmag Plx e_Plx pmRA pmDE e_pmRA e_pmDE'
    number(x,cols)
    d = x[['Name','SpTNIR','SpTOpt','2Mcont','WISEcont']+cols.split()].rename(
        columns={k:k.replace('mag','').replace('MKO','M').replace('Name','name') for k in x})
    d.loc[d['2Mcont'].notna(),['J','e_J']]=np.nan
    d.loc[d.JM.notna(),['J','e_J']]=np.nan
    d['quality'] = d.WISEcont.isna()&(d.Plx>5*d.e_Plx)&(np.hypot(d.pmRA,d.pmDE)>5*np.hypot(d.e_pmRA,d.e_pmDE))
    return assess(d[(d.W1-d.W2)>=.6])

def report(df,tag):
    s=df[df.selected].copy()
    w=s[s.w3_test].sort_values('k_wise')
    wj=w[w.j_test].sort_values('k_all')
    summary=dict(rows=len(df),selected=len(s),W3=len(w),J=int(s.j_test.sum()),W3_J=len(wj),
                 W3_compatible=int((w.k_wise<=3).sum()),W3_J_compatible=int((wj.k_all<=3).sum()),
                 third_band=int((s.n_bands>=3).sum()),
                 third_band_compatible=int(((s.n_bands>=3)&(s.k_all<=3)).sum()))
    print(tag,summary)
    print(w[['name','bands','W1','W2','W3','W3_pred','T12','k_wise','k_all']].head(6).to_string(index=False))
    print('With at least one check and k<=3')
    print(s[(s.n_bands>=3)&(s.k_all<=3)][['name','bands','W1','W2','W3','W3_pred','J','J_pred','T12','k_all']].head(12).to_string(index=False))
    # Keep dropped targets in the audit trail but avoid interpreting their fitted values.
    df.sort_values(['selected','n_bands','k_all'],ascending=[False,False,True]).to_csv(
        ROOT/(tag+'_screen.csv'),index=False,float_format='%.7g')
    return summary

if __name__ == '__main__':
    result = {'unique_motion_names':len(motion_list())}
    for tag,fn in [('local',local),('motion',historical),('untimely',recent)]:
        result[tag]=report(fn(),tag)
    (ROOT/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    np.savetxt(ROOT/'model_colors.csv',np.column_stack((TEMP,*MODELS.values())),fmt='%.5f',
               header='T_K,'+','.join(b+'-W2' for b in FLOOR),delimiter=',',comments='')
