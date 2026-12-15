"""Use resolved measurements to audit apparent two-band infrared excesses."""
import io
import requests
import pandas as pd
import numpy as np
from select_stars import DATA,ROOT

def objects():
    d=pd.read_csv(ROOT/'scores.csv',dtype={'cc_flags':str})
    a=d[d.detected&(((d.z3>=3)&(d.delta3>=.15))|((d.z4>=3)&(d.delta4>=.25))|
                    ((d.z3>=3)&(d.z4>=3))|(d.primary&(d.z4>3)))].copy()
    return a

def names(a):
    p=DATA/f'simbad_{len(a)}.csv'
    if not p.exists():
        ids=[f"'Gaia DR3 {id_}'" for id_ in a.id]
        q=('SELECT i.id,b.main_id,b.otype,b.sp_type,b.ra,b.dec,b.nbref FROM ident AS i '
           'JOIN basic AS b ON i.oidref=b.oid WHERE i.id IN ('+','.join(ids)+')')
        r=requests.get('https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
                       params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},timeout=60)
        r.raise_for_status()
        assert r.content.startswith(b'id,')
        p.write_bytes(r.content)
    m=pd.read_csv(p)
    m['id']=m.id.str.split().str[-1].astype('int64')
    m['main_id']=m.main_id.str.replace(r'\s+',' ',regex=True)
    return m[['id','main_id','otype','sp_type']]

def local(a,kind):
    p=DATA/f'neighbours_{kind}_{len(a)}.csv'
    if not p.exists():
        if kind=='gaia':
            url='https://gea.esac.esa.int/tap-server/tap/sync'
            regions=[]
            for r in a.itertuples():
                regions.append(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.RA_ICRS},{r.DE_ICRS},0.006))")
            q=('SELECT source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,radial_velocity '
               'FROM gaiadr3.gaia_source WHERE '+' OR '.join(regions))
            r=requests.post(url,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=(20,180))
            r.raise_for_status()
            assert r.content.startswith(b'source_id'),r.text[:300]
        else:
            tab=pd.DataFrame({'a0':a.RA_ICRS-16*a.pmRA/3.6e6/np.cos(np.radians(a.DE_ICRS)),
                              'd0':a.DE_ICRS-16*a.pmDE/3.6e6,'irow':np.arange(len(a))})
            q=('SELECT t.irow,w.designation,w.ra,w.dec,w.j_m,w.h_m,w.k_m,w.ph_qual,w.cc_flg '
               'FROM fp_psc w, TAP_UPLOAD.src t WHERE '
               'CONTAINS(POINT(w.ra,w.dec),CIRCLE(t.a0,t.d0,0.006))=1')
            r=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',
                            data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,UPLOAD='src,param:table'),
                            files={'table':('coords.csv',tab.to_csv(index=False).encode(),'text/csv')},timeout=(12,160))
            r.raise_for_status()
            assert r.content.startswith(b'irow,'),r.text[:500]
        p.write_bytes(r.content)
    m=pd.read_csv(p,dtype={'cc_flg':str})
    if kind=='gaia':
        dist=np.hypot((a.RA_ICRS.to_numpy()[:,None]-m.ra.to_numpy())*
                      np.cos(np.radians(m.dec.to_numpy())),a.DE_ICRS.to_numpy()[:,None]-m.dec.to_numpy())
        m['irow']=np.argmin(dist,axis=0)
        m['sep2016']=dist.min(axis=0)*3600
    m['id']=a.id.to_numpy()[m.irow]
    return m

def run():
    a=objects()
    a=a.merge(names(a),on='id',how='left')
    for k in ['gaia','tmass']:
        m=local(a,k)
        star=a.iloc[m.irow]
        t=-5.5 if k=='gaia' else 10.5
        pmx=m.pmra.fillna(0) if k=='gaia' else star.pmRA.to_numpy()
        pmy=m.pmdec.fillna(0) if k=='gaia' else star.pmDE.to_numpy()
        m['sep10']=np.hypot((m.ra-star.ra10.to_numpy())*np.cos(np.radians(m.dec))*3600+t*pmx/1000,
                           (m.dec-star.dec10.to_numpy())*3600+t*pmy/1000)
        if k=='tmass':
            ratio=10**(-.4*(m.k_m-star.Ksmag.to_numpy()))
            m['shift_equal_color']=2.5*np.log10(1+ratio)
        m=m.merge(a[['id','main_id']],on='id').sort_values(['id','sep10'])
        m.to_csv(ROOT/f'neighbours_{k}.csv',index=False,float_format='%.11g')
        print(m[m.sep10<13].round(3).to_string(index=False),flush=True)
    a[['id','main_id','otype','sp_type','designation','dist','mu','radial_velocity','v3d',
       'offset','bp_rp','Ksmag','w3mpro','w4mpro','w3rchi2','w4rchi2','other_10','ext_flg',
       'delta3','delta4','z3','z4','excess','primary']].to_csv(ROOT/'audit.csv',index=False,float_format='%.8g')

if __name__=='__main__':
    run()
