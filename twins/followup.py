"""Re-check preselected systems in public catalogues and unWISE cutouts."""
import concurrent.futures as cf
import hashlib
import io
import tarfile
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from fetch import ROOT,DATA,BASE

def targets():
    q=pd.read_csv(ROOT/'pair_scores.csv')
    keep=(q.in_primary&(q.excess_1|q.excess_2|q.grey_1|q.grey_2|(q.joint_score>=1.645))) | q.joint
    cand=q[keep].sort_values('SourceID1')
    stars=[]
    for _,r in cand.iterrows():
        for i in ['1','2']:
            ra,dec,pra,pde=[r[x+'_'+i] for x in ['RA_ICRS','DE_ICRS','pmRA','pmDE']]
            stars.append(dict(id=r['SourceID'+i],pair=r.SourceID1,component=i,
                         wise=r['WISE_'+i],tmass=r['2MASS_'+i],ra=ra,dec=dec,
                         ra10=ra-5.5*pra/3.6e6/np.cos(np.radians(dec)),dec10=dec-5.5*pde/3.6e6,
                         ra00=ra-16*pra/3.6e6/np.cos(np.radians(dec)),dec00=dec-16*pde/3.6e6,
                         excess=r['delta_KW3_'+i],W3=r['W3mag_'+i],W4=r['W4mag_'+i]))
    return pd.DataFrame(stars)

def download(url,params=None):
    for i in range(3):
        try:
            r=requests.get(url,params=params,timeout=100)
            r.raise_for_status()
            return r.content
        except Exception:
            if i==2:
                raise
            time.sleep(i+1)

def cached(name,url,params):
    path=DATA/name
    if not path.exists():
        payload=download(url,params)
        if b'#INFO\tError=' in payload or b'QUERY_STATUS" value="ERROR' in payload:
            raise RuntimeError(payload[:1000])
        path.write_bytes(payload)
    return path

def vizier(d,tag,src,columns,radius,epoch):
    coords=''.join(f'{ra:.8f} {dec:+.8f}\n' for ra,dec in zip(d['ra'+epoch],d['dec'+epoch]))
    h=hashlib.sha256(coords.encode()).hexdigest()[:10]
    p=cached(f'{tag}_{h}.tsv',BASE,{'-source':src,'-c':'<<\n'+coords,'-c.rs':radius,
             '-out.add':'_q,_r','-out.max':'unlimited','-out':columns})
    lines=[line for line in p.read_text(encoding='utf-8').splitlines() if line.strip() and not line.startswith('#')]
    rows=[lines[0]]+[l for l in lines[1:] if l.split('\t',1)[0].strip().isdigit()]
    t=pd.read_csv(io.StringIO('\n'.join(rows)),sep='\t',dtype=str).apply(lambda s:s.str.strip())
    t['id']=d.id.to_numpy()[t._q.astype(int)-1]
    t.to_csv(ROOT/(tag+'.csv'),index=False)
    return t

def simbad(d):
    ids=[f"'Gaia DR3 {id_}'" for id_ in d.id]+[f"'2MASS J{name}'" for name in d.tmass]
    query=('SELECT i.id,b.main_id,b.otype,b.sp_type,b.ra,b.dec,b.nbref FROM ident AS i '
           'JOIN basic AS b ON i.oidref=b.oid WHERE i.id IN ('+','.join(ids)+')')
    h=hashlib.sha256(query.encode()).hexdigest()[:10]
    p=cached(f'simbad_{h}.csv','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
             {'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':query})
    t=pd.read_csv(p)
    print(t.to_string(index=False),flush=True)
    return t

def get_image(r):
    p=DATA/f'{r.id}_w34.fits'
    if p.exists():
        return p
    params=dict(version='allwise',ra=f'{r.ra10:.7f}',dec=f'{r.dec10:.7f}',size=96,bands='34',file_img_m='on')
    body=download('https://unwise.me/cutout_fits',params)
    bands={}
    with tarfile.open(fileobj=io.BytesIO(body)) as a:
        for member in a.getmembers():
            if member.isfile() and member.name.endswith('img-m.fits'):
                data,h=fits.getdata(io.BytesIO(a.extractfile(member).read()),header=True)
                band=member.name.split('-')[-3]
                if band not in bands or data.size>bands[band][0].size:
                    bands[band]=(data,h)
    assert set(bands)=={'w3','w4'}
    fits.HDUList([fits.PrimaryHDU(*bands['w3']),fits.ImageHDU(*bands['w4'])]).writeto(p)
    return p

def run():
    d=targets()
    d.to_csv(ROOT/'targets.csv',index=False)
    print('Target stars',len(d),flush=True)
    with cf.ThreadPoolExecutor(3) as ex:
        future_s=ex.submit(simbad,d)
        future_w=ex.submit(vizier,d,'allwise','II/328/allwise',
           'AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag,snr3,snr4,chi2W3,chi2W4,nb,na,sat3,sat4,ccf,ex,qph,var,fmoon',15,'10')
        images=[ex.submit(get_image,r) for r in d.itertuples()]
        future_s.result()
        future_w.result()
        g=ex.submit(vizier,d,'gaia','I/355/gaiadr3',
           'Source,RA_ICRS,DE_ICRS,Gmag,Plx,pmRA,pmDE,RUWE,BP-RP,NSS,VarFlag',15,'')
        m=ex.submit(vizier,d,'tmass','II/246/out',
           '2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Rflg,Bflg,Cflg,Xflg',6,'00')
        for f in images+[g,m]:
            f.result()

if __name__=='__main__':
    run()
