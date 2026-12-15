"""Download empirical line profiles without accessing the target spectrum."""
from pathlib import Path
import numpy as np,pandas as pd,io,requests,time,hashlib,sys
from scipy.optimize import linear_sum_assignment
from astropy.io import fits
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
SDSS='https://data.sdss.org/sas/dr17/'
MAST='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/muscles/'
S=requests.Session()
S.headers.update({'User-Agent':'Balmer wings / SETI on a Shoestring'})
# Hardy et al. (2023), good fits. Use the visible mean, not the polar value.
MAG=[
 ('J0736+4033','3658-55205-0062',6320,8.29,3.21),
 ('J0817+2008','2082-53358-0444',6989,8.30,3.22),
 ('J0841+0223','0564-52224-0248',6769,8.26,6.94),
 ('J1015+0907','1237-52762-0533',7022,8.27,5.00),
 ('J1234+1248','1616-53169-0423',8246,7.79,3.48),
 ('J1248+2942','2457-54180-0112',6611,7.96,4.38),
 ('J1300+5904','2461-54570-0015',5976,7.92,3.49),
 ('J2046-0710','0635-52145-0227',8350,8.25,2.22)]
REDS={'gj729':25,'lhs-2686':25,'gj699':25,'gj876':22,'gj1214':22,'gj551':22,'lp-791-18':23}

def download(p,url,params=None):
    if not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        for i in range(4):
            try:
                time.sleep(1.5+10*i)
                r=S.get(url,params=params,timeout=(20,90))
                if r.status_code==404:return False
                r.raise_for_status()
                if p.suffix=='.fits':assert r.content[:6]==b'SIMPLE'
                p.write_bytes(r.content)
                break
            except requests.RequestException:
                if i==3:raise
    return True

def sdss(ident,kind):
    plate=ident[:4]
    file=f'spec-{ident}.fits'
    stream='eboss/spectro/redux/v5_13_2' if int(plate)>=3500 else 'sdss/spectro/redux/26'
    url=SDSS+stream+f'/spectra/lite/{plate}/{file}'
    p=SCR/kind/file
    if not download(p,url):return None
    with fits.open(p,memmap=False) as ff:
        sn=ff[2].data[0]['SN_MEDIAN'][1]
        assert int(ff[0].header['PLATEID'])==int(plate)
    return dict(file=p.relative_to(SCR).as_posix(),url=url,snr=float(sn),sha256=hashlib.sha256(p.read_bytes()).hexdigest())

def comparison():
    query={'-source':'J/ApJS/204/5/table2','-out':'SDSS,Plate,MJD,Fiber,SNg,Teff,e_Teff,log(g),e_log(g),Type',
           '-out.max':'unlimited','SNg':'>=15','Teff':'4800..9000'}
    p=SCR/'das.tsv'
    assert download(p,VIZ,query)
    rows=[x for x in p.read_text().splitlines() if x and x[0]!='#']
    d=pd.read_csv(io.StringIO('\n'.join([rows[0]]+rows[3:])),sep='\t')
    d=d[(d.Type.str.strip()=='DA')&d.Teff.between(5500,8500)&d['log(g)'].between(7.5,8.8)].copy()
    d['pmf']=[f'{p:04d}-{m:05d}-{f:04d}' for p,m,f in zip(d.Plate,d.MJD,d.Fiber)]
    # Guard against the known magnetic objects even under separate observations.
    def short(s):return 'J'+s[:4]+s[9:14]
    return d[~d.SDSS.map(short).isin([x[0] for x in MAG])].sort_values('SNg',ascending=False).drop_duplicates('SDSS')

def run():
    out=[]
    for group,(n,ident,t,g,b) in enumerate(MAG):
        r=sdss(ident,'fields')
        assert r
        out.append(dict(kind='DAH',name=n,temp=t,gravity=g,field=b,group=group,**r))
    normals=comparison()
    q=pd.DataFrame(out)
    # Match three distinct comparisons per magnetic star without replacement.
    dist=sum(((np.repeat(q[name].to_numpy(),3)[:,None]-normals[col].to_numpy())/s)**2
             for name,col,s in [('temp','Teff',150.),('gravity','log(g)',.20),('snr','SNg',7.)])
    a,b=linear_sum_assignment(dist)
    for i,j in zip(a,b):
        x=normals.iloc[j]
        r=sdss(x.pmf,'normals')
        if not r:
            print('not archived',x.pmf,flush=True)
            continue
        out.append(dict(kind='DA',name='J'+x.SDSS,temp=x.Teff,gravity=x['log(g)'],group=i//3,**r))
        print(len(out),x.SDSS,x.pmf,flush=True)
    for star,v in REDS.items():
        name=f'hlsp_muscles_hst_stis_{star}_g430l_v{v}_component-spec.fits'
        url=MAST+f'v{v}/{star}/'+name
        p=SCR/'red'/name
        assert download(p,url)
        out.append(dict(kind='M',name=star,url=url,file=p.relative_to(SCR).as_posix(),
                        sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    pd.DataFrame(out).to_csv(ROOT/'spectra.csv',index=False,lineterminator='\n')
    print(pd.DataFrame(out).groupby('kind').size())
if __name__=='__main__':run()
