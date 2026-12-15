"""Evaluate the two clocks on the previously unused 200-second TESS data."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests,sys,hashlib
from astropy.io import fits
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'phase'))
from optical import project
from orbit import P,T0

URL=('https://stpubdata.s3.amazonaws.com/mast/hlsp/tess-spoc/s0073/target/0000/0000/7103/8757/'
     'hlsp_tess-spoc_tess_phot_0000000071038757-s0073_tess_v1_lc.fits')
NEW=pd.read_csv(ROOT/'fits.csv').query("mode=='joint' and band=='rv' and not elliptic").iloc[0]

def observe():
    path=SCR/'s73.fits'
    if not path.exists():
        r=requests.get(URL,timeout=(15,100))
        r.raise_for_status()
        assert r.content[:6]==b'SIMPLE'
        path.write_bytes(r.content)
    with fits.open(path) as a:
        h=a[0].header
        assert h['TICID']==71038757 and h['SECTOR']==73 and h['CAMERA']==2 and h['CCD']==4
        d=a[1].data
        t=a[1].header
        assert t['TIMESYS']=='TDB'
        time=d['TIME'].astype(float)+t['BJDREFI']+t.get('BJDREFF',0.)
        print(len(d),np.nanmedian(np.diff(time))*86400)
        pd.DataFrame([dict(url=URL,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                 sector=73,tic=h['TICID'],cadences=len(d),crowd=t.get('CROWDSAP'))]).to_csv(ROOT/'tess.csv',index=False)
        return pd.DataFrame(dict(time=time,quality=d['QUALITY'].astype(int),pdcsap=d['PDCSAP_FLUX'].astype(float),
                         sap=d['SAP_FLUX'].astype(float)))

def run(t,y,p,epoch,variant='primary'):
    theta=2*np.pi*((t-epoch)/p%1)
    X=np.column_stack([np.cos(theta),np.sin(theta),np.cos(2*theta),np.sin(2*theta)])
    if variant=='no_first':X=X[:,2:]
    y=y/np.median(y)-1
    group=np.floor((t-t.min())/2).astype(int)
    keep=np.ones(len(y),bool)
    for it in range(5):
        d=project(t,np.column_stack([y,X]),group,keep)
        v=d[:,0]
        Z=d[:,1:]
        b=np.linalg.lstsq(Z[keep],v[keep],rcond=None)[0]
        r=v-Z@b
        s=1.4826*np.median(abs(r[keep]-np.median(r[keep])))
        if it<4:
            keep=np.bincount(group,weights=keep)[group]>300
            if variant!='no_clip':keep&=abs(r)<4*s
    blocks=np.unique(group[keep])
    H=[];rhs=[]
    for j in blocks:
        ok=(group==j)&keep
        H.append(Z[ok].T@Z[ok])
        rhs.append(Z[ok].T@v[ok])
    inds=np.random.default_rng(81590).integers(0,len(blocks),size=(1999,len(blocks)))
    sample=np.linalg.solve(np.array(H)[inds].sum(axis=1),np.array(rhs)[inds].sum(axis=1)[:,:,None])[:,:,0]
    amp=np.linalg.norm(b[-2:])
    peak=lambda x:np.arctan2(x[..., -1],x[..., -2])/(4*np.pi)%.5
    noise=np.linalg.norm(sample[:,-2:],axis=1).std()
    days=np.unique(np.floor(t[keep]-t.min())).size
    z=dict(n=len(t),used=keep.sum(),days=days,groups=len(blocks),amp=amp,noise=noise,
           amplitude_significance=amp/noise,peak=peak(b),scatter=s,offset=peak(b)-.25)
    return z,peak(sample)-.25,blocks

def main():
    a=observe()
    out=[]
    for product in ['pdcsap','sap']:
        u=a[(a.quality==0)&np.isfinite(a.time+a[product])]
        t=u.time.to_numpy()
        y=u[product].to_numpy()
        for v in ['primary','no_clip','no_first']:
            old,s1,b1=run(t,y,P,T0,v)
            new,s2,b2=run(t,y,NEW.period,NEW.epoch,v)
            assert np.array_equal(b1,b2)
            better=(abs(s2)<abs(s1)).mean()
            passed=bool(new['days']>=10 and new['used']>=2000 and new['amp']>=.002 and new['amplitude_significance']>5
                        and abs(new['offset'])<=.015 and abs(new['offset'])<abs(old['offset']) and better>=.95)
            out.append(dict(product=product,variant=v,first=t.min(),last=t.max(),**new,old_peak=old['peak'],
                            old_amp=old['amp'],old_used=old['used'],closer=better,passed=passed))
            if v=='primary':
                pd.DataFrame(dict(old=s1,new=s2)).to_csv(ROOT/f'{product}_test.csv',index=False,float_format='%.10g')
    df=pd.DataFrame(out)
    print(df[['product','variant','used','days','amp','noise','peak','old_peak','closer','passed']].round(6).to_string(index=False))
    df.to_csv(ROOT/'sector.csv',index=False,float_format='%.15g')
if __name__=='__main__':main()
