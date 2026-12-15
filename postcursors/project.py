"""Matched filter on the released intensity filterbanks. No model selection here."""
import datetime as dt,time,sys,json,traceback
from pathlib import Path
import numpy as np,pandas as pd,h5py
from fetch import CACHE,ROOT,DEADLINE,stamp
LAGS=np.arange(15,61)
OUT=CACHE/'projections'
def projection(p):
    with h5py.File(p) as fh:
        data=fh['data'][:].astype('f4')
        model=fh['model'][:].astype('f4')
        v=fh['flag'][:]&fh['good_freq'][:][:,None]
        mu=fh['statistics/mean'][:]
        std=np.sqrt(fh['statistics/central_moment_2'][:])/np.maximum(mu,1.)
        width=float(fh.attrs['res_time'])
        center=fh.attrs['center_time']
        t=fh['index_map/times'][:]
        freq=fh['index_map/freqs'][:]
    assert .000982<width<.000984
    v&=(np.isfinite(std)&(std>0)&(mu>0))[:,None]&np.isfinite(data)&np.isfinite(model)
    std[~np.isfinite(std)|(std<=0)]=1.
    scale=(1/std).astype('f4')[:,None]
    m=model*scale
    r=np.where(v,(data-model)*scale,0)
    # Winsorize single-cell outliers. 1-ms FRB structure is retained in the
    # template, not winsorized. This is a linear search on the clipped residual.
    clipped=int((np.abs(r)>7.).sum())
    np.clip(r,-7.,7.,out=r)
    c=int(np.argmin(abs(t-center)))
    l,h=c-10,c+11
    if l<60 or h+60>len(t):
        return dict(rejected=np.array('insufficient symmetric support'),samples=len(t))
    total=np.sum(np.where(v,m*m,0),dtype=float)
    core=np.ascontiguousarray(np.where(v[:,l:h],m[:,l:h],0))
    norm=float(np.sum(core**2,dtype=float))
    if not norm>0:
        return dict(rejected=np.array('empty valid template'),samples=len(t))
    # Compact channels store a negligible fraction of the template at each tail.
    powf=np.sum(core*core,axis=1)
    sel=(powf>1.e-9*norm/len(core))&(powf>0)
    split=np.arange(len(freq))[sel]//16%2
    b=(np.arange(len(freq))[sel]*16)//len(freq)
    core=core[sel]; r=r[sel]; v=v[sel]
    parts=[];weights=[];bands=[];mismatches=[]
    # Reverse the coarse spectral envelope, but retain the data mask.
    flipped=np.nan_to_num(m[::-1,l:h][sel],nan=0.,posinf=0.,neginf=0.)
    for lag in LAGS:
        valid=v[:,l+lag:h+lag]&v[:,l-lag:h-lag]
        a=core*valid
        e=r[:,l-lag:h-lag]
        y=r[:,l+lag:h+lag]
        numer=np.stack([np.einsum('ij,ij->i',a,z) for z in [e,y]])
        den=np.einsum('ij,ij->i',a,a)
        nsplit=np.bincount(split,weights=den,minlength=2)
        weights.append(nsplit)
        parts.append([np.bincount(split,weights=u,minlength=2) for u in numer])
        bands.append([np.bincount(b,weights=u,minlength=16) for u in [*numer,den]])
        q=flipped*valid
        denom=np.sqrt(np.sum(q*q,dtype=float))
        mismatches.append([np.sum(q*z,dtype=float)/denom for z in [e,y]] if denom>0 else [np.nan]*2)
    power=np.array(weights)
    num=np.array(parts)
    z=num.sum(axis=2)/np.sqrt(np.maximum(power.sum(axis=1)[:,None],1e-20))
    zs=num/np.sqrt(np.maximum(power[:,None,:],1e-20))
    # Ideal response for an added scaled copy at lag 35. Exact for the
    # post-clipping linear projection with the observed symmetric mask.
    gain=[]
    inject=np.zeros_like(r)
    inject[:,l+35:h+35]=core
    for lag,weight in zip(LAGS,power):
        valid=v[:,l+lag:h+lag]&v[:,l-lag:h-lag]
        gain.append(np.sum(core*valid*inject[:,l+lag:h+lag],dtype=float)/np.sqrt(max(weight.sum(),1.e-20)))
    return dict(lag=LAGS,score=z,split=zs,power=power,norm=norm,coverage=power.sum(axis=1)/norm,
                core_fraction=norm/total,bands=np.array(bands),reversed=np.array(mismatches),
                injection_gain=gain,clipped=clipped,valid_channels=len(core),dt=width,
                n_effective=norm**2/np.sum(powf**2,dtype=float))
def main():
    watch='--watch' in sys.argv
    OUT.mkdir(exist_ok=True,parents=True)
    records=pd.read_csv(ROOT/'selection.csv')
    failed=set()
    while True:
        todo=0
        for row in records.itertuples():
            name=row.tns_name
            p=CACHE/(name+'.h5')
            out=OUT/(name+'.npz')
            if out.exists() or name in failed: continue
            if not p.exists():
                todo+=1
                continue
            try:
                result=projection(p)
                with out.with_suffix('.tmp').open('wb') as file:
                    np.savez_compressed(file,**result)
                out.with_suffix('.tmp').replace(out)
                print(stamp(),name,row.split,'ok',flush=True)
            except Exception:
                traceback.print_exc()
                failed.add(name)
        if not watch or not todo or dt.datetime.now(dt.timezone.utc)>=DEADLINE:
            break
        if (ROOT/'fetch.log').exists() and ' complete ' in (ROOT/'fetch.log').read_text()[-100:]:
            break
        time.sleep(20)
if __name__=='__main__':main()

