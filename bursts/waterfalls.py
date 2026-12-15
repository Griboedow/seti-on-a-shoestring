"""Recheck two candidate packets against the intensity data and an unused next gap.
Both files belong to the same observations that generated the catalog fits.
"""
from pathlib import Path
import requests,json,h5py,numpy as np,pandas as pd,hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
BASE='https://www.canfar.net/storage/vault/file/AstroDataCitationDOI/CISTI.CANFAR/25.0066/data/dynamic_spectra/data/'
def get_data(name,dest):
    p=dest/(name+'.h5')
    url=BASE+name+'_stokesi_dynamic_spectrum.h5'
    if not p.exists():
        r=requests.get(url,timeout=(15,120));r.raise_for_status()
        assert r.content[:4]==b'\x89HDF'
        p.write_bytes(r.content)
    return p,url
def series(p,idx):
    with h5py.File(p) as f:
        params=json.loads(f.attrs['burst_parameters_json'])
        tf=np.array(params['arrival_time'])
        t=1e3*(f['index_map/times'][:]-tf[idx])
        freq=f['index_map/freqs'][:]
        data=f['data'][:].astype(float)
        model=f['model'][:].astype(float)
        mask=f['flag'][:]&f['good_freq'][:][:,None]
        sd=np.sqrt(f['statistics/central_moment_2'][:])/np.maximum(1.,f['statistics/mean'][:])
        mask&=(np.isfinite(sd)&(sd>0))[:,None]&np.isfinite(data)
        sd[~np.isfinite(sd)|(sd<=0)]=1
        w=np.array(params['burst_width'])*1000
        # Coarse waterfall cells and a channel-summed profile. Profiles are
        # descriptive, not likelihood ratios. The data are already dedispersed.
        good=mask & (freq[:,None]>420)&(freq[:,None]<675)
        def combine(x,mask):
            a=np.where(mask,x/sd[:,None],0)
            return a.sum(axis=0)/np.maximum(1,np.sqrt(mask.sum(axis=0)))
        full=combine(data,good)
        fit=combine(model,good)
        stripes=(np.arange(len(freq))//16)%2==0
        odd=combine(data,good&stripes[:,None]); even=combine(data,good&~stripes[:,None])
        a=np.where(mask,data/sd[:,None],0).reshape(128,128,-1).sum(axis=1)
        n=mask.reshape(128,128,-1).sum(axis=1)
        z=a/np.sqrt(np.maximum(n,1))
        z[n<20]=np.nan
        return t,freq.reshape(128,128).mean(axis=1),z,full,fit,odd,even,(tf-tf[idx])*1000,w
def main():
    names=['FRB20210523C','FRB20221210C']
    fig,ax=plt.subplots(2,2,figsize=(11.6,6),layout='constrained',sharex=True,height_ratios=[1,1.3])
    records=[]; data=[]; waves=[]
    for i,name in enumerate(names):
        p,url=get_data(name,ROOT)
        t,nu,z,profile,fit,odd,even,arr,width=series(p,i)
        waves.append((t,profile,fit,odd,even))
        data.append(dict(name=name,url=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),anchor=i,arrival_ms=arr.tolist(),gaps_ms=np.diff(arr).tolist(),width_ms=width.tolist()))
        for j in range(len(t)):
            records.append(dict(name=name,t_ms=t[j],profile=profile[j],fit=fit[j],split1=odd[j],split2=even[j]))
        ax[0,i].set_title(name,loc='left',fontweight='bold',fontsize=13)
        ax[0,i].plot(t,profile,color='#173959',lw=1.2,label='Measured')
        ax[0,i].plot(t,fit,color='#cd5c20',lw=1.9,label='Catalog model')
        for q,a in enumerate(arr):
            color='#008370' if i<=q<i+4 else '#98548e'
            ax[0,i].axvline(a,color=color,lw=1,alpha=.72,ls='--')
        ax[1,i].pcolormesh(t,nu,z,shading='nearest',vmin=-1.5,vmax=4,cmap='magma',rasterized=True)
        ax[1,i].set(xlim=(-17,57),ylim=(400,710),xlabel='Time from aligned component (ms)')
        ax[0,i].spines[['right','top']].set_visible(False)
    ax[0,0].set_ylabel('Weighted intensity')
    ax[0,0].legend(frameon=False,fontsize=9,loc='upper right')
    ax[1,0].set_ylabel('Frequency (MHz)')
    fig.suptitle('A similar sequence of four fitted components has different continuations',fontsize=15,ha='left',x=.005,fontweight='bold')
    fig.savefig(ROOT/'comparison.png',dpi=155,bbox_inches='tight')
    pd.DataFrame(records).to_csv(ROOT/'profiles.csv',index=False)
    print([a['gaps_ms'] for a in data])
    print('next gap',data[0]['gaps_ms'][3],data[1]['gaps_ms'][4])
    (ROOT/'followup.json').write_text(json.dumps(data,indent=2))
if __name__=='__main__':main()

