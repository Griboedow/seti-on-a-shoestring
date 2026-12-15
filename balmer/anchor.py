"""Set the optical dilution from DR3 reference spectra before opening STIS."""
from pathlib import Path
import numpy as np,pandas as pd,io,zipfile,requests,hashlib,time,sys,json
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'zeeman'))
from diagnostic import read
from standards import DL
FRACTION=.0726
WHEEL='https://files.pythonhosted.org/packages/4c/ca/8be7f591be5422637134ce471ea62c3643b1288f1bd3727592f5ba4b7272/gaiaxpy-3.0.0-py3-none-any.whl'
SHA='a0e475380899d93e9e36d4ab3515ed3903e6469180e91986bf45eca81fb7d96e'
def matrix():
    p=SCR/'xp.whl'
    if not p.exists():
        r=requests.get(WHEEL,timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    # Read the official DR3 response matrices without installing the wheel.
    with zipfile.ZipFile(p) as z:
        with np.load(io.BytesIO(z.read('gaiaxpy/config/xp_filter/dr3/XpFilter_v375wi_v142r.npz'))) as f:
            w=f['config/XpMerge/sampleMeanWavelengths']
            q=[f[f'config/XpSampling/{b}SampledBases'].reshape(len(w),55).T*
               f[f'config/XpMerge/{b}Weights'][None,:] for b in ('bp','rp')]
    return w,np.vstack(q)

def check(d,x,w,F):
    subset=d[d.has_xp_sampled].index.to_list()
    p=SCR/'sampled.csv'
    if not p.exists():
        params=dict(RETRIEVAL_TYPE='XP_SAMPLED',ID=','.join(map(str,subset)),FORMAT='CSV',
                    DATA_STRUCTURE='DATAMODEL_GAIA',RELEASE='Gaia DR3')
        for trial in range(5):
            try:
                r=requests.get(DL,params=params,timeout=(20,180))
                r.raise_for_status()
                assert b'flux' in r.content[:500],r.content[:50]
                p.write_bytes(r.content)
                break
            except requests.RequestException as e:
                print(trial,type(e).__name__,flush=True)
                if trial==4:raise
                time.sleep(10+trial*10)
    a=pd.read_csv(p).set_index('source_id').loc[subset]
    observations=np.vstack([np.fromstring(s[1:-1],sep=',') for s in a.flux])
    predictions=x.loc[subset].to_numpy()@F*10**(.4*(15.-d.loc[subset,'phot_g_mean_mag'].to_numpy()[:,None]))
    band=(w>=454)&(w<=470)
    diff=np.abs(np.mean(predictions[:,band],axis=1)/np.mean(observations[:,band],axis=1)-1)
    print('Checks',len(a),diff.max(),flush=True)
    assert diff.max()<.03
    return dict(sampled_checks=len(a),maximum_difference=float(diff.max()))

def run():
    w,M=matrix()
    d,x=read()
    F=x.to_numpy()@M
    anchor=F[:,(w>=454)&(w<=470)].mean(axis=1)
    d['norm']=anchor
    red=d[d['class']=='M'].norm
    white=d[d['class'].isin(['DA','DAH'])&d.Teff.between(6200,7200)].norm
    assert (red>0).all() and (white>0).all()
    a=FRACTION*white.to_numpy()[:,None]
    b=(1-FRACTION)*red.to_numpy()[None,:]
    lo,centre,hi=np.quantile(a/(a+b),[.16,.5,.84])
    result=dict(red=len(red),white=len(white),G_fraction=FRACTION,low=float(lo),centre=float(centre),high=float(hi))
    print(result,flush=True)
    result.update(check(d,x,w,M))
    (ROOT/'anchor.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
