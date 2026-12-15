"""High-resolution test of one photometrically selected reflection, on three data sets."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from geometry import ROOT,SCR,P,T,rays,np,pd
from scipy import ndimage as ndi
import json,sys
from photometry import hash_inputs
CENTER=pd.read_csv(ROOT/'prediction.csv').phase.iloc[0]
C=299792.458
WAVE=4930.*np.exp(np.arange(84000)/C)
BANDS=[(5000,5290),(5350,5840),(5980,6250),(6350,6440)]
USE=np.logical_or.reduce([(WAVE>=a)&(WAVE<=b) for a,b in BANDS])
IX=np.flatnonzero(USE)
assert WAVE[-1]>6480.
OFF=np.r_[np.arange(-180,-34),np.arange(35,181)]
GROUPS=('HARPS1','HARPS2','ESPRESSO')
TRIALS=[(0.,0.),(10.61,0.),(30.,0.),(100.,0.),(300.,0.),(1000.,0.),(300.,-5.),(300.,5.)]

def plan(group):
    if group=='ESPRESSO':
        d=pd.read_csv(ROOT/'espresso.csv')
        base=SCR/'spectra'
    else:
        d=pd.read_csv(ROOT.parent/'doppler/manifest.csv').query("host=='HD 39091'")
        d=d[(d.mjd<57174) if group=='HARPS1' else (d.mjd>=57174)]
        base=ROOT.parent/'doppler/scratch/spectra'
    return d.reset_index(drop=True),base

def trails(d):
    # Use the product mid-time and total exposure as specified in the forecast.
    sub=(np.arange(17)+.5)/17.-.5
    start=d.bjd.to_numpy()[:,None]-2457000.-T
    f=(start+sub[None,:]*d.exptime.to_numpy()[:,None]/86400.)/P
    w,v,_=rays(CENTER,f)
    return w,v

def mad(x,axis=-1):
    return 1.4826*np.median(abs(x-np.median(x,axis=axis,keepdims=True)),axis=axis)

def smooth(y):
    return ndi.gaussian_filter1d(y,40.,mode='nearest',truncate=3.5)

def load(d,base):
    y=np.empty((len(d),len(WAVE)),dtype='f4')
    for i,r in enumerate(d.itertuples()):
        fn=base/(r.dp_id.replace(':','_')+'.npz')
        with np.load(fn) as raw:
            wave,flux=raw['wave'],raw['flux']
            ok=np.isfinite(flux)&(flux>0)
            a=np.interp(WAVE,wave[ok],flux[ok])
        a/=np.median(a)
        a=np.clip(a,.02,3.)
        near=ndi.median_filter(a,size=5)
        a=np.where(abs(a-near)>.2,near,a)
        y[i]=a
    return y

def shifted(tpl,velocity):
    return ndi.shift(tpl,float(velocity),order=3,mode='nearest',prefilter=True)

def blur(tpl,w,v):
    # Sum sub-exposure interpolation coefficients for each integer displacement.
    out=np.zeros_like(tpl)
    j=np.floor(v).astype(int)
    f=v-j
    for k in range(min(j),max(j)+2):
        a=(np.sum(w[j==k]*(1.-f[j==k]))+np.sum(w[j+1==k]*f[j+1==k]))/w.sum()
        if a:out+=a*np.roll(tpl,k)
    return out

def align(raw,template):
    x=raw.astype(float)
    x=x/smooth(x)-1
    grad=np.gradient(template)
    mat=np.stack([np.ones(len(IX)),template[IX],grad[IX]],axis=1)
    inv=np.linalg.pinv(mat)
    offset=0.
    for _ in range(2):
        trial=shifted(x,-offset)
        level,amp,deriv=inv@trial[IX]
        offset-=deriv/amp
    aligned=shifted(x,-offset)
    return aligned,offset

def columns(a,stat):
    return np.concatenate([stat(a[:,i:i+2048],axis=0) for i in range(0,a.shape[1],2048)])

def prepare(d,base,w,v):
    ref=w.sum(axis=1)==0
    signal=np.flatnonzero(w.mean(axis=1)>=.45)
    raw=load(d,base)
    assert len(signal)>0 and ref.sum()>15
    tpl=columns(raw[ref],np.median).astype(float)
    initial=tpl/smooth(tpl)-1.
    aligned=np.empty_like(raw)
    offsets=[]
    for i,row in enumerate(raw):
        aligned[i],rv=align(row,initial)
        offsets.append(rv)
    tpl=columns(aligned[ref],np.median).astype(float)
    assert np.max(abs(np.array(offsets)))<2.
    # Limit the influence of variable and defective wavelengths.
    residuals=aligned[ref][:,IX]-tpl[IX].astype('f4')
    sigma=columns(residuals,mad)
    scale=np.median(sigma[(sigma>0)&np.isfinite(sigma)])
    weight=scale/np.clip(sigma,.5*scale,8*scale)
    aux=np.stack([np.ones(len(IX)),tpl[IX],np.gradient(tpl)[IX]])*weight
    base_q=np.linalg.qr(aux.T,mode='reduced')[0].T
    def clean(x):
        arr=(x[:,IX]-tpl[IX])*weight
        arr=np.clip(arr,-8.*scale,8.*scale)
        return arr-(arr@base_q.T)@base_q
    x=clean(aligned)
    train=x[ref]
    _,vecs=np.linalg.eigh(train@train.T)
    components=np.linalg.qr((vecs[:,-4:].T@train).T,mode='reduced')[0].T
    return dict(raw=raw[signal],sig=signal,ref=ref,template=tpl,weight=weight,shifts=np.array(offsets),
                full=x,pcs=components,base=base_q,clean=clean,scale=scale,initial=initial)

def copy_signal(model,w,v,power,delta):
    arr=[]
    for k,i in enumerate(model['sig']):
        a=model['raw'][k].astype(float)
        # Add an incident copy in the original stellar frame before the final
        # continuum fit, alignment, clipping, nuisance projection and score.
        shape=1.+blur(model['template'],w[i],v[i]+delta)
        addition=smooth(a)*shifted(shape,model['shifts'][i])
        synthetic=a+power*1.e-6*w[i].mean()*addition
        arr.append(align(synthetic,model['initial'])[0])
    return model['clean'](np.stack(arr).astype('f4'))

def basis(tpl,vel,wgt):
    return np.stack([tpl[IX-int(k)] for k in vel])*wgt

def fit_rows(x,templates,nuisance):
    y=templates-(templates@nuisance.T)@nuisance
    den=np.sum(y*y,axis=1)
    assert np.min(den)>0.
    return ((x@y.T)/den)*1.e6

def summarize(group):
    d,base=plan(group)
    w,v=trails(d)
    m=prepare(d,base,w,v)
    ids=m['sig']
    ref=m['ref']
    print(group,len(d),len(ids),ref.sum(),m['scale'],flush=True)
    truth=np.stack([blur(m['template'],w[i],v[i])[IX] for i in ids])*m['weight']
    predicted=w[ids].mean(axis=1)
    details=d[['dp_id','bjd','exptime','berv','snr']].copy()
    details['group']=group;details['weight']=w.mean(axis=1)
    details['kms']=np.divide((w*v).sum(axis=1),w.sum(axis=1),out=np.full(len(d),np.nan),where=w.sum(axis=1)>0)
    details['stellar_shift']=m['shifts']
    details['used']=False;details.loc[ids,'used']=True
    details.to_csv(ROOT/f'{group}_epochs.csv',index=False,float_format='%.15g')
    additions=[copy_signal(m,w,v,amp,delta) for amp,delta in TRIALS]
    assert np.max(abs(additions[0]-m['full'][ids]))<1.e-6
    features=np.concatenate([m['full'][ref],*additions],axis=0)
    comps=np.vstack([m['base'],m['pcs']])
    out=[]
    ctrl=basis(m['template'],OFF,m['weight'])
    templates=np.vstack([truth,ctrl])
    for name,q,mask in [('all',comps,np.ones(len(IX),bool)),('short',comps,WAVE[IX]<5600),
                        ('long',comps,WAVE[IX]>=5600),('no_pca',m['base'],np.ones(len(IX),bool))]:
        qq=np.linalg.qr(q[:,mask].T,mode='reduced')[0].T
        amps=fit_rows(features[:,mask],templates[:,mask],qq)
        center=np.median(amps[:,len(ids):],axis=1)
        scale=mad(amps[:,len(ids):])
        z=(amps[:,:len(ids)]-center[:,None])/scale[:,None]
        np.savez(SCR/f'{group}_{name}.npz',control=z[:ref.sum()],weights=predicted,
                 velocities=OFF,control_amplitudes=amps[:ref.sum()],true_amplitudes=amps[ref.sum():])
        for h,(amp,delta) in enumerate(TRIALS):
            for j,i in enumerate(ids):
                ix=int(ref.sum())+h*len(ids)+j
                out.append(dict(group=group,dp_id=d.dp_id.iat[i],band=name,power=amp,delta=delta,
                         weight=predicted[j],rv=details.kms.iat[i],ppm=amps[ix,j],center=center[ix],
                         scatter=scale[ix],z=z[ix,j]))
    frame=pd.DataFrame(out)
    frame.to_csv(ROOT/f'{group}_scores.csv',index=False,float_format='%.12g')

def combine():
    d=pd.concat([pd.read_csv(ROOT/f'{g}_scores.csv') for g in GROUPS],ignore_index=True)
    rows=[]
    for band in ['all','short','long','no_pca']:
        rng=np.random.default_rng(309261)
        trials=np.zeros(19999)
        for group in GROUPS:
            with np.load(SCR/f'{group}_{band}.npz') as f:
                z=f['control'];wt=f['weights']
            index=np.stack([rng.choice(len(z),len(wt),replace=False) for _ in range(len(trials))])
            trials+=z[index,np.arange(len(wt))]@wt
        for amp,delta in TRIALS:
            part=d[(d.band==band)&(d.power==amp)&(d.delta==delta)]
            val=part.weight*part.z
            norm=np.linalg.norm(part.weight)
            esp=part.group.eq('ESPRESSO')
            rank=(1+np.sum(trials>=val.sum()-1.e-10))/(1+len(trials))
            g=part.weight/(part.scatter**2)
            result=((part.ppm-part.center)*g).sum()/(part.weight*g).sum()
            rows.append(dict(band=band,power=amp,delta=delta,n=len(part),score=val.sum()/norm,
                   harps=val[~esp].sum()/norm,espresso=val[esp].sum()/norm,
                   positive=int((val>0).sum()),rank=rank,ppm=result))
    result=pd.DataFrame(rows)
    passes=[]
    for row in result.itertuples():
        y=result[(result.power==row.power)&(result.delta==row.delta)].set_index('band')
        passes.append(row.band=='all' and row.rank<=.05 and min(row.harps,row.espresso,
               y.at['short','score'],y.at['long','score'])>0)
    result['passes']=passes
    result.to_csv(ROOT/'spectra.csv',index=False,float_format='%.12g')
    print(result[(result.power==0)|(result.band=='all')].round(4).to_string(index=False),flush=True)

if __name__=='__main__':
    assert hash_inputs()==json.loads((ROOT/'lock.json').read_text())
    for name in GROUPS:
        if len(sys.argv)==1 or name in sys.argv:summarize(name)
    if len(sys.argv)==1 or 'combine' in sys.argv:combine()
