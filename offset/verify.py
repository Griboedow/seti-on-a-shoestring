"""Direct pixel correspondence at the native coarse-channel separation."""
from adjacent import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DTEMP=24*np.r_[0,np.arange(-1275,0),np.arange(1,1276)]
D=-.095665
def data(date,field):
    # The second visit's weak block is centred on the sky prediction. Recenter
    # both observations at the same receiver frequency for this check.
    with np.load(PATH/f'HIP53350_{date}_{field}.npz') as u, np.load(SCR/f'{date}_{field}.npz') as v:
        assert float(u['tstart'])==float(v['t']) and float(u['tsamp'])==float(v['dt'])
        w=u['f']
        f=v['f']
        first=int(np.argmin(abs(w-(f[0]-COARSE))))
        assert np.max(abs(f-COARSE-w[first:first+len(f)]))<1.e-5
        a=np.stack([u['p'][:,first:first+len(f)],v['p']]).astype(float)
        base=np.median(a,axis=2,keepdims=True)
        excess=a/base-1
        return f-COARSE-F,excess,(np.arange(16)+.5)*float(v['dt']),float(v['t'])

def chosen(x,z,t):
    # Centres of maxima within the same +/- 18 Hz search around the catalog track.
    keep=abs(x[None,:]-D*t[:,None])<=18
    jj=np.argmax(np.where(keep[None,:,:],z,-np.inf),axis=2)
    a=jj[0]
    b=jj[1]
    add=np.arange(-1,2)
    pix=z[:,np.arange(16)[:,None],a[:,None]+add]
    amp=pix.sum(axis=2)
    c=np.corrcoef(amp)[0,1]
    cc=np.corrcoef(pix.reshape(2,-1))[0,1]
    # The 48-pixel residual comparison after removing a separate mean from
    # each group of three is sensitive to subchannel shape.
    shape=pix-pix.mean(axis=2,keepdims=True)
    shape_corr=np.corrcoef(shape.reshape(2,-1))[0,1]
    idx=a[:,None,None]+add[None,:,None]+DTEMP[None,None,:]
    assert idx.min()>0 and idx.max()<len(x)
    test=z[1,np.arange(16)[:,None,None],idx].sum(axis=1)
    weak=np.minimum(test[:8].sum(axis=0),test[8:].sum(axis=0))
    comp=pd.DataFrame(dict(shift_channels=DTEMP,min_half=weak))
    comp.to_csv(ROOT/'control.csv',index=False,float_format='%.10g')
    match=dict(exact=int((a==b).sum()),within_one=int((abs(a-b)<=1).sum()),amplitude_r=c,pixel_r=cc,
               shape_r=shape_corr,weak_to_strong=amp[0]@amp[1]/(amp[1]@amp[1]),
               observed=weak[0],at_least=int((weak>=weak[0]).sum()),total=len(weak),
               decision=bool((abs(a-b)<=1).sum()>=14 and c>=.8))
    results=pd.DataFrame(dict(seconds=t,weak_offset=x[a],strong_offset=x[b],native_difference=b-a,weak_power=amp[0],strong_power=amp[1]))
    for k in range(3):
        results[f'weak_{k}']=pix[0,:,k]
        results[f'strong_{k}']=pix[1,:,k]
    results.to_csv(ROOT/'mapping.csv',index=False,float_format='%.12g')
    pd.DataFrame([match]).to_csv(ROOT/'result.csv',index=False,float_format='%.12g')
    print(match)
    return results

def report():
    allrows=[]
    for date in ['early','late']:
        ref=records.query("date==@date and field==0").iloc[0].mjd
        for field in [1,0,2]:
            x,z,t,mjd=data(date,field)
            if date=='early' and field==0:chosen(x,z,t)
            I=np.flatnonzero(abs(x)<=1000)
            for k,band in enumerate(['weak','strong']):
                a=z[k]
                idx=I[np.argmax(a[:,I],axis=1)]
                loc=np.median(a,axis=1)
                sig=1.4826*np.median(abs(a-loc[:,None]),axis=1)
                for i,j in enumerate(idx):
                    sub=a[i,j-1:j+2]
                    weight=np.maximum(sub,0)
                    cen=np.average(x[j-1:j+2],weights=weight) if weight.sum()>0 else x[j]
                    allrows.append(dict(date=date,field=field,band=band,integration=i,seconds=t[i]+(mjd-ref)*86400,
                    centre_hz=x[j],centroid_hz=cen,peak=a[i,j],snr=(a[i,j]-loc[i])/sig[i],three_channel=sub.sum()))
    rows=pd.DataFrame(allrows)
    rows.to_csv(ROOT/'maxima.csv',index=False,float_format='%.12g')
    print(rows.groupby(['date','field','band']).agg(n=('snr',lambda y:(y>7).sum()),lo=('centre_hz','min'),
          hi=('centre_hz','max'),peak=('snr','max')).round(2).to_string())

if __name__=='__main__':report()
