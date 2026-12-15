"""Check declinations, source order, independent rows and a scan-copy model."""
import hashlib
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.special import ndtri
from scipy.stats import rankdata
from scipy.ndimage import gaussian_filter1d
from archive_index import ROOT,read
from test_off import track
from fit_on import stabilize

def angle(ra,dec):
    return SkyCoord(ra.to_numpy(),dec.to_numpy(),unit='deg')

def coordinates():
    a=pd.read_csv(ROOT/'source_check.csv')
    d=pd.read_csv(ROOT/'archive_index.csv')
    z=pd.read_csv(ROOT.parent/'ridges'/'crosscheck.csv')
    original=pd.read_csv(ROOT.parent/'network'/'scans.csv')
    h=a.merge(z[['candidate','scan','other_scan','tstart','tsamp']],on=['candidate','scan'])
    h=h.merge(d[['candidate','scan','api_ra_deg','api_dec_deg']],on=['candidate','scan'])
    m=original.iloc[h.other_scan]
    assert np.array_equal(h.source,m.name) and np.max(np.abs(h.tstart.values-m.mjd.values))*86400<1.01
    h['log_ra_deg']=m.ra_deg.to_numpy()
    h['log_dec_deg']=m.dec_deg.to_numpy()
    h['h5_ra_deg']=h.ra_deg
    h['h5_dec_deg']=h.dec_deg
    # Empirical inverse for these particular southern targets only. Derivation
    # and a separate check against the published pointing log are in findings.
    c=40/60+40/3600
    h['reconstructed_degrees']=np.where(h.dec_deg>=0,h.dec_deg,
        abs(h.dec_deg)-2*np.ceil(abs(h.dec_deg)-c)-c)
    sky=angle(h.log_ra_deg,h.log_dec_deg)
    h['raw_error_arcsec']=sky.separation(angle(h.ra_deg,h.dec_deg)).arcsec
    h['corrected_error_arcsec']=sky.separation(angle(h.ra_deg,h.reconstructed_degrees)).arcsec
    h['api_delta_arcsec']=angle(h.api_ra_deg,h.api_dec_deg).separation(angle(h.ra_deg,h.dec_deg)).arcsec
    h['separation_deg']=sky.separation(sky[np.arange(len(h))//6*6]).deg
    h['gap_s']=h.groupby('candidate').tstart.diff()*86400-16*h.tsamp
    cols=('candidate scan source log_ra_deg log_dec_deg h5_ra_deg h5_dec_deg reconstructed_degrees '
          'raw_error_arcsec corrected_error_arcsec api_delta_arcsec separation_deg gap_s')
    h[cols.split()].to_csv(ROOT/'coordinates.csv',index=False,float_format='%.11g')
    print('Coordinate errors and gaps')
    print(h[['raw_error_arcsec','corrected_error_arcsec','api_delta_arcsec','gap_s']].agg(['min','max']))
    print('South',len(h[h.dec_deg<0]),'minimum off-target separation',h.loc[h.scan%2==1,'separation_deg'].min())

def simple_contrast(a,centers,sigma):
    # Positive Gaussian only. This avoids counting negative reference lobes as
    # genuine deficits when nearby ON and OFF tracks are compared.
    smooth=gaussian_filter1d(a.astype(float),sigma,axis=-1)
    z=ndtri((rankdata(smooth,axis=1)-.5)/a.shape[1])
    return sum(np.interp(f,np.arange(4096),v) for f,v in zip(centers,z))/4

def check_copies():
    data,meta=read()
    on=pd.read_csv(ROOT/'on_fits.csv')
    rows=[]
    hashes=set()
    for key,q in on.groupby('candidate'):
        h=meta[meta.candidate==key]
        a=data[key]
        sigma=np.hypot(q.width_bins.median(),.35)
        z=np.array([np.clip(stabilize(x),-3,3) for x in a])
        for i in range(6):
            for r in a[i]:
                hashes.add(hashlib.sha256(r.tobytes()).hexdigest())
            # Mask all plausible candidate positions before testing for a copy
            # of the surrounding instrumental noise.
            low,high=q.channel.min()-110,q.channel.max()+110
            z[i,:,int(max(0,low)):int(min(4096,high))]=0
        z-=z.mean(axis=2,keepdims=True)
        z/=np.sqrt((z*z).sum(axis=2,keepdims=True))
        for j in [1,3,5]:
            expected=track(q,h,j)
            for r in q.itertuples():
                copied=r.channel+(np.arange(16)-7.5)*r.drift_bins
                xx=z[j]@z[r.scan].T
                top=np.unravel_index(abs(xx).argmax(),xx.shape)
                shifted=[np.max(abs(z[j]@np.roll(z[r.scan],int(dx),axis=1).T))
                         for dx in [-910,-711,-419,-157,157,419,711,910]]
                rows.append(dict(candidate=key,off=j,on=r.scan,
                    predicted_score=simple_contrast(a[j],expected,sigma),
                    copied_score=simple_contrast(a[j],copied,sigma),
                    same_row_mean=np.diag(xx).mean(),strongest_abs_corr=abs(xx[top]),
                    highest_shift_control=max(shifted),off_row=top[0],on_row=top[1]))
    x=pd.DataFrame(rows)
    x.to_csv(ROOT/'scan_copy.csv',index=False,float_format='%.9g')
    print('Unique rows',len(hashes))
    assert len(hashes)==8*6*16
    print(x[['same_row_mean','strongest_abs_corr','highest_shift_control']].agg(['min','max']))
    print(x[x.off<5].groupby('candidate')[['predicted_score','copied_score']].agg(['mean','max']).round(3))

if __name__=='__main__':
    coordinates()
    check_copies()
