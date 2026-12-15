"""Independent *reduction* sanity check, using Gajjar et al.'s calibrated PSRFITS products."""
from hashlib import sha256
from io import BytesIO
import warnings
import numpy as np
from voltage import SCR,HERE,table,records,FS
from simulate import RM

FILES4P={'11A':16,'11C':284,'11O':1142,'11Q':1454,'12B':743}
BASE='http://blpd0.ssl.berkeley.edu/FRB121102_4p/'

def byte_range(key,start,n,offline=False):
    link=BASE+f'{key}_{FILES4P[key]}sec.calib.4p'
    end=start+n-1
    dest=SCR/f'psr_{key}_{start}_{n}.dat'
    if not dest.exists() and not offline:
        import requests
        for attempt in range(4):
            try:
                h={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'}
                with requests.get(link,stream=True,headers=h,timeout=(8,45),allow_redirects=False) as r:
                    if r.status_code!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'):
                        raise IOError('bad range')
                    blob=r.content
                    if len(blob)!=n:
                        raise IOError('short file')
                    dest.write_bytes(blob)
                    break
            except OSError:
                if attempt==3:
                    raise
    blob=dest.read_bytes()
    assert len(blob)==n
    return dict(pulse=key,url=link,start=start,bytes=n,sha256=sha256(blob).hexdigest()),blob

def read_product(meta,offline=False):
    from astropy.io import fits
    key=meta['pulse']
    info,header=byte_range(key,0,1105920,offline)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='File may have been truncated.*')
        with fits.open(BytesIO(header),memmap=False) as hdus:
            sub=hdus['SUBINT']
            assert sub.header['POL_TYPE']=='IQUV' and hdus[0].header['FD_POLN']=='LIN'
            n=sub.header['NCHAN']
            nb=sub.header['NBIN']
            row=sub.fileinfo()['datLoc']
            assert n==19456 and sub.header['NAXIS2']==1
            dt=hdus['HISTORY'].data[-1]['TBIN']
            assert hdus['HISTORY'].data[-1]['RM_CORR']==0
            assert hdus['HISTORY'].data[-1]['DEDISP']==1
            assert sub.columns[-1].dim==f'({nb},{n},4)'
            assert list(sub.columns.names[-5:])==['DAT_FREQ','DAT_WTS','DAT_OFFS','DAT_SCL','DATA']
            dm=float(sub.header['DM'])
    loc=row+40
    freq=np.frombuffer(header,'>f8',n,offset=loc)
    wts=np.frombuffer(header,'>f4',n,offset=loc+8*n)
    off=np.frombuffer(header,'>f4',4*n,offset=loc+12*n).reshape(4,n)
    scale=np.frombuffer(header,'>f4',4*n,offset=loc+28*n).reshape(4,n)
    lo,hi=float(meta['freq_B']),float(meta['freq_A'])
    use=(np.minimum(abs(freq-lo),abs(freq-hi))<7*FS*1e-6)&(wts>0)
    idx=np.flatnonzero(use)
    assert len(idx)>300
    origin=loc+44*n
    left,right=int(idx[0]),int(idx[-1]+1)
    chunks=[]
    rows=[info]
    for j in range(4):
        rec,raw=byte_range(key,origin+2*(j*n+left)*nb,2*(right-left)*nb,offline)
        rows.append(rec)
        x=np.frombuffer(raw,'>i2').reshape(right-left,nb)[idx-left]
        chunks.append(x*scale[j,idx,None]+off[j,idx,None])
    stokes=np.array(chunks,dtype=float)
    freq=freq[idx]
    # The PSRFITS samples are coherently dedispersed with the header DM.
    # Align to the analysis DM relative to the center of this frequency cut.
    shift=np.rint(4148.808*(560.57-dm)*(freq**-2-freq.mean()**-2)/dt).astype(int)
    stokes=np.take_along_axis(stokes,(np.arange(nb)+shift[None,:,None])%nb,axis=2)
    # Locate independently in total intensity. Remove channels with extreme baseline variance.
    scatter=np.std(stokes[0],axis=1)
    ok=(scatter>0)&(scatter<3*np.median(scatter))
    stokes=stokes[:,ok]
    freq=freq[ok]
    intensity=stokes[0].mean(axis=0)
    width=round(96*16/FS/dt)
    best=np.argmax(np.convolve(np.tile(intensity,2),np.ones(width),'valid')[:nb])
    on=np.zeros(nb,dtype=bool)
    on[(best+np.arange(width))%nb]=True
    blank=np.ones(nb,dtype=bool)
    blank[(best+np.arange(-5*width,6*width))%nb]=False
    integ=stokes[:,:,on].mean(axis=2)-stokes[:,:,blank].mean(axis=2)
    strength=(intensity[on].mean()-intensity[blank].mean())*np.sqrt(width)/intensity[blank].std()
    # Retain short, disjoint off-pulse sums as descriptive receiver-noise checks.
    # The source shot noise, calibration uncertainty and window selection are absent.
    phase=np.exp(-2j*RM*(299.792458/freq)**2)
    stream=np.array([stokes[0].sum(axis=0),
                    ((stokes[1]+1j*stokes[2])*phase[:,None]).sum(axis=0)])
    control=np.array([stream[:,i:i+width].mean(axis=1)-stream[:,blank].mean(axis=1)
                      for i in range(0,nb-width+1,width) if blank[i:i+width].all()])
    span=stream[:,(best+np.arange(width))%nb]-stream[:,blank].mean(axis=1,keepdims=True)
    return rows,np.vstack((freq,integ)),control,span,dict(bin_us=dt*1e6,intensity_z=strength)

def rotation(y,control):
    f,i,q,u,v=y
    angle=2*RM*(299.792458/f)**2
    p=q+1j*u
    de=np.sum(p*np.exp(-1j*angle))
    metric=(control[:,1]*np.exp(-1j*np.angle(de))).real-.6*control[:,0].real
    return dict(nchan=len(f),forward=float(abs(de)/i.sum()),
                opposite=float(abs(np.sum(p*np.exp(1j*angle)))/i.sum()),
                raw_linear=float(abs(p.sum())/i.sum()),archive_V=float(v.sum()/i.sum()),
                blank_windows=len(control),contrast_rms=float(metric.std(ddof=1)/i.sum()))

if __name__=='__main__':
    rows,summary,arrays=[],[],{}
    for meta in records('profiles.csv'):
        key=meta['pulse']
        info,s,control,span,labels=read_product(meta)
        arrays[key]=s
        arrays[key+'_off']=control
        arrays[key+'_span']=span
        rows.extend(info)
        summary.append(dict(pulse=key,**labels,**rotation(s,control)))
        print(summary[-1],flush=True)
    table('archive_ranges.csv',rows)
    table('archive_check.csv',summary)
    np.savez_compressed(HERE/'archive.npz',**arrays)
