"""Reduce channelized dual-linear voltages to instantaneous coherencies."""
import numpy as np
from scipy import fft
from voltage import BANDS, N, FS, KDM, centres, fetch

STEP=16
DT=STEP/FS
LENGTH=96
NFRAME=2*N//STEP
TAP=36

def coherent(raw,key,side=-1):
    """Cold-plasma inverse chirp and residual fractional time alignment, independently per channel."""
    f,t=centres(key)
    f=f[:,None]
    u=fft.fftfreq(2*N,d=1/FS)
    delta=side*u*1e-6
    # Integral of K DM [(fc + delta)^-2 - fc^-2] over signed FFT frequency in Hz.
    turns=-side*1e6*KDM*delta**2/(f*f*(f+delta)) if side else 0
    turns=turns+(t-np.rint(t))[:,None]*u/FS
    x=raw[...,0]+np.complex64(1j)*raw[...,1]
    out=fft.fft(x,axis=1,overwrite_x=True)
    out*=np.exp(2j*np.pi*turns).astype('complex64')[:,:,None]
    return fft.ifft(out,axis=1,overwrite_x=True)

def find(v):
    power=(abs(v.astype('complex64'))**2).sum(axis=-1)
    power=power.reshape(len(power),NFRAME,STEP).mean(axis=-1)
    profile=power/power[:,NFRAME//8:7*NFRAME//8].mean(axis=-1,keepdims=True)
    p=profile.mean(axis=0,dtype=float)
    cs=np.cumsum(np.r_[0.,p])
    starts=np.arange(128,NFRAME-128-TAP)
    block=cs[starts+TAP]-cs[starts]
    med=np.median(block)
    peak=int(starts[block.argmax()]+TAP//2)
    strong=(block.max()-med)/(1.4826*np.median(abs(block-med)))
    return peak,strong

def control_starts(peak):
    starts=np.arange(128,NFRAME-LENGTH-128,LENGTH)
    pool=starts[abs(starts+LENGTH/2-peak)*DT>.0035]
    assert len(pool)>=48
    return pool[np.linspace(0,len(pool)-1,48,dtype=int)]

def whiten(v,starts):
    # Independent Hermitian noise calibrations in each channel. Time samples are columns.
    blank=np.concatenate([v[:,i*STEP:(i+LENGTH)*STEP] for i in starts],axis=1)
    mean=blank.mean(axis=1,keepdims=True,dtype=complex)
    blank=blank-mean
    c=np.einsum('nti,ntj->nij',blank,blank.conj())/blank.shape[1]
    eig,u=np.linalg.eigh(c)
    assert np.min(eig)>0
    inv=(u/np.sqrt(eig[:,None,:]))@u.conj().transpose(0,2,1)
    w=np.einsum('nij,ntj->nti',inv,v-mean).astype('complex64')
    return w,float((eig[:,1]/eig[:,0]).max())

def stokes(x):
    """Instrument coordinates, V=2 Im(X Y*), as in Snelders et al. equation 6."""
    a,b=x[...,0],x[...,1]
    aa,bb=abs(a)**2,abs(b)**2
    ab=a*b.conj()
    return np.stack((aa+bb,aa-bb,2*ab.real,2*ab.imag),axis=-1)

def integrate(x):
    p=stokes(x).reshape(len(x),-1,STEP,4).mean(axis=2,dtype=float)
    p[:,:,0]-=2
    p*=np.sqrt(STEP/2)
    return p

def extract(key,side=-1):
    rows,raw=fetch(key,offline=True)
    v=coherent(raw,key,side)
    peak,z=find(v)
    starts=control_starts(peak)
    w,cond=whiten(v,starts)
    p=integrate(w).reshape(4,14,NFRAME,4)
    t0=peak-LENGTH//2
    on=p[:,:,t0:t0+LENGTH]
    off=np.stack([p[:,:,i:i+LENGTH] for i in starts])
    intensity=on[...,0].sum(axis=(1,2))
    controls=off[...,0].sum(axis=(2,3))
    sigma=(intensity-controls.mean(axis=0))/controls.std(axis=0,ddof=1)
    chosen=np.sort(np.argsort(-intensity,kind='stable')[:2])
    f,_=centres(key)
    meta=dict(pulse=key,center_frame=peak,offset_ms=(peak-NFRAME//2)*DT*1000,
              peak_z=z,condition=cond,clip_fraction=float(np.mean((raw<=-127)|(raw>=127))),
              first=int(chosen[0]),second=int(chosen[1]),
              freq_A=float(f.reshape(4,14)[chosen[0]].mean()),freq_B=float(f.reshape(4,14)[chosen[1]].mean()),
              z_A=float(sigma[chosen[0]]),z_B=float(sigma[chosen[1]]))
    return meta,on[chosen],off[:,chosen]
