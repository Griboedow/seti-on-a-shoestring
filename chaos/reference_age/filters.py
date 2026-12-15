"""Ordinary calibrated filters and an estimator invariant to unknown training signs."""
import numpy as np


def unit(a,axis=-1):
    return a/np.maximum(np.linalg.norm(a,axis=axis,keepdims=True),1.e-15)


def left(x):
    a = np.linalg.eigh(x@x.conj().T)[1][:,-1]
    return a*np.exp(-1j*np.angle(a[abs(a).argmax()]))


def matched(train):
    # Axes are event, prompt/near/blank, frequency, circular hand, sample.
    n,_,bands,hands,length = train.shape
    h = []
    for j in range(bands):
        m = train[:,:,j].transpose(1,0,2,3).reshape(3,n*hands,length)
        u = left(m[0])
        h.append(unit(u.conj()@m))
    return np.stack(h,axis=1)


def projections(x,h):
    return np.einsum("nwbhk,wbk->nwbh",x,h.conj(),optimize=False)


def compress(x,h):
    # Compress two hands with a unit-norm prompt excitation for each band and event.
    a = np.einsum("nbhk,bk->nbh",x[:,0],h[0].conj(),optimize=False)
    return np.einsum("nbh,nwbhk->nwbk",unit(a).conj(),x[:,1:],optimize=False)


def axes(rows):
    v = np.empty(rows.shape[1:],complex)
    for k,j in np.ndindex(v.shape[:2]):
        r = rows[:,k,j]
        w = unit(left(r).conj()@r)
        z = r@w.conj()
        # The squared phase determines the axis, leaving a binary sign.
        w *= np.exp(.5j*np.angle(np.sum(z*z)))
        v[k,j] = w
    y = project_axis(rows,v)
    for k in range(len(v)):
        # Resolve the sign between bands with only training decisions.
        a = (y[:,k,0].real>=0)==(y[:,k,1].real>=0)
        if np.mean(a)<.5:
            v[k,1] *= -1
    return v


def project_axis(rows,v):
    return np.einsum("nwbk,wbk->nwb",rows,v.conj(),optimize=False)


def orient(z):
    return np.where(z.real.sum(axis=-1)>=0,1,-1)


def ordinary(z):
    return np.sum(z[:,:1].conj()*z[:,1:],axis=(-2,-1))


def contrast(a,b):
    return (np.sum(a.conj()*b,axis=(-2,-1)).real > 0).astype(int)


def assignment(x):
    delta = x[::2]-x[1::2]
    return contrast(delta[:,:1],delta[:,1:])


def replay(train,test,h,blind,key):
    # Draw once per section. The counts average over new pulses, not many replays of each.
    rng = np.random.default_rng(key)
    b = rng.choice([-1,1],size=len(train))
    sent = rng.choice([-1,1],size=len(test))
    tx,rx = train.copy(),test.copy()
    tx[:,1] *= b[:,None,None,None]
    rx[:,1] *= sent[:,None,None,None]
    # The original pilot needs unmodified calibration. The blind axes do not.
    pilot = matched(tx)
    u = compress(tx,h)
    learned = axes(u)
    z = project_axis(u,learned)[:,0]
    sign = 1 if np.sum(z.real*b[:,None])>=0 else -1
    choice = project_axis(compress(rx,h),learned)[:,0]*sign
    original = project_axis(compress(test,h),blind)[:,0]
    # A possible inter-band training tie can also change the chosen relative sign.
    np.testing.assert_allclose(abs(choice),abs(original),rtol=2e-6,atol=2e-7)
    np.testing.assert_allclose(choice**2,original**2,rtol=2e-6,atol=2e-7)
    oracle = ordinary(projections(rx,h))[:,0]*sent
    unknown = ordinary(projections(rx,pilot))[:,0]*sent
    rotated = test.copy()
    rotated[:,1] *= np.exp(2j*np.pi*rng.random(len(test)))[:,None,None,None]
    random = ordinary(projections(rotated,h))[:,0]
    return np.column_stack([sent,orient(choice),oracle.real,unknown.real,random.real])
