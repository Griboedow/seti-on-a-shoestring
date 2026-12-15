"""Unknown per-channel polarization axes. All comparisons use invariant inner products."""
import numpy as np
from reduction import LENGTH

WIDTHS=(3,4,6,8)

def weights(band):
    w=np.maximum(0,np.convolve(band[...,0].mean(0),np.ones(5)/5,mode='same'))
    scale=np.linalg.norm(w)
    return w/scale if scale else np.full(len(w),1/np.sqrt(len(w)))

def vec(band):
    return band[:,:,1:].transpose(1,0,2).reshape(LENGTH,-1)

def fit(band):
    w=weights(band)
    x=w[:,None]*vec(band)
    prefix=np.cumsum(x,axis=0)
    const=prefix[-1]@prefix[-1]
    result={}
    for width in WIDTHS:
        best=None
        for offset in range(width):
            boundaries=np.arange(offset or width,LENGTH,width)
            ends=np.r_[boundaries,LENGTH]
            moments=prefix[ends-1].copy()
            moments[1:]-=moments[:-1].copy()
            gram=moments@moments.T
            _,basis=np.linalg.eigh(gram)
            labels=np.where(basis[:,-1]>=0,1,-1)
            merit=.5*(labels@gram@labels-const)-np.log(2)*len(labels)
            if best is None or merit>best['merit']:
                best=dict(width=width,offset=offset,lengths=np.diff(np.r_[0,ends]),
                          labels=labels,merit=float(merit))
        result[width]=best
    return result,max(result,key=lambda k:result[k]['merit'])

def score(band,w,signs):
    # signs may be one template or a matrix of label permutations.
    pos=(signs>0)*w
    neg=(signs<0)*w
    x=vec(band)
    u=pos@x
    v=neg@x
    den=np.sqrt(x.shape[1]*(pos**2).sum(axis=-1)*(neg**2).sum(axis=-1))
    return -(u*v).sum(axis=-1)/np.maximum(den,1e-30)

def evaluate(on,meta,width,seed,off=None,samples=None):
    a,b=on
    fits,free_a=fit(a)
    _,free_b=fit(b)
    if width is None:
        width=free_a
    item=fits[width]
    labels=item['labels']
    lengths=item['lengths']
    signs=np.repeat(labels,lengths)
    w=weights(a)
    h=np.add.reduceat(w**2,np.r_[0,np.cumsum(lengths)[:-1]])
    balance=min(float(h[labels>0].sum()),float(h[labels<0].sum()))
    effective=float(1/(h@h))
    changes=int(np.count_nonzero(np.diff(labels[h>=.01])))
    min_power=min(float((band[...,0]@q).sum()/max(1e-30,np.sqrt(14)*np.linalg.norm(q)))
                  for q in (w*(signs>0),w*(signs<0)) for band in on)
    za,zb=float(score(a,w,signs)),float(score(b,w,signs))
    rng=np.random.default_rng(seed)
    perm=rng.permuted(np.broadcast_to(labels,(199,len(labels))),axis=1)
    null=score(b,w,np.repeat(perm,lengths,axis=1))
    # Count numerical ties, including the global sign ambiguity, conservatively.
    tail=float((1+np.sum(null>=zb-1e-10))/200)
    if off is not None:
        samples=np.array([score(y[1],w,signs) for y in off])
    elif samples is None:
        # Simulations use independent nominal white-noise vectors for the two states.
        x,y=rng.standard_normal((2,48,42))
        samples=-(x*y).sum(axis=1)/np.sqrt(42) if balance>0 else np.zeros(48)
    peak=float(max(samples))
    coverage=min(meta['z_A'],meta['z_B'])>=8
    fit_clock=free_a==free_b==width
    exposure=balance>=.2 and effective>=8 and changes>=3 and min_power>=3
    passed=coverage and fit_clock and exposure and min(za,zb)>=3 and zb>peak and tail<=.01
    row=dict(pulse=meta['pulse'],width=width,free_A=free_a,free_B=free_b,
             offset=item['offset'],A_merit=item['merit'],min_weight=balance,effective=effective,
             changes=changes,min_power=min_power,Z_A=za,Z_B=zb,max_off=peak,tail=tail,
             covered=bool(coverage),clock=bool(fit_clock),exposure=bool(exposure),passes=bool(passed))
    return row,np.asarray(samples),signs

def intensity(on):
    return on[:,:,:,0].sum(axis=(1,2))/np.sqrt(14*LENGTH)
