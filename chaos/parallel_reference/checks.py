"""Post-decision controls. See checks.md before interpreting these diagnostics."""
import numpy as np
from read import HERE, DT, records, table
from reduction import DATES, FREQS, raw, cut, group_ids, L
from compare import groupings, paired, contribution, success


def pieces(k):
    return slice(max(0,-k),L-max(0,k)),slice(max(0,k),L-max(0,-k))


def rigid(x,y,train,valid):
    # k > 0 pairs prompt index i with delayed-window index i+k.
    # Cross-correlation = sum conj(x_i) y_(i+k).
    nfft = 2*L
    fx = np.fft.fft(x[train],n=nfft)
    fy = np.fft.fft(y[train],n=nfft)
    lags = np.arange(-L//2,L//2+1)
    c = np.fft.ifft((fx.conj()*fy).sum(axis=(0,1)))[lags]/np.sqrt(L-abs(lags))
    j = abs(c).argmax()
    k = int(lags[j])
    p,q = pieces(k)
    factor = np.exp(-1j*np.angle(c[j]))/np.sqrt(L-abs(k))
    np.testing.assert_allclose(factor*np.vdot(x[train,:,p],y[train,:,q]),abs(c[j]),atol=1.e-8)
    def matched(a,b):
        return factor*np.sum(a.conj()*b,axis=(1,2))
    a,b = x[valid,:,p],y[valid,:,q]
    return (dict(lag=k,delay_us=448+k*DT,phase_deg=np.angle(c[j],deg=True),training=abs(c[j])),
            matched(a,b),matched(a[::2]-a[1::2],b[::2]-b[1::2]))


def extract_controls(data):
    times = records('times.csv')
    audit = []
    xday, steady, diff = [], [], []
    with np.load(HERE/'filters.npz',allow_pickle=False) as ff:
        for day in DATES:
            _,x = data[day]
            other = next(k for k in DATES if k!=day)
            for g in range(4):
                tr = group_ids(times,day,g,'train')
                va = group_ids(times,day,g,'test')
                cross, individual, pairs = [], [], []
                for j,freq in enumerate(FREQS):
                    a,b = [x[:,j,:,cut(day,name)].astype(complex) for name in ('prompt','near')]
                    h = ff[f'{other}_{g}_{freq}']
                    cross.append(np.stack([a[va]@h[0].conj(),b[va]@h[2].conj()],axis=1))
                    info,z,delta = rigid(a,b,tr,va)
                    audit.append(dict(mjd=day,group=g,freq=freq,**info))
                    individual.append(z)
                    pairs.append(delta)
                xday.extend(np.concatenate(cross,axis=-1))
                steady.extend(np.sum(individual,axis=0))
                diff.extend(np.sum(pairs,axis=0))
    return dict(other=np.array(xday),rigid=np.array(steady),delta=np.array(diff)), audit


def recheck(events, projections, controls):
    pairs, _, labels = groupings(events)
    days = np.array([int(r['mjd']) for r in events])
    groups = np.array([int(r['group']) for r in events])
    u,v = projections[:,0],projections[:,2]
    def angles(x):
        return x/np.maximum(abs(x),1e-30)
    moved = np.empty(len(events),int)
    alt = []
    for day in DATES:
        for g in range(4):
            q = np.flatnonzero((days==day)&(groups==g))
            assert len(q)%2==0
            moved[q] = np.roll(q,2)
            half = len(q)//2
            alt.extend(zip(q[:half],q[half:]))
    alt = np.array(alt).T
    assert np.all(groups[alt[0]]==groups[pairs[0]]) and np.all(days[alt[0]]==days[pairs[0]])
    other = controls['other']
    hits = dict(field=paired(u,v,pairs),band327=paired(u[:,:2],v[:,:2],pairs),
                band352=paired(u[:,2:],v[:,2:],pairs),angle=paired(angles(u),angles(v),pairs),
                shifted_two=paired(u,v[moved],pairs),nonadjacent=paired(u,v,alt),
                other_date=paired(other[:,0],other[:,1],pairs),
                rigid=success(controls['delta'].real))
    rows = []
    for day in (0,*DATES):
        for g in ([-1,0,1,2,3] if day else [-1]):
            mask = ((days==day) | (day==0)) & ((groups==g) | (g<0))
            use = mask[pairs[0]]
            rows.append(dict(mjd=day,group=g,pairs=use.sum(),**{k:y[use].sum() for k,y in hits.items()},
                             rigid_positive=success(controls['rigid'][mask].real).sum(),pulses=mask.sum()))
    return rows


def ordinary(events,projections):
    pairs, _, _ = groupings(events)
    rng = np.random.default_rng(625930)
    reps = 256
    strengths = np.sqrt(np.maximum(0,abs(projections[:,0])**2-1))
    shape = (reps,*strengths.shape)
    source = strengths*np.exp(2j*np.pi*rng.random(shape))
    def noise():
        return (rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2)
    a = source+noise()
    tail_noise = noise()
    rotate = np.exp(2j*np.pi*rng.random((*shape[:2],1)))
    signs = 2*rng.integers(2,size=shape[:2])-1
    i,j = pairs
    def score(b):
        match = contribution(a[:,i]-a[:,j],b[:,i]-b[:,j])
        return success(match.real).sum(axis=1)
    out = []
    for gain in [0,.05,.1,.2,.4]:
        b = gain*source+tail_noise
        shuffled = b*rotate
        np.testing.assert_allclose(abs(b),abs(shuffled),atol=1e-12)
        plain = score(b)
        spin = score(shuffled)
        signed = gain*source*signs[...,None]+tail_noise
        read = success(signs*contribution(a,signed).real)
        out.append(dict(gain=gain,repeats=reps,pairs=len(i),pulses=len(events),
                        mean_pairs=plain.mean(),p05=np.quantile(plain,.05),p95=np.quantile(plain,.95),
                        random_phase=spin.mean(),read_fraction=read.mean()))
    return out


if __name__ == '__main__':
    controls, audit = extract_controls(raw())
    table('rigid.csv',audit)
    np.savez_compressed(HERE/'controls.npz',**controls)
    events = records('events.csv')
    with np.load(HERE/'observed.npz',allow_pickle=False) as f:
        rows = recheck(events,f['field'],controls)
        table('controls.csv',rows)
        table('ordinary.csv',ordinary(events,f['field']))
