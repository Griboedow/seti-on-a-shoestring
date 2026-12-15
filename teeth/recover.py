"""Run one full spectral search per injected clock, then test the selected predictions."""
from search import *
import time

def frequencies(wave):
    # Solve the inverse Ciddor dispersion relation independently on the original air grid.
    nu=2997924580./wave
    for _ in range(5):nu*=air(nu)/wave
    np.testing.assert_allclose(air(nu),wave,rtol=1.e-12)
    return nu

F=frequencies(st.WAVE)
AMPS=[0.,.0001,.0003,.001,.003,.01,.03,.10]
def shape(nu,spacing,phase,vel,rel,width):
    # Equal-frequency teeth. Their instrumental line profiles have common velocity width.
    # Average the exposure before interpolation, including adjacent broadened lines.
    r=rel*st.STEP
    sig=width*st.STEP
    support=np.max(abs(r))+6.*sig
    x=np.arange(-support-.04,support+.06,.02)
    template=np.exp(-.5*((x[:,None]+r)/sig)**2).mean(axis=1)
    true=nu*np.exp(vel/C)
    fraction=phase/(2*np.pi)
    j=np.rint((true-CENTER)/spacing+fraction)
    central=CENTER+(j-fraction)*spacing
    extra=int(np.floor(.5+np.max(true)*np.expm1(support/C)/spacing))
    profile=np.zeros_like(nu)
    for i in range(-extra,extra+1):
        dv=C*np.log(true/(central+i*spacing))
        profile+=np.interp(dv,x,template,left=0.,right=0.)
    return profile

def add(y,v,r,s,spacing,phase,amp):
    if not amp:return y
    scale=st.block(np.where((y!=0)&np.isfinite(y)&st.MASK,y,np.nan),np.nanmedian)
    out=y.copy()
    for i,(vel,disp,width) in enumerate(zip(v,r,s)):
        profile=shape(F,spacing,phase,vel,disp,width)
        valid=(y[i]!=0)&np.isfinite(y[i])&st.MASK
        out[i,valid]+=amp*profile[valid]*scale[i,valid]
    return out

def validate_shape():
    rng=np.random.default_rng(7633)
    f=rng.choice(F,80,replace=False)
    for v in [-146.,201.]:
        for spacing in [16.01,41.5,145.]:
            sigma=1.1
            r=np.linspace(-18.,17.,41)
            phase=1.853
            a=shape(f,spacing,phase,v,r,sigma)
            exact=np.zeros(len(f))
            for vel in v+r:
                nu=f*np.exp(vel/C)
                j=np.rint((nu-CENTER)/spacing+phase/(2*np.pi))
                for k in range(-2,3):
                    line=CENTER+(j+k-phase/(2*np.pi))*spacing
                    exact+=np.exp(-.5*(C*np.log(nu/line)/sigma)**2)/len(r)
            np.testing.assert_allclose(a,exact,rtol=0.,atol=.00005)
    # A perfect comb has known Fourier phase at the fundamental in both colours.
    q=40213
    y=shape(F,M/q,1.34,97.09,np.zeros(41),1.1)
    z,_=stacked([(np.stack(list(transforms(st.WAVE,y))),97.09)])
    ids,phi=peaks(z)
    assert Q[ids[0]]==q and abs(phi[ids[0]]-1.34)<.005
    print('Line profile, frequency convention and phase are verified.',flush=True)

def draws():
    for j,(p,model) in enumerate(tracks()):
        rng=np.random.default_rng(99630+j)
        bounds=np.linspace(Q[0]+4.,Q[-1]-4.,5)
        for t in range(4):
            q=rng.uniform(bounds[t],bounds[t+1])
            phase=rng.uniform(-np.pi,np.pi)
            for i,amp in enumerate(AMPS):
                yield j,t,i,p,model,q,phase,amp

def experiment(j,t,i,p,model,q,phase,amp):
    info=dict(track=j,planet=p.pl_name,model=model,quarter=t,amplitude=amp,q_true=q,
              spacing_true=M/q,phase_true=phase)
    for split in ['early','late']:
        y,v,r,s,berv=read_split(p,model,split)
        spec=spectra(add(y,v,r,s,M/q,phase,amp),r,s)
        del y
        z,scale=stacked(zip(spec,v))
        if split=='early':
            sel,ph=peaks(z)
            close=np.argmin(abs(Q[sel]-q))
            k=sel[close]
            phase_found=ph[k]
            info.update(rank=close+1,offset_bins=Q[k]-q,phase_error=np.angle(np.exp(1j*(phase_found-phase))),
                early_min=score(z,k,phase_found)['minimum'],selected=bool(abs(Q[k]-q)<=3))
            hypotheses=[(int(u),float(ph[u])) for u in sel]
            del spec
        else:
            rng=np.random.default_rng(591162+j)
            order=np.argsort(rng.random((19999,len(v))),axis=1)
            known=check(spec,v,berv,z,scale,round(q)-Q[0],phase,order)
            result=[check(spec,v,berv,z,scale,u,b,order) for u,b in hypotheses]
            won=result[close]
            for label,d in [('known',known),('found',won)]:
                for key in ['minimum','p_velocity','p_delay','adjusted_48','beats_controls','passed']:
                    info[label+'_'+key]=d[key]
            hits=np.array([r['passed'] for r in result])
            good=abs(Q[sel]-q)<=3
            aliases=np.min(abs(Q[sel,None]-np.arange(2,14)[None,:]*q),axis=1)<=3
            info.update(blind=bool((hits&good).any()),harmonic=bool((hits&aliases).any()),
                other=bool((hits&~good&~aliases).any()),top_q=Q[sel[0]],
                passed_q=' '.join(map(str,Q[sel[hits]])))
    return info

def main():
    validate_shape()
    assert TEST.is_file() and json.loads(LOCK.read_text())==fingerprints()
    out=SCR/'recovery'
    out.mkdir(exist_ok=True)
    records=[]
    for args in draws():
        j,t,i=args[:3]
        dest=out/f'{j:02d}_{t}_{i}.json'
        if not dest.exists():
            begin=time.monotonic()
            record=experiment(*args)
            text=json.dumps(record,default=lambda x:x.item(),indent=2)
            dest.with_suffix('.tmp').write_text(text)
            dest.with_suffix('.tmp').replace(dest)
            print(datetime.now(timezone.utc),j,t,i,len(records)+1,'/ 512',
                record['blind'],record['known_passed'],round(time.monotonic()-begin,2),flush=True)
        records.append(json.loads(dest.read_text()))
        if i==7:pd.DataFrame(records).to_csv(SCR/'current.csv',index=False)
    assert len(records)==512
    pd.DataFrame(records).to_csv(ROOT/'recovery.csv',index=False)
if __name__=='__main__':main()
