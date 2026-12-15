"""Lock every early peak prior to reading that planet's later spectra."""
from stack import *
from datetime import datetime,timezone
import time,traceback
RESULT=ROOT/'results'
RESULT.mkdir(exist_ok=True)
def fn(planet,split):
    return RESULT/(label(planet.pl_name)+'_'+split+'.csv')
def test(planet,split):
    seq=data_for(planet,split)
    prior=None
    lock=fn(planet,'early').with_suffix('.json')
    if split=='late':
        assert lock.exists()
        meta=json.loads(lock.read_text())
        assert meta['input_hashes']==ingredients()
        assert meta['early_csv']==digest(fn(planet,'early'))
        prior=pd.read_csv(fn(planet,'early'))
    m,f,v,rel,sig=filtered(planet,seq)
    vel=velocity_stats(planet,m,v,rel)
    pos,n=curve(f,v)
    rev,_=curve(f,-v)
    static,_=curve(f,np.zeros_like(v))
    # Positive BERV moves an Earth-fixed line to larger wavelengths
    # in an observatory spectrum already transformed to the barycenter.
    earth,_=curve(f,m.berv.values) if np.isfinite(m.berv.values).all() else (np.full(N,np.nan),None)
    idx=peaks(pos) if prior is None else prior.idx.to_numpy()
    assert len(idx)==5
    draws=controls(f,v,idx)
    per=shift_rows(f,v,idx)
    rec=[]
    for k,j in enumerate(idx):
        x=pos[j]
        p_wave=p_rate(pos,x)
        p_shuffle=p_upper(draws[k],x)
        valid_shuffles=np.isfinite(draws[k]).sum()
        if valid_shuffles<10000:p_shuffle=1.
        p=max(p_shuffle,p_wave)
        rec.append(dict(planet=planet.pl_name,rank=k+1,idx=j,air_A=WAVE[j],split=split,
          nights=len(m),contributors=n[j],score=x,p_wave=p_wave,p_shuffle=p_shuffle,n_perm=valid_shuffles,
          adjusted_if_late=min(1.,p*65) if prior is not None else np.nan,
          reverse_at_line=rev[j],star_at_line=static[j],earth_at_line=earth[j],
          positive_nights=int(np.sum(per[:,k]>0)),clipped_nights=int(np.sum(per[:,k]>=3.99))))
        vel[f'peak{k+1}']=per[:,k]
    filename=fn(planet,split)
    pd.DataFrame(rec).to_csv(filename,index=False)
    vel.to_csv(RESULT/(label(planet.pl_name)+'_'+split+'_nights.csv'),index=False)
    summary=dict(planet=planet.pl_name,split=split,scheduled=len(seq),n_wavelengths=int(np.isfinite(pos).sum()),
            input_hashes=ingredients(),early_csv=digest(fn(planet,'early')),fraction_positive=float(np.mean(pos[np.isfinite(pos)]>0)),
            true_max=float(np.nanmax(pos)),reversed_max=float(np.nanmax(rev)),static_max=float(np.nanmax(static)),
            earth_max=float(np.nanmax(earth)) if np.isfinite(earth).any() else None,
            velocity_span=float(np.ptp(v)),median_smear=float(np.median(np.ptp(rel,axis=1)*STEP)))
    with (SCR/(label(planet.pl_name)+'_'+split+'.npz')).open('wb') as g:
        np.savez_compressed(g,score=pos,wave=WAVE,n=n,reverse=rev,earth=earth,stellar=static)
    filename.with_suffix('.json').write_text(json.dumps(summary,indent=2))
    print(planet.pl_name,split,'complete, trials',summary['n_wavelengths'],flush=True)
def monitor():
    q=pd.read_csv(ROOT/'orbits.csv')
    failed=set()
    while True:
        pending=0
        for p in q.itertuples():
            for split in ['early','late']:
                key=(p.pl_name,split)
                if fn(p,split).with_suffix('.json').exists():continue
                if key in failed:break
                seq=data_for(p,split)
                if not all(path(r).exists() for r in seq.itertuples()):
                    pending+=1
                    break
                try:test(p,split)
                except Exception:
                    traceback.print_exc()
                    failed.add(key)
                    break
        if not pending or '--watch' not in sys.argv:break
        if datetime.now(timezone.utc)>=datetime(2026,12,16,0,20,tzinfo=timezone.utc):break
        time.sleep(120)
    print('Completed observer. Failed',sorted(failed),flush=True)
if __name__=='__main__':monitor()
