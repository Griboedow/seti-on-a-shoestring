"""Transfer the reference-band estimator unchanged to four other signals."""
from anchor_data import cutout
from anchor_test import reference
from remote_clock import *
import time
BANDS={'mlc4':1374.9845,'mlc7':1374.9784,'mlc8':1374.9767}
def fetch():
    ix=pd.read_csv(ROOT.parent/'offcheck'/'archive_index.csv')
    rows=ix[ix.candidate.isin(BANDS)].sort_values(['candidate','scan'])
    assert len(rows)==18
    meta=[]
    for r in rows.to_dict('records'):
        name=r['candidate']
        k=r['scan'];dest=SCR/f'anchor_{name}_{k}.npz'
        if not dest.exists():
            for rep in range(3):
                try:
                    freq,power,h=cutout(r,BANDS[name],4096,rows=range(16),cache=SCR/'anchor_ranges',limit=106_000_000)
                    assert h['source_name']==r['source'] and abs(h['tstart']-r['mjd'])*86400<1.1
                    assert power.shape==(16,4096) and np.all(np.diff(freq)>0)
                    np.savez_compressed(dest,freq=freq,power=power,mjd=h['tstart'],step=h['tsamp'])
                    print('Saved',name,k,r['source'],h['downloaded_bytes'],flush=True)
                    break
                except Exception:
                    if rep==2:raise
                    time.sleep(55)
            time.sleep(12)
        with np.load(dest) as a:
            meta.append(dict(window=name,scan=k,source=r['source'],url=r['url'],low_MHz=a['freq'][0],
                high_MHz=a['freq'][-1],tstart=a['mjd'].item(),step=a['step'].item(),
                sha256_power_ascending=hashlib.sha256(a['power'].astype('<f4').tobytes()).hexdigest()))
    pd.DataFrame(meta).to_csv(ROOT/'extension_inputs.csv',index=False)
def analyze():
    q,d,m=matches()
    frames,hdr=read()
    target=pd.read_csv(ROOT/'tracks.csv')
    results=[]
    for name in ('mlc4','mlc5','mlc7','mlc8'):
        base='mlc4' if name=='mlc5' else name
        ratio=NOMINAL[name]/1375.
        for r in q[q.candidate==name].itertuples():
            u=d[(d.scan==r.other_scan)&(abs(d.freq-BANDS[base]*1.e6)<=1000)&(d.drift!=0)]
            if not len(u):
                results.append(dict(candidate=name,scan=r.scan,source=r.source,status='missing'))
                continue
            z=u.nlargest(1,'snr').iloc[0]
            with np.load(SCR/f'anchor_{base}_{r.scan}.npz') as ar:
                assert abs(float(ar['mjd'])-r.tstart)<1.e-7 and abs(float(ar['step'])-r.tsamp)<1.e-6
                f0,v,s=reference(ar['freq'],ar['power'],float(z.freq),float(z.drift),r.tsamp)
            fp,vp=f0*ratio,v*ratio
            state=measure(frames[name][r.scan],r,fp,vp)
            out=dict(candidate=name,scan=r.scan,source=r.source,row=int(z.row),catalogue_hz=z.freq,catalogue_drift=z.drift,
                     fitted_hz=f0,fitted_drift=v,reference_z=s,predicted_hz=fp,predicted_drift=vp,**state)
            if r.scan%2==0:
                t=target[(target.scan==r.scan)&(target.candidate==name)].iloc[0]
                out.update(mid_error_hz=fp+vp*r.tsamp*8-(r.mid_MHz*1.e6+t.offset),drift_error=vp-t.slope)
            results.append(out)
    table=pd.DataFrame(results)
    table.to_csv(ROOT/'extension_test.csv',index=False)
    print(table[['candidate','scan','reference_z','mid_error_hz','drift_error','z','rank','top_shift']].round(4).to_string(index=False))
if __name__=='__main__':fetch();analyze()
