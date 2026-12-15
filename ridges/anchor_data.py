"""Read the second radio band from the original Berkeley HDF5 products."""
from read_archive import *
import sys,time
sys.path.insert(0,str(ROOT.parent/'offcheck'))
from remote_h5 import cutout
def get_anchors():
    ix=pd.read_csv(ROOT.parent/'offcheck'/'archive_index.csv')
    rows=ix[ix.candidate=='mlc6'].sort_values('scan')
    assert len(rows)==6 and rows.scan.tolist()==list(range(6))
    for r in rows.to_dict('records'):
        k=r['scan'];dest=SCR/f'anchor{k}.npz'
        if dest.exists():continue
        for rep in range(3):
            try:
                freq,power,h=cutout(r,1375.006,4096,rows=range(16),cache=SCR/'anchor_ranges',limit=106_000_000)
                assert h['source_name']==r['source'] and abs(h['tstart']-r['mjd'])*86400<1.1
                assert power.shape==(16,4096) and np.all(np.diff(freq)>0)
                np.savez_compressed(dest,freq=freq,power=power,mjd=h['tstart'],step=h['tsamp'])
                print('Saved',k,r['source'],h['downloaded_bytes'],flush=True)
                break
            except Exception:
                if rep==2:raise
                time.sleep(45)
        time.sleep(10)
    checks=[]
    for r in rows.to_dict('records'):
        with np.load(SCR/f"anchor{r['scan']}.npz") as a:
            checks.append(dict(scan=r['scan'],source=r['source'],url=r['url'],low_MHz=a['freq'][0],
                high_MHz=a['freq'][-1],tstart=a['mjd'].item(),step=a['step'].item(),
                sha256_power_ascending=hashlib.sha256(a['power'].astype('<f4').tobytes()).hexdigest()))
    pd.DataFrame(checks).to_csv(ROOT/'anchor_inputs.csv',index=False)
if __name__=='__main__':get_anchors()
