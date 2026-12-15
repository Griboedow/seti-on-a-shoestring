"""Fetch only the measured band and its predicted copy in ten archived scans."""
from adjacent import *
import traceback
sys.path.insert(0,str(ROOT.parent/'returns'))
import blocks

def run():
    manifest=[]
    for r in pd.read_csv(ROOT/'predictions.csv').itertuples():
        try:
            assert r.name==blocks.snap.name.loc[r.scan]
            rec=blocks.get_record(r.scan)
            if rec is None:
                print('no record',r.name)
                continue
            bands=[]
            for j,freq in enumerate([r.copy_hz,r.freq]):
                f,p,h=remote_h5.cutout(rec,freq*1.e-6,channels=65536,rows=range(16),
                                      cache=blocks.REMOTE,limit=115_000_000)
                assert h['source_name'].strip().upper()==r.name.upper()
                assert abs(h['tstart']-r.mjd)*86400<1.1
                assert np.isfinite(p).all()
                assert abs(f[len(f)//2]*1.e6-freq)<1.43
                bands.append((f*1.e6,p))
                manifest.append(dict(name=r.name,scan=r.scan,band=['weak','strong'][j],**rec,
                   mjd=h['tstart'],dt=h['tsamp'],step=-h['foff']*1.e6,first_hz=f[0]*1.e6,last_hz=f[-1]*1.e6,
                   sha256=hashlib.sha256(p.astype('<f4',copy=False).tobytes()).hexdigest()))
                pd.DataFrame(manifest).to_csv(ROOT/'transfers.csv',index=False,float_format='%.16g')
                print(blocks.now(),r.name,j,len(manifest),h['downloaded_bytes'],flush=True)
                if h['downloaded_bytes']:time.sleep(2.)
            assert np.max(abs(bands[1][0]-COARSE-bands[0][0]))<1.e-5
            np.savez_compressed(SCR/f'{r.name}.npz',x=bands[1][0]-r.freq,p=np.stack([a[1] for a in bands]),
                                dt=h['tsamp'],t=h['tstart'])
        except Exception:
            print(blocks.now(),'failed',r.name,flush=True)
            traceback.print_exc()
            time.sleep(5.)
if __name__=='__main__':run()
