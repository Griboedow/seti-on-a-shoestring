"""One frequency block in the six 5 June 2016 scans, no whole files."""
from forecast import ROOT,SCR,top,step,dt,N,last,pd,np
import sys,time,hashlib
from datetime import datetime,timezone
sys.path.insert(0,str(ROOT.parent/'offcheck'))
from remote_h5 import cutout

records=pd.read_csv(ROOT.parent/'offcheck'/'archive_index.csv').query("candidate=='mlc7'").sort_values('scan')

def read(j,download=False):
    row=records.iloc[j]
    assert int(row.scan)==j
    k=248*N+N//2-1
    f,p,h=cutout(row.to_dict(),(top-k*step)*1.e-6,channels=N,rows=range(16),cache=SCR/'ranges',
                 limit=60_000_000 if download else 0)
    assert h['first_native_index']==249*N-1
    assert h['source_name']==last.source[j] and abs(h['tstart']-last.tstart[j])<1.e-8
    assert np.isclose(h['tsamp'],dt) and np.isclose(-h['foff']*1.e6,step)
    assert p.shape==(16,N) and np.isfinite(p).all()
    return f*1.e6,p,h

if __name__=='__main__':
    out=[]
    for j in range(6):
        f,p,h=read(j,True)
        print(datetime.now(timezone.utc).isoformat(timespec='seconds'),j,h['source_name'],h['downloaded_bytes'],flush=True)
        out.append(dict(scan=j,source=h['source_name'],mjd=h['tstart'],first_hz=f[0],last_hz=f[-1],channels=N,
                        samples=p.size,sha256=hashlib.sha256(p.astype('<f4',copy=False).tobytes()).hexdigest()))
        pd.DataFrame(out).to_csv(ROOT/'blocks.csv',index=False,float_format='%.15g')
        time.sleep(2)
