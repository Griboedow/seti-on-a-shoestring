"""Fetch only the predicted adjacent band in the six HIP 53350 observations."""
from catalog import *
import sys,time,hashlib
from datetime import datetime,timezone
sys.path.insert(0,str(ROOT.parent/'offcheck'))
import remote_h5
PATH=ROOT.parent/'returns'/'scratch'
records=pd.read_csv(ROOT.parent/'returns'/'archive.csv').query("star=='HIP53350'").reset_index(drop=True)
assert len(records)==6

def read(row,fetch=False):
    rec=dict(url=row.url,md5=row.md5,bytes=int(row.bytes))
    f,p,h=remote_h5.cutout(rec,(F+COARSE)*1.e-6,channels=65536,rows=range(16),
          cache=PATH/'ranges',limit=62_000_000 if fetch else 0)
    assert h['source_name'].upper()==row.source.upper()
    assert abs(h['tstart']-row.mjd)*86400<1.1
    assert abs(-h['foff']*1.e6*2**20-COARSE)<.00001
    return f*1.e6,p,h

def main():
    out=[]
    for row in records.itertuples():
        f,p,h=read(row,True)
        np.savez_compressed(SCR/f'{row.date}_{row.field}.npz',f=f,p=p,t=h['tstart'],dt=h['tsamp'])
        out.append(dict(date=row.date,field=row.field,scan=row.scan,name=row.source,mjd=h['tstart'],n=len(p),
                        first_hz=f[0],last_hz=f[-1],sha256=hashlib.sha256(p.astype('<f4',copy=False).tobytes()).hexdigest()))
        pd.DataFrame(out).to_csv(ROOT/'blocks.csv',index=False,float_format='%.15g')
        print(datetime.now(timezone.utc).isoformat(timespec='seconds'),row.date,row.field,h['downloaded_bytes'],flush=True)
        time.sleep(2.)
if __name__=='__main__':main()
