"""Acquire full frames only after the list of expected signals is frozen."""
from ccd import ROOT,SCR,np,pd,sys,time,hashlib,save
from ffi import cutout
import json

FILES = ['protocol.md','methods.md','aperture.md','flags.md','overlap.csv','ccd_files.csv',
         'predictions.csv','sequence.csv','ccd.py','ffi.py','images.py','measure.py','colours.csv',
         'short.md','short.csv','two_minutes.py','fast_plan.csv']

def verify(create=False):
    p = ROOT/'lock.json'
    digests = {name:hashlib.sha256((ROOT/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for name in FILES}
    if create:
        with p.open('x',newline='\n') as f:
            json.dump(digests,f,indent=2)
            f.write('\n')
    assert json.loads(p.read_bytes())==digests

def item(r):
    path = SCR/f'images_{r.source_id}_{r.event}.npz'
    if not path.exists():
        a = cutout(r.sector,r.camera,r.ccd,r.tdb,r.ra_now,r.dec_now)
        assert a['flux'].shape==(13,21,21)
        with path.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,**a)
        path.with_suffix('.tmp').replace(path)
        time.sleep(2.)
    with np.load(path,allow_pickle=False) as d:
        return {k:d[k] for k in d.files}

def run():
    verify()
    p = pd.read_csv(ROOT/'predictions.csv')
    found = {}
    for trial in range(3):
        for j,r in enumerate(p.itertuples()):
            if j in found:
                continue
            try:
                a = item(r)
                rows = [dict(source_id=r.source_id,event=r.event,offset=i-6,**{
                    k:a[k][i] for k in ('index','start','end','quality','url','sha256')}) for i in range(13)]
                found[j] = rows
                print(time.strftime('%H:%M:%S',time.gmtime()),j+1,r.source_id,a['quality'][6],flush=True)
            except Exception as e:
                print(j,type(e).__name__,str(e)[:150],flush=True)
                if '--one' in sys.argv or trial==2:
                    raise
                time.sleep(25)
            if '--one' in sys.argv:
                return
    verify()
    save(pd.DataFrame([v for j in range(len(p)) for v in found[j]]),'images.tmp')
    (ROOT/'images.tmp').replace(ROOT/'images.csv')

if __name__ == '__main__':
    if '--lock' in sys.argv:
        verify(True)
    else:
        run()
