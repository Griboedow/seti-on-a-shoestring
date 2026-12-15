"""Fetch only the selected HDF5 chunks. Hold back the third pair until the forecast."""
from coverage import ROOT,SCR,header,save,np,pd,sys,json,time
from remote_h5 import cutout
import hashlib

LOCK=['protocol.md','methods.md','align.py','coverage.py','retrieve.py','score.py','hits.py','power.py','test_beyond.py',
    'rays.csv','counts.json','archive.csv','early_files.csv','predictions.csv',
    '../twoframes/sky.py','../offcheck/remote_h5.py','../network/scans.csv']

def sha(p):
    return hashlib.sha256((ROOT/p).read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def verify(create=False):
    p=ROOT/'lock.json'
    if create:
        with p.open('x',newline='\n') as f:json.dump({k:sha(k) for k in LOCK},f,indent=2);f.write('\n')
    hashes=json.loads(p.read_bytes())
    assert sorted(LOCK)==sorted(hashes)
    for k,v in hashes.items():assert v==sha(k),k

def cache(key):
    return SCR/(key+'.npz')

def digest(y):
    return hashlib.sha256(y.astype('<f4').tobytes()).hexdigest()

def loaded(key):
    with np.load(cache(key),allow_pickle=False) as dat:
        return json.loads(dat['meta'].item()),dat['frequency'],dat['power']

def get(r):
    path=cache(r['key'])
    if path.exists():
        info,x,y=loaded(r['key'])
        assert digest(y)==info['sha256_power'] and info['md5_index']==r['md5']
        return info
    h=header(r)
    count=2*int(np.ceil(.2/abs(h['foff'])))
    assert 120000<count<170000
    f,p,meta=cutout(r,r['target_hz']/1e6,channels=count,rows=range(h['nt']),
                    cache=SCR/'ranges',limit=145_000_000)
    assert abs(meta['tstart']-h['tstart'])<1.e-9 and meta['nt']==h['nt']
    assert np.all(np.diff(f)>0) and np.isfinite(p).all()
    info=dict(**h,md5_index=r['md5'],sha256_power=digest(p),width=count,first_hz=f[0]*1.e6)
    with path.with_suffix('.tmp').open('wb') as file:
        np.savez(file,meta=json.dumps(info),frequency=f*1.e6,power=p)
    path.with_suffix('.tmp').replace(path)
    print(time.strftime('%H:%M:%S',time.gmtime()),r['key'],meta['downloaded_bytes'],flush=True)
    time.sleep(10.)
    return info

def run(late):
    if late:verify()
    plan=pd.read_csv(ROOT/'archive.csv')
    rows=plan[(plan.part>=4)==late].to_dict('records')
    found={}
    for trial in range(3):
        for r in rows:
            key=r['key']
            if key in found:continue
            try:found[key]=get(r)
            except Exception as e:
                print(time.strftime('%H:%M:%S',time.gmtime()),key,'ERROR',type(e).__name__,flush=True)
                if '--one' in sys.argv:raise
                time.sleep(50.)
            if '--one' in sys.argv:return
    assert len(rows)==len(found)
    if late:verify()
    dest=ROOT/('late_files.csv' if late else 'early_files.csv')
    save(pd.DataFrame([found[r['key']] for r in rows]),dest.with_suffix('.tmp'))
    dest.with_suffix('.tmp').replace(dest)
    print(len(found),'files',flush=True)

if __name__=='__main__':run('--late' in sys.argv)
