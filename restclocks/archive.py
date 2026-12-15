"""Cache the two all-sky Gaia tables in source-ID order with ESA checksums."""
from pathlib import Path
import time,sys,hashlib,requests,json
from urllib.parse import urljoin
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
BASE='https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/'
NAMES={'light':'VariEclipsingBinary','motion':'VariRadVelStatistics'}
CLIENT=requests.Session()
CLIENT.headers.update({'User-Agent':'SETI-on-a-Shoestring / Gaia public bulk reader'})
def read(url,path,md5=None):
    if path.exists():
        if not md5 or hashlib.md5(path.read_bytes()).hexdigest()==md5:return path
    for attempt in range(6):
        try:
            time.sleep(.85 if attempt==0 else 10*attempt)
            r=CLIENT.get(url,timeout=(20,90))
            r.raise_for_status()
            if md5:
                assert r.content[:4]==b'PAR1' and r.content[-4:]==b'PAR1'
                assert hashlib.md5(r.content).hexdigest()==md5
            path.with_suffix('.tmp').write_bytes(r.content)
            path.with_suffix('.tmp').replace(path)
            return path
        except (requests.RequestException,AssertionError) as e:
            print(time.strftime('%H:%M:%S',time.gmtime()),path.name,attempt,type(e).__name__,flush=True)
            if attempt==5:raise
def files(label):
    name=NAMES[label]
    directory=SCR/label
    directory.mkdir(exist_ok=True)
    for line in (directory/'_MD5SUM.txt').read_text().splitlines():
        if not line.endswith('.parquet'):continue
        md5,relative=line.split()
        assert len(md5)==32 and relative.startswith('./data/region=')
        yield urljoin(BASE+name+'/',relative),directory/Path(relative).name,md5
def get(label):
    path=SCR/label
    path.mkdir(exist_ok=True)
    if label=='motion':assert (ROOT/'protocol.md').exists()
    listing=BASE+NAMES[label]+'/_MD5SUM.txt'
    m=read(listing,path/'_MD5SUM.txt')
    rows=list(files(label))
    assert len(set(q[1] for q in rows))==len(rows)>100
    size=0
    for i,(url,dest,md5) in enumerate(rows,1):
        size+=read(url,dest,md5).stat().st_size
        if i%50==0 or i in [1,len(rows)]:print(time.strftime('%H:%M:%S',time.gmtime()),label,i,len(rows),size,flush=True)
    record=dict(url=listing,sha256=hashlib.sha256(m.read_bytes()).hexdigest(),partitions=len(rows),bytes=size)
    (ROOT/f'{label}.json').write_text(json.dumps(record,indent=2)+'\n')
if __name__=='__main__':
    get('motion' if '--motion' in sys.argv else 'light')
