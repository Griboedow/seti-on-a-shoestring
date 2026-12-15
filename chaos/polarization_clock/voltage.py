"""Small, authenticated-by-local-digest byte ranges in public GBT dual-linear GUPPI recordings."""
import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import time
import numpy as np

HERE=Path(__file__).resolve().parent
SCR=HERE/'scratch'
FS=2929687.5
S=524288
N=65536
H=6656
BLOCK=H+64*S*4
DM=560.57
KDM=4148.808*DM
FILES={
    '11A':(1,15,6970.21484375,49905,16.22782638296485),
    '11C':(11,15,6970.21484375,49905,285.43527661822736),
    '11O':(37,22,6220.21484375,49905,1142.4874789081514),
    '11Q':(43,22,6220.21484375,49905,1454.6557370340452),
    '12B':(56,14,7157.71484375,51723,2561.2809852696955)
}
BANDS=np.array([np.arange(i,i+14) for i in [1,17,33,49]])
def table(name,rows):
    with (HERE/name).open('w',newline='',encoding='UTF-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def records(name):
    with (HERE/name).open(encoding='UTF-8') as f:
        return list(csv.DictReader(f))

def url(key,b):
    _,node,_,st,_=FILES[key]
    folder='FRB121102_2' if node>=20 else 'FRB121102'
    return (f'http://blpd5.ssl.berkeley.edu/{folder}/BLP{node}/blc{node}_guppi_57991_{st}'
            f'_DIAG_FRB121102_00{key[:2]}.{b//128:04d}.raw')

def centres(key):
    _,node,mid,st,t=FILES[key]
    f=mid+(31.5-BANDS.ravel())*FS/1e6
    toa=t-(st-49905)+.04428-.000088*(t-16.227826)+KDM*(f**-2-7017.09**-2)
    return f,toa*FS

def spans(key):
    blocks=set()
    parts=[]
    _,locations=centres(key)
    for channel,t in zip(BANDS.ravel(),np.rint(locations).astype(int)):
        for b in range((t-N)//S,(t+N-1)//S+1):
            blocks.add(int(b))
            start=max(0,t-N-b*S)
            stop=min(S,t+N-b*S)
            parts.append((key,int(b),int(channel),int(H+4*(channel*S+start)),int((stop-start)*4)))
    return [(key,b,-1,0,H) for b in sorted(blocks)]+parts

def check_header(key,b,payload):
    meta={}
    for i in range(0,H,80):
        card=payload[i:i+80].decode('ascii')
        if card.startswith("END"):
            break
        if '=' in card:
            k,v=card.split('=',1)
            meta[k.strip()]=v.strip().strip("'").strip()
    _,node,mid,st,_=FILES[key]
    assert meta['FD_POLN']=='LIN' and meta['OBS_MODE']=='RAW'
    for k,v in dict(OBSFREQ=mid,STT_IMJD=57991,STT_SMJD=st,BLOCSIZE=64*S*4,
                    NBITS=8,NPOL=4,OBSNCHAN=64,CHAN_BW=-FS/1.e6,PKTIDX=b*16384,
                    NDROP=0,OVERLAP=0,DIRECTIO=1).items():
        assert float(meta[k])==v,(k,meta[k],v)
    assert abs(float(meta['TBIN'])*FS-1)<1e-8

def get(job,offline=False):
    key,b,ch,offset,n=job
    start=b%128*BLOCK+offset
    stop=start+n-1
    dest=SCR/f'{key}_{b}_{ch}_{start}_{n}.bin'
    link=url(key,b)
    if not dest.exists() and not offline:
        import requests
        for attempt in range(4):
            try:
                hdr={'Range':f'bytes={start}-{stop}','Accept-Encoding':'identity'}
                with requests.get(link,headers=hdr,stream=True,timeout=(8,30),allow_redirects=False) as r:
                    if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{stop}/{BLOCK*128}':
                        raise IOError((r.status_code,r.headers.get('Content-Range'),link))
                    blob=r.content
                    if len(blob)!=n:
                        raise IOError('short range')
                    dest.write_bytes(blob)
                    break
            except OSError:
                if attempt==3:
                    raise
                time.sleep(2**attempt)
    blob=dest.read_bytes()
    assert len(blob)==n
    if ch==-1:
        check_header(key,b,blob)
    return dict(pulse=key,block=b,channel=ch,start=start,bytes=n,sha256=sha256(blob).hexdigest()),blob

def fetch(key,offline=False):
    jobs=spans(key)
    if not offline:
        SCR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        out=list(pool.map(lambda j:get(j,offline),jobs))
    payload=b''.join(blob for r,blob in out if r['channel']!=-1)
    raw=np.frombuffer(payload,np.int8).reshape(len(BANDS.ravel()),2*N,2,2)
    return [r for r,_ in out],raw

def pilot(key,raw):
    power=np.sum(raw.astype('float32')**2,axis=(2,3))
    norm=power.mean(axis=1,keepdims=True)
    av=(power/norm).mean(axis=0)
    cs=np.cumsum(np.r_[0.,av],dtype=float)
    tests=np.arange(1024,2*N-1024,64)
    peaks=cs[tests+512]-cs[tests-512]
    med=np.median(peaks)
    snr=(peaks.max()-med)/(1.4826*np.median(abs(peaks-med)))
    peak=int(tests[peaks.argmax()])
    print(key,"power excess",round(snr,1),"offset ms",round(1000*(peak-N)/FS,4),
          "clip fraction",float(np.mean((raw<=-127)|(raw>=127))),flush=True)

if __name__=='__main__':
    rows=[]
    for key in FILES:
        rec,raw=fetch(key)
        rows+=rec
        pilot(key,raw)
    table('ranges.csv',rows)
    table('files.csv',[dict(pulse=k,number=i,node=node,mid_mhz=mid,start_s=st,arrival_s=t,global_block=b,source=url(k,b))
                       for k,(i,node,mid,st,t) in FILES.items() for b in sorted({job[1] for job in spans(k)})])
