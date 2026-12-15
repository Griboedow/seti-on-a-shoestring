"""Read GUPPI byte ranges, without downloading entire scan files."""
import csv
import hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE / 'scratch'
SCR.mkdir(exist_ok=True)
FS = 2929687.5
S = 524288
N = 248000  # either side of nominal arrival (84.65 ms)
H = 6656
BLOCK = H + S*4*64
URL = 'http://blpd5.ssl.berkeley.edu/FRB121102/BLP{0}/blc{0}_guppi_57991_49905_DIAG_FRB121102_0011.{1:04d}.raw'
PULSES = (1, 13, 14, 15, 20)
def local(name, url):
    f = SCR / name
    if not f.exists():
        r = requests.get(url, timeout=40)
        r.raise_for_status()
        f.write_bytes(r.content)
    return f.read_text(encoding='UTF-8')

def spec(i):
    tab = local('csv', 'https://seti.berkeley.edu/frb-machine/Zhang_et_al_2018_CNN_Table_2.csv')
    r = next(r for r in csv.DictReader(tab.splitlines()) if int(r['Burst_index']) == i)
    n = round(float(r['Bary_TOA(sec)'])*FS)
    peak = float(r['peak_freqs'])*1000
    node = 15 if peak < 7064 else 14
    mid = 6970.21484375 + (15-node)*187.5
    k = max(0, min(52, round(26+(mid-peak)/2.9296875)))
    return n, node, k, mid

def read(part):
    node, b, offset, size = part
    path = SCR / f'{node}-{b}-{offset}-{size}.bin'
    url = URL.format(node,b//128)
    start = b%128*BLOCK + offset
    end = start+size-1
    if not path.exists():
        for attempt in range(3):
            try:
                with requests.get(url, headers={'Range':f'bytes={start}-{end}', 'Accept-Encoding':'identity'},
                                  stream=True, timeout=(10,60), allow_redirects=False) as r:
                    if r.status_code != 206 or r.headers.get('Content-Range') != f'bytes {start}-{end}/{BLOCK*128}':
                        raise ValueError((url, r.status_code, r.headers.get('Content-Range')))
                    payload = r.raw.read(size)
                    assert len(payload) == size
                    path.write_bytes(payload)
                    break
            except (requests.RequestException, ValueError, AssertionError):
                if attempt==2:
                    raise
    buf = path.read_bytes()
    assert len(buf)==size
    return buf, (node,b,start,size,hashlib.sha256(buf).hexdigest())

def fetch(i):
    n, node, k, mid = spec(i)
    parts = []
    headers = []
    for b in range((n-N)//S,(n+N-1)//S+1):
        a, z = max(n-N-b*S,0), min(n+N-b*S,S)
        blob, entry = read((node,b,0,H))
        headers.append(entry)
        h = {}
        for j in range(0,H,80):
            line = blob[j:j+80].decode('ascii')
            if line.startswith('END'):
                break
            if '=' in line:
                key, value = line.split('=',1)
                h[key.strip()] = value.strip().strip("'").strip()
        print(i, node, b, k, h['PKTIDX'], h['OBSFREQ'],h.get('NDROP'),flush=True)
        assert int(h['PKTIDX'])==b*16384 and abs(float(h['OBSFREQ'])-mid)<.001
        assert int(h['BLOCSIZE'])==64*S*4 and int(h['NBITS'])==8 and int(h['NPOL'])==4
        assert int(h['NDROP'])==0 and abs(float(h['TBIN'])*FS-1)<.00001
        assert int(h['STT_IMJD'])==57991 and int(h['STT_SMJD'])==49905
        parts.extend((node,b,H+4*(c*S+a),4*(z-a)) for c in range(k,k+12))
    with ThreadPoolExecutor(max_workers=5) as pool:
        out = list(pool.map(read,parts))
    with (HERE/f'slices_{i}.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['node','global_block','file_offset','bytes','sha256'])
        writer.writerows(headers+[e for _,e in out])
    return np.concatenate([np.frombuffer(b''.join(buf for buf,_ in out[j:j+12]),np.int8).reshape(12,-1,2,2)
                           for j in range(0,len(parts),12)],axis=1)

if __name__=='__main__':
    for i in PULSES:
        fetch(i)
