"""Extract phase-window means from two frequency-averaged MeerKAT pulse stacks.
Python 3 + NumPy + Astropy. Runtime download is capped at two ZIP slices, ~28.4 MB total.
Keith, M. (2026), Thousand Pulsar Array Single Pulse Census Data (CC BY 4.0).
https://doi.org/10.5281/zenodo.18980772
"""
import hashlib
import io
import json
from pathlib import Path
import struct
from urllib.request import Request, urlopen
import zlib
import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SOURCES = [
    ('01_J0034-0721_J0838-2621.zip',2863861468,2885781820,
     'b863ec1b6691951186dfdb5fcc299df85b7c032e65e172d77d54993037f7df88'),
    ('02_J0840-5332_J1104-6103.zip',1197615780,1204046666,
     '90538aaa0718861f03971f4bc5868a8dfbc77902883bbe134459a5edaf17538e'),
]


def read_stack(source):
    archive, low, high, sha = source
    path = HERE / (archive[:2]+'.segment')
    if path.exists():
        data = path.read_bytes()
    else:
        url = 'https://zenodo.org/api/records/18980772/files/'+archive+'/content'
        req = Request(url, headers={'Range':'bytes=%d-%d'%(low,high)})
        with urlopen(req, timeout=100) as response:
            if response.status != 206:
                raise RuntimeError('Range request was not honored')
            data = response.read(high-low+1)
    if hashlib.sha256(data).hexdigest()!=sha:
        raise ValueError('Source bytes did not match SHA-256')
    pos, stacks, times = 0, [], []
    while data[pos:pos+4] == b'PK\x03\x04':
        m = struct.unpack_from('<4s5H3I2H', data, pos)
        name = data[pos+30:pos+30+m[9]].decode()
        start = pos+30+m[9]+m[10]
        pos = start+m[7]
        if not name.endswith(('.spCF','pipeline_info.json')):
            continue
        assert m[3] == 8
        blob = zlib.decompress(data[start:pos], -15)
        assert zlib.crc32(blob)==m[6]
        if name.endswith('.json'):
            meta = json.loads(blob)
            break
        with fits.open(io.BytesIO(blob)) as hd:
            h, d = hd[0].header, hd['SUBINT'].data
            assert hd['SUBINT'].header['POL_TYPE']=='IQUV'
            assert np.all(d['DAT_WTS']>0)
            t = h['STT_IMJD']*86400.+h['STT_SMJD']+h['STT_OFFS']+d['OFFS_SUB']
            times.append(t)
            raw = d['DATA'][:,0,0].astype(float)
            stacks.append(raw*d['DAT_SCL'][:,0,None]+d['DAT_OFFS'][:,0,None])
    a = np.concatenate(stacks,axis=0)
    dt = np.diff(np.concatenate(times))
    assert np.max(np.abs(dt/np.median(dt)-1))<0.01
    assert a.shape==(meta['npulses'],1024) and np.isfinite(a).all()
    return a, meta


def extract(source):
    a, meta = read_stack(source)
    psr = meta['psr']['name']
    lo,hi = np.ceil(np.array(meta['windows']['on'][0])*1024).astype(int)
    # Reference before the main pulse. Two equal response gates strictly
    # after its end, within the same rotation. All bounds exclude the end.
    gates = [(lo,hi),(64,128),(hi+64,hi+96),(hi+160,hi+192)]
    off = np.zeros(1024,dtype=bool)
    for left,right in meta['windows']['off']:
        off[np.arange(int(np.ceil(left*1024)),int(np.ceil(right*1024)))%1024]=True
    assert all(r<=1024 and np.all(off[l:r]) for l,r in gates[1:])
    means = np.stack([a[:,l:r].mean(1) for l,r in gates],axis=1)
    print(psr,meta['input_data']['utc'],a.shape,gates)
    return psr,means


if __name__=='__main__':
    np.savez_compressed(HERE/'windows.npz', **dict(extract(src) for src in SOURCES))
