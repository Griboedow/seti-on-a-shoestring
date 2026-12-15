"""Fine-channel coherencies from the six previously acquired GBT byte sequences."""
from pathlib import Path
from hashlib import sha256
import csv
import json
import sys
import numpy as np
from scipy import fft

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'polarization_angle'
sys.path.insert(0,str(HERE.parent/'maser_targets'))
import source as raw

STAGES = 'ABC'
FIELDS = ('W3','HIP9480')
NFFT = 8192
AVG = 4
DF = raw.FS/NFFT
TICK = AVG/DF
BIN = 4014
BINS = BIN + np.arange(-24,-12)
FREQ = np.stack((BINS,BINS-128))
SEQUENCE = dict(A=1,B=6,C=12)
LENGTH = 516608
BLOCKS = range(16,80)


def records(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def write(path,rows):
    with (HERE/path).open('w',encoding='utf8',newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def shift(stage):
    cells,rem = divmod((SEQUENCE[stage]-1)*128*LENGTH,AVG*NFFT)
    assert rem==0
    return cells


def read(stage,field,offline):
    row, = [r for r in records(OLD/'files.csv') if r['stage']==stage and r['target']==field]
    assert int(row['seq'])==SEQUENCE[stage] and int(row['node'])==3
    manifest = records(OLD/f'{stage}_{field}_ranges.csv')
    payload = []
    for (k,c),r in zip(((k,c) for k in BLOCKS for c in (-1,7)),manifest,strict=True):
        assert (r['id'],int(r['block']),int(r['channel']))==(row['id'],k,c)
        start,end = raw.offsets(row,k,c)
        assert (start,end)==(int(r['first']),int(r['last']))
        dest = OLD/'scratch'/f"{row['id']}_{k}_{c}.bin"
        if not dest.exists() and not offline:
            # Keep any freshly retrieved ranges within this experiment's scratch.
            dest = HERE/'scratch'/dest.name
            if not dest.exists():
                import requests
                dest.parent.mkdir(exist_ok=True)
                header = {'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'}
                with requests.get(row['url'],headers=header,timeout=(10,45),stream=True) as resp:
                    if resp.status_code!=206 or resp.headers.get('Content-Range')!=f"bytes {start}-{end}/{row['size']}":
                        raise IOError('Expected exact byte range')
                    blob = resp.content
                    if sha256(blob).hexdigest()!=r['sha256']:
                        raise IOError('Unexpected range digest')
                    dest.write_bytes(blob)
        if not dest.exists():
            dest = HERE/'scratch'/dest.name
        b = dest.read_bytes()
        assert len(b)==end-start+1 and sha256(b).hexdigest()==r['sha256']
        if c<0:
            assert raw.header(row,128*SEQUENCE[stage]+k,b)==int(r['packet'])
        else:
            assert len(b)==LENGTH
            payload.append(b)
    return payload


def reduce(stage,field,offline=True):
    payload = read(stage,field,offline)
    pieces = []
    for j in range(0,len(payload),16):
        data = raw.decode(b''.join(payload[j:j+16]),True).reshape(-1,NFFT,2)
        slices = fft.fft(data,axis=1,norm='ortho')[:,FREQ,:]
        pieces.append(slices)
    samples = np.concatenate(pieces,axis=0).astype(complex)
    assert samples.shape==(4036,2,12,2)
    a,b = samples[...,0],samples[...,1]
    aa,bb = abs(a)**2,abs(b)**2
    z = (a*b.conj()).reshape(-1,AVG,2,12).mean(axis=1)
    return dict(cross=z,power=np.stack((aa.mean(axis=0),bb.mean(axis=0))),
                example=samples[:64],yy=bb[:,0].reshape(-1,AVG,12).mean(axis=1).astype('f4'))


def data(stage,field):
    with np.load(HERE/f'{stage}_{field}.npz',allow_pickle=False) as f:
        return {k:f[k] for k in f.files}


def store(stage,field,offline=True):
    now = reduce(stage,field,offline)
    dest = HERE/f'{stage}_{field}.npz'
    if not dest.exists():
        np.savez_compressed(dest,**now)
    for k,v in data(stage,field).items():
        np.testing.assert_allclose(now[k],v,rtol=1.e-6,atol=1.e-8)
    return now


def geometry(stage,field,d):
    xx,yy = d['power']
    c = d['cross'].mean(axis=0)
    rho = abs(c)/np.sqrt(xx*yy)
    power = xx+yy
    ratio = power[0,4:8].sum()/power[1,4:8].sum()
    return dict(stage=stage,field=field,contrast=ratio,min_coherence=rho[0].min(),
                central_coherence=rho[0,4:8].mean(),control_coherence=rho[1].mean(),
                qualified=bool(ratio>=2 and rho[0].min()>=.30))


def pilot(d):
    x,y = d['power']
    c = d['cross'].mean(axis=0)
    return [dict(bin=k,baseband_hz=k*DF,offset=k-BIN,triplet=j%4,
                 region=['lower','center','upper'][j//4],power=x[0,j]+y[0,j],
                 control=x[1,j]+y[1,j],coherence=abs(c[0,j])/np.sqrt(x[0,j]*y[0,j]),
                 angle_deg=np.angle(c[0,j],deg=True)) for j,k in enumerate(BINS)]
