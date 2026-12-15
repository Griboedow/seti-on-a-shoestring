"""Read the eight fixed spectrograms as literal byte arrays, without deserializing objects."""
from pathlib import Path
import pickletools,struct,hashlib,requests
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://raw.githubusercontent.com/PetchMa/ML_GBT_SETI/5f9c006a2960683969d9face28119af4d5b410b5/data_archive/top_8_data.pkl'
SHA='7ac4c68c552f6806bdf6bea52d0512190dc79780abefb383b817829ae131fe72'
def get():
    p=SCR/'top_8_data.pkl'
    if not p.exists():
        r=requests.get(URL,timeout=140)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==SHA
        p.write_bytes(r.content)
    b=p.read_bytes()
    if hashlib.sha256(b).hexdigest()!=SHA:raise ValueError('Archive changed')
    return b
def read():
    # The pinned file stores eight C-order (6,16,1,4096) little-endian float32
    # arrays and literal per-scan scalar fields. Never invoke pickle.load.
    b=get()
    frames={};lohi={};info=[];key=''
    for op,a,_ in pickletools.genops(b):
        if op.name=='SHORT_BINUNICODE':
            if a in [f'mlc{i}' for i in range(1,9)]:name=a;lohi[name]=[]
            if key=='source_name':
                assert a.startswith('HIP')
                row['source']=a;key=''
            if a in ('foff','fch1','tstart','tsamp','source_name'):key=a
            if a=='fch1':
                row=dict(candidate=name,scan=len(info)%6)
                info.append(row)
        if op.name=='BYTEARRAY8':
            assert len(a)==6*16*4096*4
            frames[name]=np.frombuffer(a,dtype='<f4').reshape(6,16,4096)[:,:,::-1]
        if op.name=='BINFLOAT' and a>1000:lohi[name].append(a)
        if op.name=='SHORT_BINBYTES' and len(a)==8 and key in ('foff','fch1','tstart','tsamp'):
            row[key]=struct.unpack('<d',a)[0]
            key=''
    d=pd.DataFrame(info)
    assert len(d)==48 and not d.isna().any().any() and len(frames)==8
    for name,q in d.groupby('candidate'):
        assert len(q)==6 and q.source.values[0]==q.source.values[2]==q.source.values[4]
        assert len(lohi[name])==2 and q.foff.max()<0 and q.foff.nunique()==q.tsamp.nunique()==1
        assert np.all(np.diff(q.tstart.values)*86400>16*q.tsamp.values[0])
    d['channel_hz']=-d.foff*1.e6
    d['low_MHz']=d.candidate.map({k:v[0] for k,v in lohi.items()})
    d['high_MHz']=d.candidate.map({k:v[1] for k,v in lohi.items()})
    d['mid_MHz']=(d.low_MHz+d.high_MHz)/2
    d['start_seconds']=(d.tstart-d.groupby('candidate').tstart.transform('min'))*86400.
    return frames,d
if __name__=='__main__':
    frames,d=read()
    d.to_csv(ROOT/'headers.csv',index=False)
    for k,g in d.groupby('candidate'):
        print(k,g.source.iloc[0],round(g.mid_MHz.iloc[0],6),g.channel_hz.iloc[0],g.tsamp.iloc[0],round(g.tstart.iloc[0],7),np.rint(g.start_seconds).astype(int).tolist())
