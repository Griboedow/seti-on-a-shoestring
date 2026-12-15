"""Cache public K2-18 spectra and the tabulated velocity corrections on the same disk."""
from catalogue import ROOT,SCR,pd
import hashlib,requests,time,zipfile,os
from datetime import datetime,timezone

BASE='https://carmenes.cab.inta-csic.es/gto/getDR1DataPublic.action'
NAME='J11302+076'
ARCHIVE=SCR/'J11302+076_VIS.zip'
VELOCITY=SCR/'J11302+076_SERVAL+RACOON.csv'

def fetch(path):
    if not path.exists():
        p=path.with_suffix('.part')
        with requests.get(BASE,params={'id':path.name},stream=True,timeout=(20,180)) as r:
            r.raise_for_status()
            print(r.status_code,r.headers.get('Content-Type'),r.headers.get('Content-Length'),flush=True)
            with p.open('wb') as f:
                for i,chunk in enumerate(r.iter_content(2**20)):
                    f.write(chunk)
                    if f.tell()//2**27 != (f.tell()-len(chunk))//2**27:
                        print(datetime.now(timezone.utc),f.tell()//2**20,'MiB',flush=True)
                    assert f.tell()<4*1024**3
        assert p.stat().st_size>1000
        if path==ARCHIVE:assert zipfile.is_zipfile(p)
        if path==VELOCITY:assert b'<html' not in p.read_bytes()[:500].lower()
        p.replace(path)
    with path.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    url=requests.Request('GET',BASE,params={'id':path.name}).prepare().url
    return dict(name=path.name,url=url,bytes=path.stat().st_size,sha256=sha)

if __name__=='__main__':
    rows=[fetch(p) for p in (VELOCITY,ARCHIVE)]
    pd.DataFrame(rows).to_csv(ROOT/'carmenes_files.csv',index=False)
    with zipfile.ZipFile(ARCHIVE) as f:
        print(len(f.infolist()),'files',sum(g.file_size for g in f.infolist()),'bytes')
        print([i.filename for i in f.infolist()[:3]])
