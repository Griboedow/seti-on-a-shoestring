"""Download public tables and preserve timestamps as integers on a common storage grid."""
import csv
from collections import Counter
from decimal import Decimal
import hashlib
from pathlib import Path
import re
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE / 'scratch'
SEC = 10**9
DAY = 86400*SEC
MIRROR = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={}&-out.all=1&-out.max=unlimited'
ZEN = 'https://zenodo.org/api/records/13889738/files/{}/content'
TABLES = {
    'fast22.tsv': ('FAST','J/ApJ/955/142',2,1076),
    'fast24.tsv': ('GBT','J/ApJS/278/49',2,437),
    'eff.tsv': ('EFF','J/A%2BA/709/A47',1,847)
}
NRT = {
    'log.txt': ('Observation%20times.txt','0ee30dce3ac6dbbba24037bed76b9671'),
    'nrt.csv': ('NRT_bursts_with_corrected_drift.csv','ae6028793d626f60769c6164eecd847d'),
    'supp.csv': ('Supplementary%20Material%20(online).csv','6c762d54d8dfee194d7bd029f1b77360')
}
SETS={'20220912A': ('F1','F2','N'), '20240114A': ('G','E1','E2')}
ROUND={'FAST':.0000864, 'NRT':.0001, 'GBT':.000864, 'EFF':.000864}

def table(file,rows):
    with (HERE/file).open('w',newline='',encoding='UTF-8') as f:
        writer=csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def read(file):
    with (HERE/file).open(encoding='UTF-8') as f:
        return list(csv.DictReader(f))

def download(key,url):
    import requests
    f=SCR/key
    if not f.exists():
        r=requests.get(url,timeout=(10,60))
        r.raise_for_status()
        f.write_bytes(r.content)
    return f.read_bytes()

def stamp(mjd):
    return int(round(Decimal(mjd)*DAY))

def window(site,tag,t,logged_start=None,exposure='',ambiguous=0):
    t=np.sort(np.array(t,dtype=np.int64))
    start=int(t[0] if logged_start is None else logged_start)
    dup=len(t)-len(np.unique(t))
    return dict(site=site,part=tag,day=start//DAY,start_ns=start%DAY,
                exposure_s=exposure,events=len(t),ambiguous=ambiguous,duplicates=dup,
                offsets_ns=' '.join(map(str,t-start)))

def build():
    SCR.mkdir(exist_ok=True)
    windows=[]
    manifest=[]
    for key,(site,cat,column,size) in TABLES.items():
        url=MIRROR.format(cat)
        lines=download(key,url).decode('utf-8').splitlines()
        data=[r.split('\t') for r in lines if r.split('\t')[0].strip().isdigit()]
        assert len(data)==size
        times=np.array([stamp(r[column]) for r in data])
        canonical='\n'.join(r[column].strip() for r in data).encode()
        manifest.append(dict(raw=key,url=url,hash_scope='MJD values in service order, LF joined',
                             sha256=hashlib.sha256(canonical).hexdigest()))
        for day in np.unique(times//DAY):
            if site=='FAST':
                tag='F1' if day<=59882 else 'F2'
            elif site=='GBT':
                tag='G'
            else:
                tag='X' if day<60439 else ('E1' if day==60439 else 'E2')
            windows.append(window(site,tag,times[times//DAY==day]))
    for key,(name,expected) in NRT.items():
        url=ZEN.format(name)
        raw=download(key,url)
        assert hashlib.md5(raw).hexdigest()==expected
        manifest.append(dict(raw=key,url=url,hash_scope='whole file',sha256=hashlib.sha256(raw).hexdigest()))
    log=[s.split() for s in (SCR/'log.txt').read_text().splitlines() if '2309+4842' in s]
    log=sorted((stamp(row[1]),float(row[2])) for row in log)
    supp={r['Burst ID']:stamp(r['Time of arrival (MJD)']) for r in read('scratch/supp.csv')}
    data=read('scratch/nrt.csv')
    assert len(log)==68 and len(supp)==len(data)==696
    assert {r['BurstID'] for r in data}==set(supp)
    groups=[[] for _ in log]
    bad=Counter()
    for r in data:
        raw=re.search(r'tstart_(.*?)_tcand_(.*?)_dm',r['Candidate name'])
        t=stamp(raw[1])+int(round(Decimal(raw[2])*SEC))
        i,=[index for index,(start,dur) in enumerate(log) if start<=t<=start+dur*SEC]
        groups[i].append(t)
        t2=supp[r['BurstID']]
        if abs(t-t2)>.433*SEC:
            assert t//DAY==t2//DAY
            bad[i]+=1
    for i,(start,dur) in enumerate(log):
        windows.append(window('NRT','N',groups[i],start,dur,bad[i]))
    table('sources.csv',manifest)
    table('sessions.csv',windows)

def load_groups(inclusive=False):
    out={part:[] for sets in SETS.values() for part in sets}
    for r in read('sessions.csv'):
        if r['part']=='X':
            continue
        if not inclusive and r['site']=='NRT' and (int(r['ambiguous'])+int(r['duplicates'])):
            continue
        t=np.fromstring(r['offsets_ns'],dtype='int64',sep=' ') if r['offsets_ns'] else np.empty(0,dtype='int64')
        assert len(t)==int(r['events'])
        if len(t):
            out[r['part']].append((ROUND[r['site']],t/SEC))
    return out

if __name__=='__main__':
    build()
    for key,vals in load_groups().items():
        print(key,'groups',len(vals),'entries',sum(len(t) for _,t in vals))
