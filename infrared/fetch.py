"""Rebuild the local cache of infrared motion data from CDS, STScI and IPAC."""
from pathlib import Path
import io
import time
import hashlib
import requests
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
DATA.mkdir(exist_ok=True)
VIZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
CATALOGS = {
    'schneider':'J/ApJ/817/112/highpm',
    'newaw':'J/ApJ/783/122/table3',
    'motion':'J/ApJS/224/36/motionobj',
    'part1':'J/ApJS/224/36/table1',
    'luh':'J/ApJ/781/4/table1',
    'karpov':'J/A+A/695/A195',
    'census':'J/ApJS/271/55/table4',
}

def fetch(file_name, url, params=None):
    p = DATA / file_name
    if not p.exists():
        for retry in range(3):
            try:
                r = requests.get(url, params=params, timeout=150)
                r.raise_for_status()
                if b'#INFO\tError=' in r.content or len(r.content) < 200:
                    raise ValueError(f'Bad source response {r.url[:125]}')
                p.write_bytes(r.content)
                break
            except Exception:
                if retry == 2:
                    raise
                time.sleep(2**retry)
    return p

def viz(name):
    # VizieR sometimes emits separate headers for each submitted cone.
    lines = [l for l in (DATA/(name+'.tsv')).read_text(encoding='utf-8').splitlines()
             if l.strip() and not l.startswith('#')]
    if not lines:
        return pd.DataFrame()
    rows = [lines[0]] + [line for line in lines[1:] if line.split('\t',1)[0].strip().isdigit()]
    return pd.read_csv(io.StringIO('\n'.join(rows)),sep='\t',dtype=str,quoting=3,
                       keep_default_na=False).apply(lambda s:s.str.strip().replace('',None))

def number(frame, cols):
    for col in cols.split():
        frame[col] = pd.to_numeric(frame[col], errors='coerce')
    return frame

def motion_list():
    cols = '_RA _DE pmRA pmDE e_pmRA e_pmDE W1mag e_W1mag W2mag e_W2mag Jmag e_Jmag'
    frames=[]
    for name in ['schneider','newaw','motion','part1']:
        x = viz(name)[['WISEA']+cols.split()].copy()
        x['survey'] = name
        frames.append(number(x, cols))
    df = pd.concat(frames,ignore_index=True)
    assert df.WISEA.notna().all()
    return df.drop_duplicates('WISEA').reset_index(drop=True)

def new_list():
    k = viz('karpov')
    number(k,'RA_ICRS DE_ICRS pmRA pmDE PM e_PM W1 W2 e_W1 e_W2 J2MASS e_J2MASS JVHS e_JVHS JUHS e_JUHS JDENIS e_JDENIS')
    # J2016 coordinates back-propagated to an approximate AllWISE epoch.
    k['_RA'] = (k.RA_ICRS - 5.5*k.pmRA/3600/np.cos(np.radians(k.DE_ICRS))) % 360
    k['_DE'] = k.DE_ICRS - 5.5*k.pmDE/3600
    return k

def cones(frame, tag, arcsec):
    out = []
    for start in range(0,len(frame),80):
        batch = frame.iloc[start:start+80]
        coords = ''.join(f'{ra:.7f} {dec:+.7f}\n' for ra,dec in zip(batch._RA,batch._DE))
        params = {'-source':'II/328/allwise','-c':'<<\n'+coords,'-c.rs':arcsec,
                  '-out.add':'_q,_r','-out.max':'unlimited',
                  '-out':'AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag,snr1,snr2,snr3,snr4,chi2W1,chi2W2,chi2W3,chi2W4,nb,ccf,ex,qph'}
        name = f'{tag}_{start:03d}_'+hashlib.sha256(coords.encode()).hexdigest()[:10]
        fetch(name+'.tsv',VIZ,params)
        t = viz(name)
        if t.empty:
            continue
        t['row'] = t._q.astype(int)-1+start
        out.append(t)
    return pd.concat(out,ignore_index=True)

def red_motion():
    m = motion_list()
    return m[((m.W1mag-m.W2mag) >= 0.6) | m.e_W1mag.isna()].reset_index(drop=True)

def download():
    for tag,cat in CATALOGS.items():
        fetch(tag+'.tsv',VIZ,{'-source':cat, '-out.all':'','-out.max':'unlimited'})
    for i in [1,2,3,4]:
        fn=f'RSR-W{i}.txt'
        fetch(fn, 'https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/'+fn)
    fetch('vega.fits','https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits')
    for fn, band in [('2MASS.J.xml','2MASS/2MASS.J'),('MKO_J.xml','UKIRT/WFCAM.J')]:
        fetch(fn, 'https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID='+band)
    m=red_motion()
    print('AllWISE motion names, red or missing W1 error:',len(motion_list()),len(m),flush=True)
    t=cones(m,'red',1.0)
    print('AllWISE matched:',len(t),t.row.nunique(),flush=True)
    k=new_list()
    t=cones(k,'untimely',2.5)
    print('unTimely prior, AllWISE matches:',len(k),len(t),t.row.nunique(),flush=True)

if __name__ == '__main__':
    download()
