"""Build the frozen cohort and download DR24 light curves, including bad epochs."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import sys
import time
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
IOP = 'https://content.cld.iop.org/journals/0004-637X/'
OBS = IOP+'1006/1/112/revision1/apjae82f4t1_mrt.txt'
CLOCK = IOP+'996/1/82/revision2/apjae0c0ft2_mrt.txt'
ZTF = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'


def fetch(task):
    name,url = task
    p = SCR/name
    if not p.exists():
        for i in range(4):
            time.sleep(.65*2**i)
            try:
                r = requests.get(url,timeout=(15,240))
                r.raise_for_status()
                if url.startswith(ZTF) and not r.content.startswith(b'oid,expid'):
                    raise ValueError(r.content[:100])
                p.write_bytes(r.content)
                break
            except (ValueError,requests.RequestException) as e:
                print(name,str(e)[:140],flush=True)
                if i==3 or getattr(getattr(e,'response',None),'status_code',0) in (403,429):
                    raise
    data = p.read_bytes()
    print(name,len(data),flush=True)
    return dict(name=name,url=url,nbytes=len(data),sha256=sha256(data).hexdigest())


def cohort():
    x = pd.read_fwf(SCR/'observables.txt',skiprows=23,
        colspecs=[(0,9),(10,38),(39,49),(50,60),(61,68),(69,76),(84,101),
                  (102,107),(108,116),(117,124),(125,283),(284,328)],
        names='tic gaia ra dec tmag gmag contam high pc ruwe sectors aliases'.split())
    y = pd.read_fwf(SCR/'orbits.txt',skiprows=19,
        colspecs=[(0,9),(10,19),(20,29),(30,36),(37,43),(44,50),(51,57),(58,64)],
        names='tic period btjd depth sec phase width width2'.split())
    d = x.drop_duplicates('tic',keep=False).merge(y.drop_duplicates('tic',keep=False),
                                                  on='tic',validate='one_to_one')
    cut = ((d.dec>0)&(d.gmag>14)&(d.gmag<17.5)&(d.ruwe<1.4)&(d.contam<=.5)&~d.high
           &d.period.between(.25,3.)&d.depth.between(.2,.6)&(d.width/d.period).between(.03,.20)
           &d.phase.between(.35,.65)&d.sec.between(.05,.6)&(d.width2/d.period).between(.02,.2))
    assert cut.sum()==89
    return d[cut].sort_values('tic')


def cone(r,control=False):
    radius = 90 if control else 2
    params = dict(CIRCLE=f'{r.ra:.8f} {r.dec:.8f} {radius/3600:.9f}',TIME='58194 60970',FORMAT='csv')
    if control:
        params.update(BANDNAME=r.band[-1],TIME=f'{int(r.mjd)-180} {int(r.mjd)+181}')
        # The unrestricted requests for these two fields repeatedly
        # timed out. The baseline already needs >=10 usable measurements.
        if r.tic in (5348959,39832537):
            params['NOBS_MIN'] = 10
    return ('field_' if control else '')+str(r.tic)+'.csv',requests.Request('GET',ZTF,params=params).prepare().url


def main(control=False):
    SCR.mkdir(exist_ok=True)
    if control:
        rec = []
        dest = ROOT/'field_inputs.csv'
        targets = pd.read_csv(ROOT/'field_selection.csv')
    else:
        rec = [fetch(('observables.txt',OBS)),fetch(('orbits.txt',CLOCK))]
        dest = ROOT/'inputs.csv'
        targets = cohort()
        targets.to_csv(ROOT/'sample.csv',index=False)
    with ThreadPoolExecutor(3) as pool:
        rec.extend(pool.map(fetch,[cone(r,control) for r in targets.itertuples()]))
    d = pd.DataFrame(rec)
    if dest.exists():
        pd.testing.assert_frame_equal(d,pd.read_csv(dest))
    else:
        d.to_csv(dest,index=False)


if __name__=='__main__':
    main('--fields' in sys.argv)
