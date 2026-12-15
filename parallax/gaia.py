"""Archive queries for all Gaia DR4 flare times and source positions."""
from pathlib import Path
import sys, hashlib, json, time, requests, io, gzip
ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL = 'https://gea.esac.esa.int/tap-server/tap/sync'
QUERY = """SELECT f.source_id, g.ra, g.dec, g.ref_epoch, g.pmra, g.pmdec,
 g.phot_g_mean_mag, g.phot_rp_mean_mag, g.bp_rp, g.ruwe,
 f.num_flares, f.flares_time, f.relative_flux_g, f.relative_flux_rp,
 f.relative_flux_bp, f.flares_g_amplitude_error, f.flares_rp_amplitude_error
 FROM gaiadr4.vari_flaring_star AS f JOIN gaiadr4.gaia_source AS g
 ON f.source_id=g.source_id"""

def chunk(i):
    path = SCR/f'events_{i}.csv'
    query = QUERY + f' WHERE f.source_id >= {i*2*10**18} AND f.source_id < {(i+1)*2*10**18}'
    if not path.exists():
        for i in range(4):
            try:
                r = requests.post(URL,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',
                         MAXREC=110000,QUERY=query),timeout=(20,300))
                if r.status_code==400:
                    print(r.text[-600:],flush=True)
                    if i==3: raise ValueError(r.text[-600:])
                    time.sleep(25)
                    continue
                r.raise_for_status()
                assert r.content.startswith(b'source_id,'),r.content[:400]
                path.write_bytes(r.content)
                break
            except requests.RequestException as e:
                print(i,type(e).__name__,flush=True)
                if i==3:
                    raise
                time.sleep(20*(i+1))
    print(path.stat().st_size,hashlib.sha256(path.read_bytes()).hexdigest())
    return path

def retrieve():
    parts = [chunk(i) for i in range(4)]
    out = SCR/'combined.csv'
    with out.open('wb') as stream:
        for i,path in enumerate(parts):
            with path.open('rb') as f:
                if i:
                    next(f)
                stream.write(f.read().rstrip()+b'\n')
    return out

if __name__ == '__main__':
    print(retrieve().read_bytes()[:200])
