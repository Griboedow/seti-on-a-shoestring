"""Gaia only. Retrieve orbital elements and G magnitudes, never infrared positions."""
from pathlib import Path
import io,time,hashlib
import pandas as pd
import requests

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
Q_ORB="""SELECT n.source_id,n.solution_type,n.ra,n.dec,n.pmra,n.pmdec,
  n.parallax,n.parallax_error,n.period,n.period_error,n.t_periastron,n.eccentricity,
  n.semi_major_axis,n.semi_major_axis_error,n.inclination,n.arg_periastron,n.pos_ascending_node
  FROM gaiadr4.nss_two_body_orbit AS n
  WHERE n.semi_major_axis>=5 AND n.parallax>=5 AND n.period BETWEEN 180 AND 1900
    AND n.eccentricity<0.85 AND n.solution_type IN ('Orbital','AstroSpectroSB1')"""
Q_G="""SELECT source_id,ref_epoch,phot_g_mean_mag FROM gaiadr4.gaia_source
       WHERE phot_g_mean_mag BETWEEN 8 AND 17 AND source_id IN ({})"""
def query(sql):
    q=' '.join(sql.split())
    key=hashlib.sha256(q.encode()).hexdigest()[:16]
    out=SCR/('gaia_'+key+'.csv')
    for j in range(3):
        if out.exists():break
        try:
            r=requests.post(TAP,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',
                            MAXREC=100000,QUERY=q),timeout=(20,230))
            if r.status_code==400:raise ValueError(r.text[:700])
            r.raise_for_status()
            assert r.content.startswith(b'source_id,'),r.content[:180]
            out.write_bytes(r.content)
            break
        except requests.RequestException:
            if j==2:raise
            print('Retrying Gaia',key,j+1,flush=True)
            time.sleep(180*(j+1))
    body=out.read_bytes()
    d=pd.read_csv(io.BytesIO(body),dtype={'source_id':str})
    assert len(d)<100000 and d.source_id.str.isdigit().all()
    return d.sort_values('source_id'),hashlib.sha256(body).hexdigest()


def fetch():
    d,_=query(Q_ORB)
    print(len(d),'NSS solutions',flush=True)
    ids=sorted(d.source_id.unique())
    mag=[]
    for i in range(0,len(ids),520):
        block=ids[i:i+520]
        m,_=query(Q_G.format(','.join(block)))
        assert m.source_id.isin(block).all()
        mag.append(m)
        print(i,len(m),flush=True)
        time.sleep(2.)
    a=d.merge(pd.concat(mag),on='source_id',validate='many_to_one')
    return a,hashlib.sha256(a.to_csv(index=False,lineterminator='\n').encode()).hexdigest()

if __name__=='__main__':
    d,h=fetch()
    print(len(d),h)
    print(d.ref_epoch.unique())
