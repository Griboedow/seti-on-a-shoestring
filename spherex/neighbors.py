"""Independent field-source checks on coarsely sampled SPHEREx stamps."""
import io,requests,hashlib,sys,json
import numpy as np,pandas as pd
from collect import SCR,ROOT,targets
from astropy.coordinates import SkyCoord
from astropy import units as u
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def cone(cat,cols,name):
    x=targets()
    coords=''.join(f'{r.ra25:.8f} {r.dec25:+.8f}\n' for r in x.itertuples())
    q={'-source':cat,'-c':'<<\n'+coords,'-c.rs':40,'-out.add':'_q,_r','-out.max':'unlimited','-out':cols}
    path=SCR/(name+'.tsv')
    if not path.exists():
        r=requests.get(VIZ,params=q,timeout=100)
        r.raise_for_status()
        assert b'#INFO\tError=' not in r.content
        path.write_bytes(r.content)
    text=[l for l in path.read_text(encoding='utf-8').splitlines() if l.strip() and not l.startswith('#')]
    rec=[text[0]]+[l for l in text[1:] if l.split('\t')[0].strip().isdigit()]
    d=pd.read_csv(io.StringIO('\n'.join(rec)),sep='\t',dtype=str,quoting=3).apply(lambda v:v.str.strip())
    d['CWISE']=x.loc[d['_q'].astype(int)-1,'CWISE'].to_numpy()
    print(name,len(d),d.columns.tolist(),hashlib.sha256(path.read_bytes()).hexdigest())
    return d
def measure():
    tm=cone('II/246/out','2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,Kmag,Qflg','tmass')
    ga=cone('I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,RPmag','gaia')
    for d,columns in [(ga,'RA_ICRS DE_ICRS pmRA pmDE Gmag RPmag'),(tm,'RAJ2000 DEJ2000 Jmag e_Jmag Hmag Kmag')]:
        for c in columns.split():d[c]=pd.to_numeric(d[c],errors='coerce')
    ga['ra25']=ga.RA_ICRS+9.75*ga.pmRA.fillna(0)/3.6e6/np.cos(np.deg2rad(ga.DE_ICRS))
    ga['de25']=ga.DE_ICRS+9.75*ga.pmDE.fillna(0)/3.6e6
    rows=[]
    for r in targets().itertuples():
        t=tm[tm.CWISE==r.CWISE].dropna(subset=['e_Jmag','Jmag'])
        g=ga[ga.CWISE==r.CWISE]
        c=SkyCoord(r.ra25,r.dec25,unit='deg')
        d=c.separation(SkyCoord(g.ra25,g.de25,unit='deg')).arcsec
        j=c.separation(SkyCoord(t.RAJ2000,t.DEJ2000,unit='deg')).arcsec
        pred=SkyCoord(r.RA_ICRS-16*r.pmRA/3600/np.cos(np.deg2rad(r.DE_ICRS)),r.DE_ICRS-16*r.pmDE/3600,unit='deg')
        trail=pred.separation(SkyCoord(t.RAJ2000,t.DEJ2000,unit='deg')).arcsec
        keep=(trail>=2)
        def closest(x):return float(x.min()) if len(x) else np.nan
        rows.append(dict(CWISE=r.CWISE,nearest_Gaia=closest(d),gaia_12=int((d<12).sum()),
            nearest_2MASS_J=closest(j[keep]),tmass_12=int((keep&(j<12)).sum()),bright_J_20=t.Jmag[keep&(j<20)].min(),
            old_match=int((trail<2.).sum()),J_old=t.Jmag[trail<2].min(),gaiaG_12=g.Gmag[d<12].min(),
            gaia_id=g.Source.iloc[np.argmin(d)] if len(d) else '',tmass_id=t['2MASS'].iloc[np.argmin(j)] if len(j) else ''))
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'neighbors.csv',index=False)
    print(d.iloc[:9,:6].round(2).to_string(index=False))
if __name__=='__main__':measure()
