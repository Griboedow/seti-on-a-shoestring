"""Choose nearby directions using only the WISE index and stellar astrometry."""
from index import ROOT,SCR,BASE,get_index
import numpy as np,pandas as pd,sys
from astropy.coordinates import SkyCoord
from astropy import units as u
sys.path.insert(0,str(ROOT.parent/'infrared'))
from fetch import viz,number
def generate():
    x=get_index()
    d=x[(x['BAND']==2)&(x['DT']<=9)&(x['COVMED']>=4)]
    one=np.unique(d['COADD_ID'],return_index=True)[1]
    unique=d[one]
    centers=SkyCoord(unique['RA'],unique['DEC'],unit='deg')
    stars=viz('census')
    cols='RAPdeg DEPdeg Plx pmRA pmDE NoteEpoch e_Plx e_pmRA e_pmDE'
    stars=number(stars,cols).dropna(subset=cols.split()).sort_values('Plx',ascending=False).copy()
    stars['mu']=np.hypot(stars.pmRA,stars.pmDE)/1000.
    stars=stars[(stars.Plx>=100)&(stars.mu>=1.)&(stars.e_Plx<stars.Plx/20)&(stars.e_pmRA<20)&(stars.e_pmDE<20)]
    chosen=[];used=[];files=[]
    for r in stars.itertuples():
        center=SkyCoord((r.RAPdeg+180.)%360.,-r.DEPdeg,unit='deg')
        beta=center.barycentricmeanecliptic.lat.deg
        if abs(beta)>55:continue
        if any(center.separation(c).deg<.6 for c in used):continue
        # The same tile covers both axes and every translated trial with a guard band.
        drift=(abs(r.NoteEpoch-2015)+6+2*3261.564/r.Plx)*r.mu
        rmax=drift+376+240+20
        ct=centers.separation(center).deg<1.1
        east,north=centers[ct].spherical_offsets_to(center)
        edge=2808-np.maximum(abs(east.arcsec),abs(north.arcsec))
        if not len(edge) or max(edge)<rmax:continue
        tile=unique[ct]['COADD_ID'][edge.argmax()]
        obs=d[d['COADD_ID']==tile]
        if len(obs)<12 or min((obs['FORWARD']==v).sum() for v in [0,1])<6:continue
        order=np.argsort(obs['MJDMEAN'])
        i=len(chosen)
        chosen.append(dict(field=i,name=r.Name.lstrip('-'),system=r.Syst,ra0=r.RAPdeg,dec0=r.DEPdeg,epoch=r.NoteEpoch,
                      pmra=r.pmRA,pmdec=r.pmDE,plx=r.Plx,mu=r.mu,center_ra=center.ra.deg,center_dec=center.dec.deg,
                      beta=beta,tile=tile,clearance=min(edge.max()-rmax,2808),radius=rmax,n=len(obs)))
        used.append(center)
        for k,w in enumerate(obs[order]):
            files.append(dict(field=i,order=k,tile=tile,epoch=w['EPOCH'],ra=w['RA'],dec=w['DEC'],mjd=w['MJDMEAN'],span=w['DT'],
                  forward=w['FORWARD'],n=w['N_DET'],path=w['CATALOG_FILENAME'].lstrip('./')))
        if len(chosen)==36:break
    pd.DataFrame(chosen).to_csv(ROOT/'targets.csv',index=False)
    pd.DataFrame(files).to_csv(ROOT/'epochs.csv',index=False)
    print(len(chosen),'targets,',len(files),'catalogs',sum(f['n'] for f in files),'entries')
    print(', '.join(v['name'] for v in chosen))
if __name__=='__main__':generate()
