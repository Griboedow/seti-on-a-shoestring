"""Which of the twenty original comparison stars have archived spectroscopy?"""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as u
from mearth import table, spectrum, indices, manifest
from sampling import ROOT, ID, d3_metadata


def run():
    v = pd.read_csv(ROOT.parent/'colour'/'targets.csv',dtype={'id':str})
    edge = pd.read_csv(ROOT.parent/'colour'/'edge.csv',dtype={'id':str})
    edge = edge[(edge.width==.045)&edge.epoch.isin(['dr1','control'])].set_index('id')
    assert len(v)==21 and len(edge)==21
    j2000 = SkyCoord(v.RA_ICRS-16.*v.pmRA/3.6e6/np.cos(np.deg2rad(v.DE_ICRS)),
                     v.DE_ICRS-16.*v.pmDE/3.6e6,unit=u.deg)
    out = v[['id','Ksmag','bp_rp','mk']].copy()
    out['d6'] = v.id.map(edge.contrast)
    for label,source in [('newton','J/AJ/147/20/table6'),('terrien','J/ApJS/220/16/table4')]:
        p = table(source,label+'.tsv')
        newton = label=='newton'
        pos = SkyCoord(p.RAJ2000.to_numpy(),p.DEJ2000.to_numpy(),unit=(u.hourangle if newton else u.deg,u.deg))
        idx,sep,_ = j2000.match_to_catalog_sky(pos)
        next_sep = j2000.match_to_catalog_sky(pos,nthneighbor=2)[1]
        assert np.min(next_sep.arcsec)>2
        mapped = p.iloc[idx].reset_index(drop=True)
        ok = sep.arcsec<2.
        out[label+'_sep'] = np.where(ok,sep.arcsec,np.nan)
        cols = (['Name','SpT','EWNa','EWCa','H2O-K2','Kmag'] if newton else
                ['2MASS','NSpT','MFeHK','NFeH','NCO161','NCO162','MTeffK','MTeffH','Ksmag'])
        for col in cols:
            out[label+'_'+col] = mapped[col].where(ok)
        k = pd.to_numeric(mapped[cols[-1]].where(ok))
        assert (k[ok]-out.Ksmag[ok]).abs().max()<.05
        if not newton:
            continue
        mapped['file'] = mapped.Name.str.removeprefix('LSPM ')+'_tc.fits'
        mapped['rv'] = pd.to_numeric(mapped.RV,errors='coerce')
        for r in mapped[ok].itertuples():
            spec,meta = spectrum(r)
            metrics = indices(spec,d3_metadata())
            for col in ['head','d3_dr1','d3_qr3','coverage_min']:
                out.loc[r.Index,col] = metrics[col]
    pd.DataFrame(manifest).to_csv(ROOT/'match_sources.csv',index=False)
    out.to_csv(ROOT/'matches.csv',index=False,float_format='%.9g')
    print(out[out['newton_Name'].notna()][['id','newton_Name','newton_SpT','d6','head','d3_dr1','d3_qr3']].round(5).to_string(index=False))
    print(out[out.id!=ID][['terrien_NSpT','terrien_MTeffK','terrien_MTeffH']].apply(pd.to_numeric).describe())


if __name__=='__main__':
    run()
