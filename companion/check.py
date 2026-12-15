"""Verify the analysis and record useful astrometry and archive provenance."""
import hashlib
import io
import json
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
from fetch import DATA,ROOT,A,B,visits
from spatial import load,qstar

def run():
    catalog=DATA/'I_355_gaiadr3.tsv'
    lines=[s for s in catalog.read_text(encoding='utf-8').splitlines() if s and not s.startswith('#')]
    t=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t',skipinitialspace=True)
    m=t.set_index('Source').loc[[A,B],['RA_ICRS','DE_ICRS','Plx','e_Plx','pmRA','pmDE',
                                    'RV','e_RV','RUWE','NSS','Teff','logg','[Fe/H]']]
    m.to_csv(ROOT/'astrometry.csv')
    robust=pd.read_csv(ROOT/'robust.csv').iloc[0]
    null=pd.read_csv(ROOT/'sky_stress.csv')
    raw=pd.read_csv(ROOT/'blank_sky.csv')
    large=raw[raw.star>=robust.star-qstar].copy()
    d=load(next(visits().itertuples()),3)
    z=Table.read(DATA/'nearby.tbl',format='ascii.ipac').to_pandas()
    c=SkyCoord(z.ra,z.dec,unit='deg')
    for r in large.itertuples():
        pos=d['wcs'].all_pix2world([d['v']+[r.dx,r.dy]],0)[0]
        large.loc[r.Index,'nearest_allwise_arcsec']=SkyCoord(*pos,unit='deg').separation(c).arcsec.min()
    large=large.merge(null,on=['dx','dy'])
    large.to_csv(ROOT/'outlying_controls.csv',index=False,float_format='%.7g')
    assert len(visits())==10 and len(null)==76
    assert len(large)==3 and large.extreme_frame.min()>.25
    assert (null.robust_excess.iloc[1:]<null.robust_excess.iloc[0]).all()
    assert abs(robust.delta_mag-.2892)<.0002
    assert len(pd.read_csv(ROOT/'thermal.csv'))==42
    assert (ROOT/'location.png').stat().st_size>50000
    original=json.loads((ROOT/'inputs.json').read_text())
    changed=[name for name,sha in original.items()
             if hashlib.sha256((DATA/name).read_bytes()).hexdigest()!=sha]
    print('Checks passed. Input files whose bytes differ from the original capture',changed)

if __name__=='__main__':
    run()
