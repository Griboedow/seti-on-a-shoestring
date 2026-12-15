"""Use independent optical source models and Tractor remeasurement of WISE."""
import hashlib
import io
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from fetch import DATA,ROOT
from followup import download

# These are the two bricks returned by Legacy Survey's data-for-radec/
# endpoint at the two unflagged W3 excess positions, using layer ls-dr10.
BRICKS={6447718261829058816:'3017m572',6790307049748417792:'3189m285'}
KEEP=('release brickid brickname objid brick_primary type maskbits fitbits ra dec ref_id '
      'ref_cat flux_g flux_r flux_i flux_z flux_w1 flux_w2 flux_w3 flux_w4 flux_ivar_w1 '
      'flux_ivar_w2 flux_ivar_w3 flux_ivar_w4 wise_coadd_id wisemask_w1 wisemask_w2 '
      'fracflux_w3 fracflux_w4 rchisq_w3 rchisq_w4').split()

def extract(brick,stars):
    p=DATA/f'tractor-{brick}-subset.csv'
    if not p.exists():
        url=f'https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/{brick[:3]}/tractor-{brick}.fits'
        raw=download(url)
        print(brick,len(raw),flush=True)
        with fits.open(io.BytesIO(raw)) as hdus:
            data=hdus[1].data
            coords=SkyCoord(data['ra'],data['dec'],unit='deg')
            parts=[]
            for star in stars.itertuples():
                dist=coords.separation(SkyCoord(star.ra,star.dec,unit='deg')).arcsec
                sel=dist<15
                t=Table({k:data[k][sel] for k in KEEP if k in data.names})
                t.convert_bytestring_to_unicode()
                df=t.to_pandas()
                df['id']=star.id
                df['offset']=dist[sel]
                parts.append(df.sort_values('offset'))
            pd.concat(parts).to_csv(p,index=False)
            (DATA/f'tractor-{brick}-source.txt').write_text(url+'\n'+hashlib.sha256(raw).hexdigest()+'\n')
    return pd.read_csv(p)

def run():
    d=pd.read_csv(ROOT/'targets.csv')
    out=pd.concat([extract(brick,d[d.pair==pair]) for pair,brick in BRICKS.items()])
    for band,ab in [(1,2.699),(2,3.339),(3,5.174),(4,6.620)]:
        f=out[f'flux_w{band}']
        out[f'W{band}_vega']=22.5-2.5*np.log10(f.where(f>0))-ab
        out[f'snr{band}']=f*np.sqrt(out[f'flux_ivar_w{band}'])
    out=out.merge(d[['id','W3','excess']],on='id')
    out['delta_W3_tractor']=out.W3+out.excess-out.W3_vega
    out.to_csv(ROOT/'legacy.csv',index=False,float_format='%.10g')
    print(out[['id','ref_id','type','offset','W3','W3_vega','delta_W3_tractor',
               'snr3','W4_vega','snr4']].round(3).to_string(index=False))

if __name__=='__main__':
    run()
