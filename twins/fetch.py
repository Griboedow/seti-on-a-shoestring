"""GCNS VizieR downloads and parsing. Keep Gaia source IDs as integers."""
from pathlib import Path
import gzip
import io
import requests
import pandas as pd

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
BASE='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
COLS=('GaiaEDR3,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE,Gmag,RFG,'
      'BPmag,RFBP,RPmag,RFRP,E(BP/RP),RUWE,IPDfmp,RV,e_RV,f_RV,GCNSprob,WDprob,'
      '2MASS,Jmag,e_Jmag,Hmag,e_Hmag,Ksmag,e_Ksmag,WISE,W1mag,e_W1mag,W2mag,'
      'e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag')

def load(name):
    p=DATA/(name+'.tsv.gz')
    if not p.exists():
        src='table1c' if name=='stars' else 'table3'
        params={'-source':'J/A+A/649/A6/'+src,'-out.max':'unlimited'}
        if name=='stars':
            params['-out']=COLS
        else:
            params['-out.all']=''
        r=requests.get(BASE,params=params,timeout=300)
        r.raise_for_status()
        if b'#INFO\tError=' in r.content:
            raise RuntimeError(r.text[:1000])
        p.write_bytes(gzip.compress(r.content,compresslevel=5,mtime=0))
    with gzip.open(p,'rt',encoding='utf-8') as f:
        header=next(line for line in f if line.strip() and not line.startswith('#'))
        next(f)
        next(f)
        df=pd.read_csv(f,names=header.rstrip().split('\t'),sep='\t',skipinitialspace=True,
                       comment='#',low_memory=False)
    if name=='stars':
        assert len(df)==331312 and df.GaiaEDR3.is_unique and df.GaiaEDR3.dtype.kind=='i'
        for col in ['WISE','2MASS']:
            df[col]=df[col].str.strip()
    else:
        assert len(df)==19176 and df.SourceID1.dtype.kind=='i'
    return df

if __name__=='__main__':
    for tag in ['systems','stars']:
        df=load(tag)
        print(tag,df.shape,df.dtypes.to_dict())
