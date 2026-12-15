"""Check TESS-SPOC full-frame product names without reading any photometry."""
from schedule import ROOT,SCR,TIC,md,pd,time
import xml.etree.ElementTree as ET
HOST='https://stpubdata.s3.amazonaws.com/'

def available():
    s=md.session()
    tic=f'{TIC:016d}'
    folder='/'.join(tic[k:k+4] for k in range(0,16,4))
    used=set(pd.read_csv(ROOT.parent/'facets/seasons.csv').query('tic==@TIC').sector)
    rows=[]
    for i in range(1,113):
        p=f'mast/hlsp/tess-spoc/s{i:04d}/target/{folder}/'
        f=md.cached(f'spoc_{i}.xml',HOST,{'list-type':2,'prefix':p},s=s)
        root=ET.fromstring(f.read_bytes())
        assert root.find('{*}IsTruncated').text=='false'
        for it in root.findall('.//{*}Contents'):
            key=it.find('{*}Key').text
            if key.endswith('_lc.fits'):
                rows.append(dict(sector=i,new=i not in used,bytes=int(it.find('{*}Size').text),url=HOST+key))
                print(i,i not in used,flush=True)
        time.sleep(.15)
    pd.DataFrame(rows,columns=['sector','new','bytes','url']).to_csv(ROOT/'footprint.csv',index=False)
if __name__=='__main__':available()
