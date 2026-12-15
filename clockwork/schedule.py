"""Use target lists only to check availability of a new observing season."""
from pathlib import Path
import sys,pandas as pd,re,hashlib,time
from urllib.parse import urljoin
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'sync'))
import metadata as md
md.CACHE=SCR
TIC=364186197
SECOND=300812741

def calendar():
    s=md.session()
    h=md.cached('tess.txt',md.TESS,s=s).read_text(encoding='utf-8')
    links=re.findall(r'2m/all_targets_S\d+_v\d+\.csv',h)
    urls={int(re.search('S([0-9]+)',l)[1]):urljoin(md.TESS,l) for l in links}
    subsets=[];files=[]
    for i in sorted(t for t in urls if 97<=t<=112):
        p=md.cached(f'sector_{i:03}.csv',urls[i],s=s)
        x=pd.read_csv(p,comment='#')
        y=x[x.TICID.isin([TIC,SECOND])].copy().assign(sector=i)
        subsets.append(y)
        files.append(dict(sector=i,url=urls[i],sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                     count=len(x),selected=len(y)))
        time.sleep(.25)
    result=pd.concat(subsets,ignore_index=True).drop_duplicates(['TICID','sector'])
    result.to_csv(ROOT/'schedule.csv',index=False)
    pd.DataFrame(files).to_csv(ROOT/'lists.csv',index=False)
    print(result.to_string(index=False))
if __name__=='__main__':calendar()
