"""Download Gaia DR3 spectral coefficients in small, separate batches."""
from standards import ROOT,SCR,DL,TARGET,pd,np,requests,json,hashlib,time
import sys

def get(selected,binary):
    files=[];side='target' if binary else 'controls'
    s=requests.Session()
    for lo in range(0,len(selected),8):
        ids=list(selected[lo:lo+8])
        assert all((i==TARGET)==binary for i in ids)
        params=dict(RETRIEVAL_TYPE='XP_CONTINUOUS',ID=','.join(map(str,ids)),FORMAT='CSV',
                    DATA_STRUCTURE='DATAMODEL_GAIA',RELEASE='Gaia DR3')
        p=SCR/f'{side}_{lo:03}.csv'
        if not p.exists():
            for n in range(4):
                try:
                    r=s.get(DL,params=params,timeout=(20,240))
                    r.raise_for_status()
                    assert b'bp_coefficients' in r.content[:2200],r.content[:70]
                    d=pd.read_csv(__import__('io').BytesIO(r.content))
                    assert sorted(d.source_id)==sorted(ids)
                    p.write_bytes(r.content)
                    break
                except (requests.RequestException,AssertionError) as e:
                    print(lo,n,type(e).__name__,str(e)[:95],flush=True)
                    if n==3:raise
                    time.sleep((n+1)*8)
            time.sleep(2.)
        assert sorted(pd.read_csv(p).source_id)==sorted(ids)
        files.append(dict(name=p.name,n=len(ids),sources=' '.join(map(str,ids)),size=p.stat().st_size,
              sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        print(time.strftime('%H:%M:%S',time.gmtime()),lo,len(ids),files[-1]['size'],flush=True)
    pd.DataFrame(files).to_csv(ROOT/f'{side}_files.csv',index=False)

if __name__=='__main__':
    data=pd.read_csv(ROOT/'standards.csv')
    binary='--target' in sys.argv
    if binary:assert (ROOT/'power.csv').exists()
    get(data[(data.source==TARGET)==binary].query('has_xp_continuous').source.tolist(),binary)
