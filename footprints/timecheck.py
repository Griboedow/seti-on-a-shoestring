"""Check the spacecraft light-time convention with archived early timing columns."""
from orbit import ROOT,SCR,orbit,C,np,pd,requests,hashlib,time
from astropy.io import fits

def sky(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)],axis=-1)

def dot(x,y):
    return np.einsum('...i,...i->...',x,y)

def observer(o,bjd,n):
    t=bjd
    for _ in range(3):t=bjd-dot(o(t),n)/C
    return t

def check():
    o=orbit()
    m=pd.read_csv(ROOT.parent/'facets'/'early_files.csv')
    m=m[(m.status=='ok')&(m.sector<70)].sort_values(['sector','TICID']).drop_duplicates('sector')
    tab=[]
    for r in m.iloc[np.rint(np.linspace(0,len(m)-1,6)).astype(int)].itertuples():
        p=SCR/('clock_'+str(r.sector)+'.fits')
        if not p.exists():
            time.sleep(2.)
            res=requests.get(r.url,timeout=(20,95))
            res.raise_for_status()
            assert hashlib.sha256(res.content).hexdigest()==r.sha256
            p.write_bytes(res.content)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==r.sha256
        with fits.open(p) as f:
            d=f[1].data
            bjd=d['TIME'].astype(float)
            corr=d['TIMECORR'].astype(float)
            n=sky(f[0].header['RA_OBJ'],f[0].header['DEC_OBJ'])
        good=np.isfinite(bjd)&np.isfinite(corr)
        t=observer(o,bjd[good],n)
        err=86400.*(bjd[good]-t-corr[good])
        tab.append(dict(tic=r.TICID,sector=r.sector,samples=len(t),
                        median_seconds=np.median(err),worst_seconds=max(abs(err)),sha256=r.sha256))
    q=pd.DataFrame(tab)
    q.to_csv(ROOT/'timecheck.csv',index=False,float_format='%.10g',lineterminator='\n')
    print(q.iloc[:,:5].to_string(index=False))
    assert q.worst_seconds.max()<2.
if __name__=='__main__':check()
