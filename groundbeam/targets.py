"""Intersect Seli catalogue events with full ZTF detector polygons and timestamps."""
from pointings import ROOT,SCR,geo,stars,flares,save,np,pd,hashlib,time,COLS
from astropy.coordinates import SkyCoord
from astropy.time import Time
import requests

def sources():
    f=flares()
    ids=f.TIC.unique()
    rows=[]
    log=[]
    for sector in sorted(f.sector.unique()):
        key=f'sector_{sector:03d}.csv'
        url=f'https://tess.mit.edu/public/target_lists/2m/all_targets_S{sector:03d}_v1.csv'
        p=ROOT.parent/'sync/cache'/key
        if not p.exists():
            p=geo.archive(key,url)
        t=pd.read_csv(p,comment='#').rename(columns={'TICID':'TIC'})
        t=t[t.TIC.isin(ids)].drop_duplicates('TIC',keep=False)
        log.append(dict(sector=sector,url=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        rows.append(t.assign(sector=sector))
    save(pd.DataFrame(log),'schedules.csv')
    x=f.merge(pd.concat(rows),on=['TIC','sector'],validate='many_to_one')
    x=x.merge(stars()[['TIC','Teff','bp_rp']],on='TIC',validate='many_to_one',how='left')
    print(len(f),len(x),x.TIC.nunique(),flush=True)
    return x.sort_values('peak_time').reset_index(drop=True)

def nearby(q,z,fields):
    z=z[(z.exptime==30.)&z.filtercode.isin(['zg','zr'])&z.field.isin(fields.index)].copy()
    z=z.sort_values('obsjd').reset_index(drop=True)
    # Pad the barycentric correction and UTC by over ten minutes either way.
    t=q.peak_time.to_numpy()+2457000.
    times=z.obsjd.to_numpy()
    lo=np.searchsorted(times,t-26./1440.)
    hi=np.searchsorted(times,t+71./1440.)
    count=hi-lo
    i=np.repeat(np.arange(len(q)),count)
    j=lo[i]+np.arange(len(i))-np.repeat(np.cumsum(count)-count,count)
    v=geo.xyz(q.RA,q.Dec)
    f=fields.loc[z.field]
    u=geo.xyz(f.RA,f.Dec)
    good=np.sum(v[i]*u[j],axis=1)>np.cos(np.deg2rad(6.))
    return pd.concat([q.iloc[i[good]].reset_index(drop=True),z.iloc[j[good]].reset_index(drop=True)],axis=1)

def run():
    x=sources()
    fields=pd.read_csv(geo.archive('fields.txt',geo.FIELDS)).set_index('ID')
    blocks=[]
    meta=pd.read_csv(ROOT/'tiles.csv')
    for tile in meta.itertuples():
        p=SCR/tile.file
        assert hashlib.sha256(p.read_bytes()).hexdigest()==tile.sha256
        z=geo.irsa(tile.file,COLS,'')
        assert len(z)==tile.rows
        blocks.append(nearby(x,z,fields))
    b=pd.concat(blocks,ignore_index=True)
    print('preliminary',len(b),flush=True)
    mid=Time(b.obsjd.to_numpy()+15/86400.,format='jd',scale='utc',location=geo.PALOMAR)
    pos=SkyCoord(b.RA.to_numpy(),b.Dec.to_numpy(),unit='deg')
    stamp=mid.tdb+mid.light_travel_time(pos)
    b['btjd']=stamp.jd1-2457000.+stamp.jd2
    b['dt']=(b.btjd-b.peak_time)*1440.
    b=b[b.dt.between(-15.,60.)].copy()
    b['score']=b.amplitude/(1+abs(b.dt)/b.timescale.clip(lower=2.))
    b=b.sort_values(['score','TIC','expid','peak_time'],ascending=[False,True,True,True])
    b=b.drop_duplicates(['TIC','expid']).reset_index(drop=True)
    print('timed',len(b),flush=True)
    # Work in rank order. Once 256 good exposures are confirmed no lower
    # position can enter, so there is no need to download the whole survey.
    pieces=[]
    for start in range(0,len(b),120):
        part=b.iloc[start:start+120].reset_index(drop=True).copy()
        ids=','.join(str(k) for k in sorted(part.expid.unique()))
        geo.CACHE=SCR/hashlib.sha256(ids.encode()).hexdigest()[:16]
        for k in range(4):
            try:
                geo.margins(part)
                break
            except (requests.RequestException,RuntimeError) as err:
                print(k,type(err).__name__,flush=True)
                if k==3: raise
                time.sleep(20*(k+1))
        pieces.append(part)
        found=sum((v.edge_arcsec>20).sum() for v in pieces)
        print('polygons',start+len(part),found,flush=True)
        if found>=256:
            break
    d=pd.concat(pieces,ignore_index=True)
    save(d,'polygons.csv')
    b=d[d.edge_arcsec>20].head(256).reset_index(drop=True)
    b.insert(0,'node',np.arange(len(b)))
    print('on silicon',len(b),'stars',b.TIC.nunique(),flush=True)
    save(b,'geometry.tmp')
    (ROOT/'geometry.tmp').replace(ROOT/'geometry.csv')
    print(b.head(5)[['TIC','sector','Tmag','amplitude','dt','filtercode']].to_string(index=False))

if __name__=='__main__': run()
