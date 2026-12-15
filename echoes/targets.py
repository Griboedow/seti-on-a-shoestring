"""Pair Galletta's nearby active-star sample with TIC v8.2 and TESS SPOC products."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import xml.etree.ElementTree as ET
import hashlib, gzip, io
from astropy.coordinates import SkyCoord
from astropy import units as u
import numpy as np, pandas as pd
from sources import get_cds,parse,sample,session

ROOT="https://stpubdata.s3.amazonaws.com/"
CACHE=Path("cache")
CACHE.mkdir(exist_ok=True)
LIMIT=6
def match(item):
    name,row=item
    c=SkyCoord(row.RAJ2000,row.DEJ2000,unit=(u.hourangle,u.deg))
    path=CACHE/f"tic_{c.ra.deg:.6f}.tsv.gz"
    if not path.exists():
        r=get_cds('IV/39/tic82',{'-c':f"{c.ra.deg} {c.dec.deg:+.8f}",'-c.rs':40,'-out':'TIC,RAJ2000,DEJ2000,Dist,pmRA,pmDE,Teff,Tmag','-out.add':'_r','-sort':'_r'})
        path.write_bytes(gzip.compress(r.content))
    text=gzip.open(path,"rt").read()
    tic=parse(text)
    ident=tic.iloc[0]
    other=tic.loc[(tic._r<1)&(tic.TIC!=ident.TIC)&(np.hypot(tic.pmRA-ident.pmRA,tic.pmDE-ident.pmDE)<50)]
    alt=int(other.iloc[0].TIC) if not other.empty else 0
    return dict(Name=name,TIC=int(ident.TIC),alternate=alt,sep_arcsec=ident._r,dist_pc=ident.Dist,tmag=ident.Tmag,teff=ident.Teff,ra=c.ra.deg,dec=c.dec.deg,
        early=int(row.early),n_early=int(row.n_early),n_late=int(row.n_late),query=next(x for x in text.splitlines() if x.startswith("#INFO\trequest=")).split("=" ,1)[1].strip())
def selected():
    names,events=sample()
    eligible=names.loc[names.early>=50]
    with ThreadPoolExecutor(2) as pool:
        rows=list(pool.map(match,eligible.iterrows()))
    tab=pd.DataFrame(rows)
    positions=SkyCoord(tab.ra.to_numpy(),tab.dec.to_numpy(),unit='deg')
    sep=positions[:,None].separation(positions[None,:]).arcsec
    tab["neighbor_60as"]=(sep<60.).sum(axis=1)-1
    tab["keep"]=np.tril(sep<60.,-1).sum(axis=1)==0
    tab.to_csv('targets.csv',index=False)
    print(tab.drop(columns="query").to_string(index=False),flush=True)
    selected=[]
    for rec in tab.loc[tab.keep].itertuples():
        ss=events.loc[events.Name==rec.Name,"sector"].sort_values().unique()
        for phase,block in [("early",ss[ss<=26]),("late",ss[ss>=27])]:
            ids=np.rint(np.linspace(0,len(block)-1,min(len(block),LIMIT))).astype(int)
            for i in ids:
                selected.append(dict(Name=rec.Name,TIC=rec.TIC,alternate=rec.alternate,sector=int(block[i]),half=phase))
    return selected
def locate(item):
    tic=item["TIC"];i=item["sector"];t=f"{tic:016d}"
    p="/".join(t[z:z+4] for z in range(0,16,4))
    prefix=f"tess/public/tid/s{i:04d}/{p}/"
    path=CACHE/f"keys_{tic}_{i}.xml"
    if not path.exists():
        r=session().get(ROOT,params={"list-type":2,"prefix":prefix},timeout=40)
        r.raise_for_status();path.write_bytes(r.content)
    xml=ET.fromstring(path.read_bytes())
    all_files=[ROOT+x.text for x in xml.findall(".//{*}Key")]
    slow=[s for s in all_files if s.endswith("-s_lc.fits")]
    fast=[s for s in all_files if s.endswith("fast-lc.fits")]
    item["url"]=sorted(slow)[-1] if slow else ""
    item["fast_url"]=sorted(fast)[-1] if fast else ""
    if not slow and item.get("alternate",0):
        alias=locate({**item,"TIC":item["alternate"],"alternate":0})
        if alias["url"]:
            item.update(url=alias["url"],fast_url=alias["fast_url"],archive_tic=alias["TIC"])
    if "archive_tic" not in item:item["archive_tic"]=tic
    return item
if __name__=="__main__":
    selected_rows=selected()
    print(len(selected_rows),"planned sectors",flush=True)
    with ThreadPoolExecutor(4) as pool:
        matched=pd.DataFrame(list(pool.map(locate,selected_rows)))
    matched.to_csv("products.csv",index=False)
    print("Missing",matched[matched.url==""].groupby("Name").size(),"Fast",(matched.fast_url!="").sum())
