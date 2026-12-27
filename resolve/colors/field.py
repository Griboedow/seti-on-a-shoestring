"""Static catalog used to select W3 comparison and calibration stars."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
TARGET="J060529.81+604914.2"
Q="""SELECT designation,ra,dec,w2mpro,w3mpro,w3sigmpro,cc_flags,ext_flg
FROM allwise_p3as_psd
WHERE CONTAINS(POINT(ra,dec),CIRCLE(91.374225,60.820623,1.15))=1
AND w3mpro<13"""


def load():
    SCR.mkdir(exist_ok=True)
    file=SCR/"field.csv"
    if not file.exists():
        r=requests.get("https://irsa.ipac.caltech.edu/TAP/sync",
                       params=dict(QUERY=Q,FORMAT="csv",LANG="ADQL",REQUEST="doQuery",MAXREC=100000),
                       timeout=(15,180))
        r.raise_for_status()
        assert r.content.startswith(b"designation"),r.text[:300]
        file.write_bytes(r.content)
    d=pd.read_csv(file,dtype={"cc_flags":str})
    assert len(d)<100000
    return d


if __name__=="__main__":
    d=load()
    print(len(d),d.loc[d.designation==TARGET].to_string(index=False))
    print(d[(d.w3sigmpro>0)&(d.cc_flags.str[2]=="0")&(d.ext_flg==0)].groupby(d.w3mpro.round()).size())


def select():
    d=load().dropna(subset=["w3sigmpro","w3mpro"]).sort_values("designation").reset_index(drop=True)
    a,b=np.deg2rad(d[["ra","dec"]].to_numpy().T)
    xyz=np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
    tree=cKDTree(xyz)
    near=tree.query_ball_tree(tree,np.deg2rad(16/3600))
    mag=d.w3mpro.to_numpy()
    d["contamination"]=[sum(10**(-.4*(mag[j]-mag[i])) for j in js if i!=j)
                        for i,js in enumerate(near)]
    valid=(d.cc_flags.str[2].isin(["0","h"])&(d.ext_flg==0)&(d.contamination<.05)&
           (d.w3sigmpro>0)&(d.designation!=TARGET))
    d["role"]=np.select([d.designation==TARGET,valid&(mag>=5.5)&(mag<8.5),
                        valid&(mag>=8.5)&(mag<10.5)],["target","test","cal"],default="drop")
    d=d[d.role!="drop"]
    assert d.designation.is_unique and (d.role=="target").sum()==1
    return d


if __name__=="__main__":
    z=select()
    print(z.role.value_counts())
    z.to_csv(ROOT/"stars.csv",index=False,float_format="%.11g")
