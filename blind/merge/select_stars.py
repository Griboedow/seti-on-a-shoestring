"""One match within 1.5 arcseconds, with an explicit confusion count out to four."""
from archive import np,pd,coords,ID,read,save


def catalog(stage):
    d=read("optical.csv.gz")
    t=read(stage+".csv.gz")
    pos=coords(d,2010.35 if stage=="catalog" else 2010.5)
    pos[ID]=d.source_id
    t=t.merge(pos[[ID,"ra_in","dec_in"]],on=ID,validate="m:1")
    dx=((t.ra-t.ra_in+180)%360-180)*np.cos(np.radians(t.dec_in))
    t["offset"]=3600*np.hypot(dx,t.dec-t.dec_in)
    t["sources"]=t.groupby(ID).ra.transform("size")
    t=t[t.offset<=1.5].copy()
    t=t[~t.source_id.duplicated(keep=False)].copy()
    return t.drop(columns=["ra","dec","ra_in","dec_in"])


def select():
    t=catalog("catalog")
    t["stratum"]=np.select([t.var_flg.str[2].isin(["8","9"]),t.var_flg.str[1].isin(["8","9"])],
                            ["W3","W2"],default="field")
    # Require an actual W3 detection for the supplemental ordering. Keep all primary targets.
    t["measured"]=t.ph_qual.str[2].isin(["A","B","C"])&t.w3mpro.notna()
    t["isolated"]=(t.sources==1)&(t.cc_flags.str[2]=="0")&(t.w3sat==0)&(t.nb==1)
    g=t[t.measured|(t.stratum=="W3")].sort_values(["w3mpro",ID])
    rows=[g[g.stratum==k].head(n) for k,n in [("W3",len(g)),("W2",256),("field",384)]]
    x=pd.concat(rows).sort_values(ID)
    save(x,"sample.csv")
    print("Unique matches",len(t),"in sample",len(x))
    print(t.groupby("stratum").measured.agg(["size","sum"]))
    print(x.groupby("stratum").isolated.agg(["size","sum"]))
    print(x.groupby("stratum").w3mpro.agg(["min","max"]))


if __name__=="__main__":
    select()
