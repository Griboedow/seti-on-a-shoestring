"""Refit the same statistics under two supplementary whole-measurement vetoes."""
from compare import ROOT,PRE,FRAMES,pd,np,selected,prediction,TARGET,tables
from model import measure

flags=pd.read_csv(ROOT/"flags.csv")


def veto(data,band,bits):
    bad=flags[(flags.band==band)&(flags[list(bits)].sum(axis=1)>0)]
    index=["index","designation"]
    return data.merge(bad[index],on=index,how="left",indicator=True).query(
        "_merge=='left_only'").drop(columns="_merge")


def retry():
    d2=pd.read_csv(PRE/"apertures.csv.gz").merge(
        pd.read_csv(PRE/"filled.csv.gz"),on=["designation","index"],validate="one_to_one")
    _,d3=tables()
    fits,inj,transfer=[],[],[]
    for name,bits in [("28",["bit28"]),("27+28",["bit27","bit28"])]:
        for run in ["three","four"]:
            a=d2[d2["index"].isin(FRAMES[FRAMES.run==run].index)]
            z=selected(veto(a,2,bits),3.5,"filled")
            z=z.merge(FRAMES,left_on="index",right_index=True)
            measure(z,run,dict(run=run,mode=name,radius=3.5),fits,inj)
        w=z[z.role=="target"][["index","scan_id","phase","surface"]]
        b=selected(veto(d3,3,bits),3.5,"filled")
        for star,g in b.groupby("designation"):
            p=g[["index","unit","surface"]].merge(w,on="index",suffixes=("3","2"))
            p["level"]=g.surface.median()
            if p.scan_id.nunique()<7:continue
            for added in ([False] if star==TARGET else [False,True]):
                transfer.append(dict(veto=name,star=star,injected=added,**prediction(p,added)))
    fits=pd.DataFrame(fits).query("method=='surface'")
    transfer=pd.DataFrame(transfer)
    print(fits.query("role=='target'").round(5).to_string(index=False))
    print(transfer[transfer.veto=="28"].round(5).to_string(index=False))
    for label,d in [("w2_veto",fits),("w2_inject",pd.DataFrame(inj)),("joint_veto",transfer)]:
        d.to_csv(ROOT/f"{label}.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    retry()
