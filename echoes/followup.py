"""Run four locked hypotheses on distinct TESS sectors above 76."""
import numpy as np,pandas as pd
from followup_data import FOLLOW
from get_data import load,CACHE
from extract import extract
import analysis as a

def prepare():
    extra=pd.read_csv("additional_products.csv").dropna(subset=["url"])
    rows=[];arr=[];summary=[]
    for prod in extra.itertuples():
        e,y,stat=extract(prod,load(prod))
        rows.extend(e);arr.extend(y);summary.append(stat)
    table=pd.DataFrame(rows)
    table.to_csv("additional_events.csv",index=False,float_format="%.12g")
    pd.DataFrame(summary).to_csv("additional_coverage.csv",index=False)
    np.savez_compressed(CACHE/"additional_snippets.npz",y=np.array(arr))
    return table,np.array(arr)

def run():
    events,y=prepare()
    generator=np.random.default_rng(a.SEED+4)
    output=[];detail=[]
    for name,lags in FOLLOW.items():
        subset=events.name==name
        v=y[subset]
        if not len(v):continue
        group=a.grouped(events.loc[subset])
        template,amp=a.profiles(v)
        for minutes in lags:
            sign=int(np.sign(minutes));pick=int(abs(minutes)//2-a.LAGS[0])
            rec=dict(name=name,lag_min=minutes,n=len(v),days=len(np.unique(group)),
                     sectors=",".join(str(x) for x in events.loc[subset].sector.unique()))
            for i,key in enumerate(["post_or_pre","sap","bg","cx","cy"]):
                z=a.response(v,i,sign,template)
                m=a.matrix(z,amp,group)
                obs=a.score(m)[pick]
                rec[key]=obs
                if i==0:
                    p=a.ptail(a.random_fixed(m,pick,generator),obs)
                    rec.update(p=p,p_bonferroni_4=min(4*p,1.),enough=(len(v)>=8 and len(m)>=5),
                               positive=int((z[:,pick]>0).sum()),median_copy=np.median(z[:,pick]/amp))
                    for evt,resp,sharp in zip(events.loc[subset].itertuples(),z[:,pick],amp):
                        detail.append(dict(name=name,sector=evt.sector,btjd=evt.btjd,lag_min=minutes,
                                           response=resp,sharp=sharp,relative_copy=resp/sharp))
            output.append(rec)
    df=pd.DataFrame(output)
    print(df.round(6).to_string(index=False))
    df.to_csv("additional_check.csv",index=False,float_format="%.10g")
    pd.DataFrame(detail).to_csv("additional_detail.csv",index=False,float_format="%.12g")
if __name__=="__main__":run()
