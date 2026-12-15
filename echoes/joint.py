"""Secondary, exploratory search for a common positive lag in both epochs.

The control run rotates entire daily curves separately in the two epochs and
repeats the maximization over all stars and delays, preserving within-day structure.
"""
import numpy as np,pandas as pd
import analysis as a

def random_curves(mat,block,rng,n):
    out=np.zeros((n,a.WIDTH))
    for day in mat[:,block,:]:
        k=rng.integers(a.WIDTH,size=n)
        out+=day[(k[:,None]+np.arange(a.WIDTH))%a.WIDTH]
    return out

def full_search(events,y,names,sign):
    rng=np.random.default_rng(a.SEED+sign+45)
    out=[];maxima=[]
    for name in names:
        mats=[]
        for half in ["early","late"]:
            ix=a.ids(events,name,half)
            u=y[ix]
            mat=a.matrix(a.response(u,sign=sign),a.profiles(u)[1],a.grouped(events.iloc[ix]))
            mats.append(mat)
        early,late=[a.score(m) for m in mats]
        obs=np.minimum(early,late)
        idx=obs.argmax()
        draws=[]
        for b in range(3):
            rand=[random_curves(mat,b,rng,a.N_RANDOM) for mat in mats]
            draws.append(np.minimum(*rand).max(axis=1))
        mx=np.max(draws,axis=0)
        maxima.append(mx)
        out.append(dict(name=name,sign=sign,lag_min=sign*a.LAGS[idx]*2,score_early=early[idx],score_late=late[idx],minimum=obs[idx],p_field=a.ptail(mx,obs[idx])))
    all_maxima=np.max(maxima,axis=0)
    for row in out:row.update(p_all=a.ptail(all_maxima,row["minimum"]))
    return pd.DataFrame(out).sort_values("minimum",ascending=False),all_maxima

if __name__=="__main__":
    e,y,names=a.data()
    tables=[]
    runs={}
    for sign,key in [(1,"post"),(-1,"pre")]:
        table,null=full_search(e,y,names,sign)
        tables.append(table);runs[key]=null
        print(table.round(5).to_string(index=False),np.quantile(null,[.50,.95]))
    pd.concat(tables).to_csv("joint.csv",index=False,float_format="%.9g")
    pd.DataFrame(runs).to_csv("joint_null.csv.gz",index=False,float_format="%.8g",
                              compression={"method":"gzip","mtime":0})
