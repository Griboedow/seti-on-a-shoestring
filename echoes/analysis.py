"""Learn an echo lag per field, then test only that lag on later sectors."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from extract import PROJ,XX,HALF,RAD,KIND,CACHE
LAGS=np.arange(10,61)
WIDTH=17
SEED=87249
N_RANDOM=19999
N_FIELDS=25

def profiles(y):
    # Unit-norm, locally detrended primary for each flare. The same template is
    # used in all diagnostic channels and at all possible response times.
    raw=y[:,0,RAD+XX]
    x=raw@PROJ
    amp=np.linalg.norm(x,axis=1)
    return x/amp[:,None],amp

def response(y,channel=0,sign=1,template=None):
    if template is None:template=profiles(y)[0]
    clips=y[:,channel,RAD+sign*LAGS[:,None]+XX[None,:]]
    return np.einsum("ni,nli->nl",template,clips)

def matrix(z,amp,groups):
    weight=np.clip(np.sqrt(amp/8.),1.,2.5)
    centered=np.clip(z,-4.,4.).reshape(len(z),-1,WIDTH)
    centered-=centered.mean(axis=2,keepdims=True)
    centered*=weight[:,None,None]
    group_id=np.unique(groups,return_inverse=True)[1]
    stacked=np.zeros((group_id.max()+1,3,WIDTH))
    np.add.at(stacked,group_id,centered)
    scale=np.sqrt(np.sum(np.mean(stacked**2,axis=2),axis=0))
    return stacked/np.maximum(scale,1.e-10)[None,:,None]

def score(mat):
    return mat.sum(axis=0).ravel()

def random_fixed(mat,idx,rng,n=N_RANDOM):
    block=mat[:,idx//WIDTH]
    draw=rng.integers(WIDTH,size=(n,len(block)))
    return block[np.arange(len(block)),draw].sum(axis=1)

def random_best(mat,rng,n=N_RANDOM):
    best=[]
    for b in range(3):
        data=mat[:,b,:]
        shifts=rng.integers(WIDTH,size=(n,len(data)))
        sims=np.zeros((n,WIDTH))
        for i,row in enumerate(data):
            sims+=row[(shifts[:,i,None]+np.arange(WIDTH))%WIDTH]
        best.append(sims.max(axis=1))
    return np.max(best,axis=0)

def ptail(random,obs):
    return (1+int(np.sum(random>=obs-1.e-12)))/(len(random)+1.)

def grouped(event):
    return event.sector.to_numpy()*100000+np.floor(event.btjd).to_numpy().astype(int)

def ids(e,name,half):
    return np.flatnonzero((e.name.to_numpy()==name)&(e.half.to_numpy()==half))

def eligibility(e):
    allowed=[]
    for name in sorted(e.name.unique()):
        key=[ids(e,name,h) for h in ["early","late"]]
        if all(len(i)>=8 and len(np.unique(grouped(e.iloc[i])))>=5 for i in key):allowed.append(name)
    return allowed

def evaluate(events,y,names):
    train=[];stacks=[];diagnostics=[];validation=[];individual=[]
    rng=np.random.default_rng(SEED)
    for name in names:
        ii=ids(events,name,"early")
        group=grouped(events.iloc[ii]);amp=profiles(y[ii])[1]
        z=response(y[ii])
        mat=matrix(z,amp,group)
        curve=score(mat)
        pick=int(np.argmax(curve))
        train.append(dict(name=name,n_early=len(ii),days_early=len(mat),lag_cadences=int(LAGS[pick]),lag_min=int(2*LAGS[pick]),
                          early_score=curve[pick],p_early_search=ptail(random_best(mat,rng),curve[pick])))
    # Freeze all selected lags before evaluating late responses.
    pd.DataFrame(train).to_csv("selection.csv",index=False,float_format="%.8g")
    for rec in train:
        name=rec["name"];pick=int(rec["lag_cadences"]-LAGS[0])
        for h in ["early","late"]:
            ii=ids(events,name,h)
            sub=y[ii]
            frame=events.iloc[ii]
            group=grouped(frame);template,amp=profiles(sub)
            series={}
            for label,channel,sign in [("post",0,1),("pre",0,-1),("sap",1,1),("background",2,1),("centroid_x",3,1),("centroid_y",4,1)]:
                raw=response(sub,channel,sign,template)
                mat=matrix(raw,amp,group)
                series[label]=score(mat)
                if label=="post":
                    signal=mat;z=raw
            best=series["post"][pick]
            for j,lag in enumerate(LAGS):
                stacks.append(dict(name=name,half=h,lag_min=2*lag,chosen=(j==pick),**{k:v[j] for k,v in series.items()}))
            for no,ident in enumerate(ii):
                individual.append(dict(event=ident,name=name,half=h,sector=frame.sector.iloc[no],btjd=frame.btjd.iloc[no],
                       lag_min=2*LAGS[pick],z_post=z[no,pick],sharp_noise=amp[no],relative_copy=z[no,pick]/amp[no]))
            # Influence of any one accepted event on the score, with lag unchanged.
            leave=[]
            for i in range(len(ii)):
                mask=np.arange(len(ii))!=i
                leave.append(score(matrix(z[mask],amp[mask],group[mask]))[pick])
            diagnostics.append(dict(name=name,half=h,lag_min=2*LAGS[pick],score=best,
                   pre=series["pre"][pick],sap=series["sap"][pick],bg=series["background"][pick],
                   cx=series["centroid_x"][pick],cy=series["centroid_y"][pick],positive=int((z[:,pick]>0).sum()),
                   count=len(z),median_copy=np.median(z[:,pick]/amp),min_delete_one=min(leave),max_delete_one=max(leave)))
            if h=="late":
                p=ptail(random_fixed(signal,pick,rng),best)
                validation.append(dict(**rec,n_late=len(ii),days_late=len(signal),late_score=best,p_late=p,
                    p_bonferroni_25=min(1.,N_FIELDS*p),positive=int((z[:,pick]>0).sum()),median_copy=np.median(z[:,pick]/amp)))
    for label,records in [("stacks",stacks),("diagnostics",diagnostics),("validation",validation),("individual",individual)]:
        pd.DataFrame(records).to_csv(label+".csv",index=False,float_format="%.10g")
    return pd.DataFrame(validation).sort_values("p_late")

def data():
    events=pd.read_csv("events.csv")
    y=np.load(CACHE/"snippets.npz")["y"]
    assert np.isfinite(y).all() and len(events)==len(y)
    return events,y,eligibility(events)
def main():
    e,y,names=data()
    v=evaluate(e,y,names)
    print(v.round(5).to_string(index=False))
    count=e[e.name.isin(names)].groupby("half").size().to_dict()
    meta=dict(events=len(e),fields_with_events=int(e.name.nunique()),fields_tested=len(names),tested=count,random_draws=N_RANDOM,seed=SEED,
              best_name=v.name.iloc[0],best_validation_p=float(v.p_late.iloc[0]),best_corrected_p=float(v.p_bonferroni_25.iloc[0]))
    Path("summary.json").write_text(json.dumps(meta,indent=2))
    print(meta)
if __name__=="__main__":main()
