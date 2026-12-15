"""Does a flare predict its own putative response better than another flare?"""
import numpy as np,pandas as pd
from followup_data import FOLLOW
from extract import RAD,XX
import analysis as a

def response_matrix(y,minutes):
    pick=int(abs(minutes)//2-a.LAGS[0])
    band=np.arange((pick//a.WIDTH)*a.WIDTH,(pick//a.WIDTH+1)*a.WIDTH)
    tpl,amp=a.profiles(y)
    win=y[:,0,RAD+np.sign(minutes)*a.LAGS[band,None]+XX[None,:]]
    z=np.einsum("ni,mli->mnl",tpl,win)
    clipped=z.clip(-4.,4.)
    contrast=clipped[:,:,pick%a.WIDTH]-clipped.mean(axis=2)
    return contrast*np.clip(np.sqrt(amp[:,None]/8.),1.,2.5),z[:,:,pick%a.WIDTH],amp

def main():
    e,y,_=a.data()
    extra=pd.read_csv("additional_events.csv")
    yy=np.load(a.CACHE/"additional_snippets.npz")["y"]
    rng=np.random.default_rng(a.SEED+243)
    out=[]
    for name,lags in FOLLOW.items():
        for minutes in lags:
            for h in ["early","late","new"]:
                table,arr=(extra,yy) if h=="new" else (e,y)
                ix=a.ids(table,name,h)
                v=arr[ix]
                mat,z,amp=response_matrix(v,minutes)
                ids=np.arange(len(v))
                score=mat.trace()/len(v)
                random_order=np.argsort(rng.random((a.N_RANDOM,len(v))),axis=1)
                null=mat[ids,random_order].mean(axis=1)
                response=z.diagonal()
                out.append(dict(name=name,half=h,lag_min=minutes,n=len(v),matched=score,
                    shuffled_mean=null.mean(),p_shape=a.ptail(null,score),n_above_3=int((response>3).sum()),
                    max_z=response.max(),median_primary_norm=np.median(amp)))
    result=pd.DataFrame(out)
    print(result.round(5).to_string(index=False))
    result.to_csv("specificity.csv",index=False,float_format="%.8g")
if __name__=="__main__":main()
