"""Inject scaled copies into the post-flare windows and repeat lag selection and testing.

The triggers, per-sector noise estimates and primary templates are held fixed.
Injections affect the matched response at neighboring trial delays too.
"""
import numpy as np,pandas as pd
import analysis as a
from extract import RAD,XX

AMPLITUDES=(.001,.003,.01,.03,.10)
def impulse(y,delay):
    # Copy the measured positive core after subtracting the preflare level.
    # Join to zero with a one-bin rise and an exponential after the last sample.
    x=y[:,0,RAD+XX]
    before=np.median(y[:,0,RAD-12:RAD-4],axis=1)
    pulse=np.maximum(x-before[:,None],0.)
    offset=np.arange(2*RAD+1)-RAD-delay
    base=np.floor(offset).astype(int)
    frac=offset-base
    def shape(where):
        out=pulse[:,np.clip(where+4,0,8)].copy()
        out[:,where< -4]=0.
        mask=where>4
        out[:,mask]*=np.exp(-(where[mask]-4)/4.)
        return out
    return (1-frac)*shape(base)+frac*shape(base+1)

def run():
    e,y,names=a.data()
    records=[]
    for name in names:
        parts=[a.ids(e,name,h) for h in ["early","late"]]
        data=[]
        for ii in parts:
            k=y[ii]
            tpl,amp=a.profiles(k)
            groups=a.grouped(e.iloc[ii])
            data.append((k,tpl,amp,groups,a.response(k)))
        # Identical phase draws per field allow controlled amplitude comparisons.
        rng=np.random.default_rng(a.SEED+55)
        nd=len(np.unique(data[1][3]))
        shifts=rng.integers(a.WIDTH,size=(a.N_RANDOM,nd))
        for half in [0.,.5]:
            for lag in a.LAGS[a.LAGS+half<=a.LAGS[-1]]:
                delay=lag+half
                effects=[]
                for k,tpl,amp,groups,base in data:
                    injected=impulse(k,delay)
                    effects.append(np.einsum("ni,nli->nl",tpl,injected[:,RAD+a.LAGS[:,None]+XX]))
                for fraction in AMPLITUDES:
                    mat=[]
                    for (k,tpl,amp,groups,base),extra in zip(data,effects):
                        mat.append(a.matrix(base+fraction*extra,amp,groups))
                    which=int(np.argmax(a.score(mat[0])))
                    correct=bool(abs(a.LAGS[which]-delay)<=.5)
                    p=None
                    if correct:
                        late=a.score(mat[1])[which]
                        block=mat[1][:,which//a.WIDTH,:]
                        null=block[np.arange(nd),shifts].sum(axis=1)
                        p=a.ptail(null,late)
                    records.append(dict(name=name,offset_bins=half,lag_min=delay*2.,ratio=fraction,chosen_min=a.LAGS[which]*2,correct=correct,
                                       validation_p_if_correct=p,recovered=bool(correct and p*a.N_FIELDS<.05)))
        print(name,flush=True)
    table=pd.DataFrame(records)
    table.to_csv("injections.csv.gz",index=False,float_format="%.8g",
                 compression={"method":"gzip","mtime":0})
    summary=table.groupby(["offset_bins","ratio"]).agg(tests=("name","size"),lag_found=("correct","sum"),recovered=("recovered","sum")).reset_index()
    summary["fraction"]=summary.recovered/summary.tests
    summary.to_csv("recovery.csv",index=False,float_format="%.7g")
    print(summary.to_string(index=False))
if __name__=="__main__":run()
