"""Exploratory extension: search all alignments, calibrate the complete maximization.

Within each length, rotate each host's late profile independently by an integer phase.
Group KOIs sharing a KIC. Independent offsets per prime length are equivalent to a
uniform random integer offset modulo the product of those lengths.
"""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[var]="1"
import numpy as np
import pandas as pd
from scipy.stats import rankdata
import search as s

N_RANDOM=4999
def cube(a,b):
    return np.stack([a@np.roll(b,z,axis=1).T for z in range(a.shape[1])])

class Scanner:
    def __init__(self,a,b,valid):
        self.n,self.length=a.shape
        self.train=cube(a,a)
        self.cross=cube(a,b)
        self.test=cube(b,b)
        self.own=np.diagonal(self.cross,axis1=1,axis2=2)
        self.ids=np.arange(self.n)
        self.valid=np.triu(valid,1)
        # Descending thresholds are an exact max-search optimization only.
        levels={7:[.9,.8,.65,.5],11:[.6,.45,.3],13:[.5,.4,.3],17:[.38,.26],19:[.35,.24]}
        self.options=[]
        for level in levels[self.length]+[-2.]:
            z,i,j=np.where(self.valid[None,:,:] & (self.train>=level))
            self.options.append((level,z,i,j))
    def max_score(self,g):
        own=self.own[g,self.ids]
        for level,z,i,j in self.options:
            m=(own[i]>=level)&(own[j]>=level)
            if not m.any():continue
            u,v,q=i[m],j[m],z[m]
            w1=self.cross[(g[v]+q)%self.length,u,v]
            w2=self.cross[(g[u]-q)%self.length,v,u]
            w3=self.test[(g[v]+q-g[u])%self.length,u,v]
            scores=np.minimum.reduce([self.train[q,u,v],own[u],own[v],w1,w2,w3])
            ix=scores.argmax()
            if scores[ix]>=level:return scores[ix],int(u[ix]),int(v[ix]),int(q[ix])
        raise RuntimeError("empty search")

def run():
    rng=np.random.default_rng(s.SEED+1)
    raw,meta,_=s.load()
    sets=s.prepare(raw,meta)
    a=s.make_profiles(raw,sets,0)
    b=s.make_profiles(raw,sets,1)
    records=[]
    maxima={}
    for length,(keys,valid) in sets.items():
        aa,bb=map(s.normalize,(a[length],b[length]))
        scan=Scanner(aa,bb,valid)
        obs,i,j,z=scan.max_score(np.zeros(len(keys),dtype=int))
        kics,group=np.unique(meta.loc[keys].KIC,return_inverse=True)
        vv=[obs]
        for _ in range(N_RANDOM):
            g=rng.integers(length,size=len(kics))[group]
            vv.append(scan.max_score(g)[0])
        maxima[length]=vv
        ka,kb=keys[i],keys[j]
        four=np.stack([aa[i],np.roll(aa[j],z),bb[i],np.roll(bb[j],z)])
        similarities=four@four.T
        assert np.isclose(similarities[np.triu_indices(4,1)].min(),obs)
        records.append(dict(length=length,KOI_A=f"{ka:.2f}",KOI_B=f"{kb:.2f}",KIC_A=meta.at[ka,"KIC"],KIC_B=meta.at[kb,"KIC"],
                            A=meta.at[ka,"kepler_name"],B=meta.at[kb,"kepler_name"],
                            period_A=meta.at[ka,"Per"],period_B=meta.at[kb,"Per"],
                            roll_B_by=z,weakest_r=obs,r_early=similarities[0,1],r_late=similarities[2,3],r_AA=similarities[0,2],
                            r_AB=similarities[0,3],r_BA=similarities[1,2],r_BB=similarities[1,3],null_median=np.median(vv[1:]),null95=np.quantile(vv[1:],.95)))
        print("Done",length,records[-1],flush=True)
    dist=pd.DataFrame(maxima)
    ranks=rankdata(-dist.to_numpy(),axis=0,method="max")/(N_RANDOM+1)
    # Min-p correction across the five differently dimensional searches.
    rec=pd.DataFrame(records)
    rec["p_by_length"]=ranks[0]
    rec["p_all_lengths"]=[(ranks.min(axis=1)<=p).mean() for p in ranks[0]]
    rec.to_csv("exhaustive.csv",index=False,float_format="%.8g")
    dist.to_csv("phase_trials.csv.gz",index=False,float_format="%.10g")
    print(rec.to_string(index=False))
if __name__=="__main__":run()
