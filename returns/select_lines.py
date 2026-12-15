"""Identify the single-epoch line candidates without comparing future spectra."""
from observe import *
import json

class Survey:
    def __init__(self):
        self.m=pd.read_csv(NETWORK/'scans.csv')
        self.pairs=pd.read_csv(ROOT/'pairs.csv').query('covered')
        self.visits=pd.read_csv(ROOT/'visits.csv').set_index('scan')
        self.ref=pd.read_csv(ROOT/'directions.csv').groupby('scan').other.apply(list)
        blocks=pd.read_csv(NETWORK/'blocks.csv')
        n=int(self.m.stop.iloc[-1])
        self.freq=np.empty(n,np.int32)
        self.drift=np.empty(n,np.float32)
        self.snr=np.empty(n,np.float32)
        for rec in blocks.itertuples():
            q=slice(rec.first_row,rec.first_row+rec.rows)
            with np.load(NETWORK/'reduced'/rec.block) as data:
                assert data['sha256'].item()==rec.record_sha256 and int(data['start'])==rec.first_row
                self.freq[q]=data['freq']
                self.drift[q]=data['drift']
                self.snr[q]=data['snr']
        assert len(self.freq)==blocks.rows.sum()==28858709
        self.S=self.m.start.to_numpy()
        self.E=self.m.stop.to_numpy()
        self.cache={}

    def ref_freq(self,i):
        return np.sort(np.concatenate([self.freq[self.S[k]:self.E[k]] for k in self.ref[i]]))

    def hits(self,i):
        if i in self.cache:return self.cache[i]
        v=self.visits.loc[i]
        rows=np.arange(self.S[i],self.E[i])
        f=self.freq[rows].astype(np.int64)
        drift=self.drift[rows]
        snr=self.snr[rows]
        ok=(f>=1100000000)&(f<=1900000000)&(snr>=25.)
        a=f[ok]
        within=abs(drift[ok]-a*v.acc/(C+v.v))<=.020
        nearby=count(np.sort(f),a,2000)-1
        other=count(self.ref_freq(i),a,600)
        result=pd.DataFrame(dict(row=rows[ok],scan=i,hz=a,drift=drift[ok],predicted=a*v.acc/(C+v.v),
                      snr=snr[ok],slope_ok=within,isolated=nearby==0,clean=other==0,allowed=outside(a)))
        result['passes']=result.slope_ok&result.isolated&result.clean
        self.cache[i]=result
        return result

def outside(f):
    return (f<1200000000)|(f>1340000000)

def count(sorted_freq,x,width):
    return np.searchsorted(sorted_freq,x+width,side='right')-np.searchsorted(sorted_freq,x-width)

def predict(x,first,second):
    return x*(C+second.v)/(C+first.v)

def shortlist(s):
    first=np.unique(s.pairs.early)
    lines=pd.concat([s.hits(i).query('passes and allowed') for i in first],ignore_index=True)
    print('eligible early lines',len(lines),'scans',len(first),flush=True)
    if not len(lines):return lines
    # Use only earlier epochs when calculating local occupancy. This global
    # frequency index is a speedup, never a rank on future detections.
    order=np.argsort(s.freq)
    full=s.freq[order]
    times=s.m.mjd.to_numpy()
    names=s.m.name.to_numpy()
    prior=[]
    loc=lines.hz.to_numpy(dtype=np.int32)
    left=np.searchsorted(full,loc-5000)
    right=np.searchsorted(full,loc+5000,side='right')
    for r,a,b in zip(lines.itertuples(),left,right):
        ix=np.searchsorted(s.E,order[a:b],side='right')
        prior.append(int(((times[ix]<times[r.scan])&(names[ix]!=names[r.scan])).sum()))
    lines['earlier_other']=prior
    lines['star']=names[lines.scan]
    refs=set(s.pairs.star)-set(s.visits[s.visits.status.str.startswith('A')].name)
    lines['reference_only']=lines.star.isin(refs)
    lines=lines.sort_values(['earlier_other','snr','row','star'],ascending=[True,False,True,True])
    lines.to_csv(ROOT/'early.csv',index=False,float_format='%.12g')
    best=lines.drop_duplicates('star')
    initial=best[best.reference_only].head(4)
    chosen=pd.concat([initial,best.loc[~best.index.isin(initial.index)].head(8-len(initial))])
    out=[]
    for r in chosen.itertuples():
        choices=s.pairs[s.pairs.early==r.scan]
        j=choices.delta_v.abs().idxmax()
        second=int(choices.loc[j,'late'])
        f=s.visits.loc[r.scan]
        g=s.visits.loc[second]
        y=predict(r.hz,f,g)
        out.append(dict(star=r.star,reference_only=r.reference_only,row=r.row,early_scan=r.scan,late_scan=second,
                    early_mjd=f.mjd,late_mjd=g.mjd,hz=r.hz,drift=r.drift,snr=r.snr,earlier_other=r.earlier_other,
                    late_hz=y,late_rate=y*g.acc/(C+g.v),days=g.mjd-f.mjd))
    return pd.DataFrame(out)

if __name__=='__main__':
    s=Survey()
    selected=shortlist(s)
    print(selected.to_string(index=False))
    selected.to_csv(ROOT/'predictions.csv',index=False,float_format='%.15g')
