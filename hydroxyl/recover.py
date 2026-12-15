"""Run a blind recovery challenge using the frozen measured-power procedure."""
from validate import *
import surfaces, search, validate
from eight.stack import line
from velocities.model import ensemble
from unittest.mock import patch
from contextlib import redirect_stdout, ExitStack

BATCHES=12
LEVELS=np.array([2.,4.,8.,16.,32.])
ON=TABLE.source.eq("HIP114622")
assert np.array_equal(np.where(ON)[0],np.r_[np.arange(0,48,2),54])

class Challenge:
    def __init__(self,index):
        assert 0<=index<BATCHES
        rng=np.random.default_rng(1665500)
        f=CENTER+38000*np.arange(-2,3)+rng.uniform(-3000,3000,(BATCHES,5))
        amps=np.array([rng.permutation(LEVELS) for _ in range(BATCHES)])
        self.freq=f[index]
        self.power=amps[index]
        self.seed=1665501+index
        self.number=index
        self.draws=ensemble(len(LEVELS),seed=self.seed)
        subdir=hashlib.sha256((sha(__file__)+sha(ROOT/"lock.json")).encode()).hexdigest()[:10]
        self.root=SCR/"recover"/subdir/f"{index:02}"
        self.root.mkdir(exist_ok=True,parents=True)
        self.ratios={}
        for nt,block in TABLE.groupby("nt"):
            t=np.stack([times(r) for _,r in block.iterrows()])
            q=frequency_ratio(t,"b",draws=self.draws)
            for k,idx in enumerate(block.index):
                self.ratios[TABLE.key[idx]]=q[:,k]

    def inject(self,r):
        if r.source!="HIP114622":return prefilter(r)
        y,first,channel=read(r)
        freqs=self.ratios[r.key]*self.freq[:,None,None]
        out=[]
        for j,spectrum in enumerate(y):
            _,sigma=normalize(spectrum)
            mid=(freqs[:,j,1]-first)/channel
            width=abs(freqs[:,j,2]-freqs[:,j,0])/channel
            radius=int(np.ceil(width.max()/2)+7)
            k=np.rint(mid).astype(int)
            assert np.min(np.diff(k))>2*radius and k.min()>radius and k.max()+radius<len(spectrum)
            grid=k[:,None]+np.arange(-radius,radius+1)
            shape=line(grid-mid[:,None],width[:,None])
            assert np.allclose(shape.sum(axis=1),1.,atol=.00002)
            spectrum[grid]+=(self.power*sigma[k])[:,None]*shape
            out.append(normalize(spectrum)[0])
        return np.stack(out),first,channel

    def planes(self):
        for i in TABLE.index[TABLE.split=="fit"]:
            if ON.iat[i]:
                with patch.object(surfaces,"prefilter",self.inject):yield i,make_surface(i)
            else:yield i,surface(i)

    def blind(self):
        path=self.root/"predictions.csv"
        if path.exists():return pd.read_csv(path)
        # Reuse the production calculation and the production selection rule.
        maps=dict(self.planes())
        active=inputs()
        frames=[]
        for mode in ("nominal","bank"):
            folder=self.root/mode
            folder.mkdir(exist_ok=True)
            with ExitStack() as stack:
                for key,val in dict(ROOT=folder,SCR=folder,inputs=lambda:active,surface=maps.__getitem__).items():
                    stack.enter_context(patch.object(search,key,val))
                if mode=="nominal":
                    a=search_block([0],tracks()[:1],maps)
                    freeze(np.stack([v[0] for v in a]),np.zeros_like(GRID,dtype=int),active)
                else:search.run()
            frames.append(pd.read_csv(folder/"predictions.csv").assign(mode=mode))
        table=pd.concat(frames,ignore_index=True)
        table.to_csv(path,index=False,float_format="%.16g",lineterminator="\n")
        return table

    def associate(self,prior):
        frac=[]
        pars=parameters()[prior.orbit]
        for i,r in TABLE[(TABLE.split=="fit")&ON].iterrows():
            truth=self.ratios[r.key]*self.freq[:,None,None]
            pred=predict(pars,times(r))*prior.frequency_hz.to_numpy()[:,None,None]
            actual=np.maximum(abs(truth[:,:,2]-truth[:,:,0]),-r.foff*1.e6)[:,None,:]
            model=np.maximum(abs(pred[:,:,2]-pred[:,:,0]),-r.foff*1.e6)[None,:,:]
            delta=abs(truth[:,None,:,1]-pred[None,:,:,1])
            overlap=np.clip((actual+model)/2-delta,0.,np.minimum(actual,model))
            frac.append(overlap/actual)
        return np.concatenate(frac,axis=2).mean(axis=2)

    def oracle(self):
        j=np.rint((self.freq-CENTER)/STEP).astype(int)+5000
        return pd.DataFrame(dict(choice=1+np.arange(len(j)),orbit=-1,grid_index=j,
                                frequency_hz=self.freq,mode="known",score=np.nan))

    def apply(self,mode,prior):
        out=self.root/mode
        out.mkdir(exist_ok=True)
        pars=parameters()[prior.orbit] if mode!="known" else None
        def model(p,t):
            if mode!="known":return predict(p,t)
            # Shift the entire grid by a sub-bin offset for the exact-frequency benchmark.
            q=frequency_ratio(t,"b",draws=self.draws)
            return q*(self.freq/GRID[prior.grid_index.to_numpy()])[:,None,None]
        rows=[]
        for split in ("third","june"):
            with (out/(split+".log")).open("w") as log,redirect_stdout(log),ExitStack() as stack:
                for key,val in dict(ROOT=out,SCR=out,prefilter=self.inject,predict=model).items():
                    stack.enter_context(patch.object(validate,key,val))
                score(split,prior,pars)
            rows.append(pd.read_csv(out/(split+"_scores.csv")))
        return rows

    def run(self):
        final=self.root/"trial.csv"
        if final.exists():return pd.read_csv(final)
        table=self.blind()
        measurements=[]
        for mode,p in list(table.groupby("mode",sort=False))+[("known",self.oracle())]:
            p=p.reset_index(drop=True)
            frac=self.associate(p) if mode!="known" else np.eye(5)
            third,june=self.apply(mode,p)
            assert ((frac>=.5).sum(axis=0)<=1).all()
            for k,f in enumerate(self.freq):
                found=np.flatnonzero(frac[k]>=.5)
                accept=len(found)>0
                row=dict(batch=self.number,seed=self.seed,mode=mode,injected_hz=f,amplitude=self.power[k],
                         best_overlap=frac[k].max(),matched=accept,third=False,june=False,recovered=False)
                if accept:
                    i=found[0]
                    sel=p.iloc[i];a=third.iloc[i];b=june.iloc[i]
                    assert sel.choice==a.choice==b.choice
                    row.update(choice=sel.choice,orbit=sel.orbit,selected_hz=sel.frequency_hz,
                       fit_score=sel.score,overlap=frac[k,i],third_signal=a.target,third_contrast=a.contrast,
                       third_positive=a.positive_pairs,third_adjusted=a.adjusted_5,june_signal=b.target,
                       june_max_ref=b.max_reference,june_rank=b.rank_target,
                       third=a.passes,june=b.passes,recovered=a.passes and b.passes)
                measurements.append(row)
        tab=pd.DataFrame(measurements)
        tab.to_csv(final.with_suffix(".tmp"),index=False,float_format="%.16g",lineterminator="\n")
        final.with_suffix(".tmp").replace(final)
        return tab

def run(num=BATCHES):
    frozen()
    assert all((ROOT/(s+"_scores.csv")).exists() for s in ("third","june"))
    done=[]
    for i in range(num):
        ex=Challenge(i)
        done.append(ex.run())
        table=pd.concat(done,ignore_index=True)
        table.to_csv(ROOT/"recovery.csv",index=False,float_format="%.15g",lineterminator="\n")
        print(utc().isoformat(timespec="seconds"),"finished",i+1,flush=True)
        print(table.groupby(["mode","amplitude"])[["matched","third","june","recovered"]].sum().to_string(),flush=True)

if __name__=="__main__":run()
