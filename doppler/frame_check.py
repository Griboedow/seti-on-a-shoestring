"""Calibrate velocity signs using independent Earth and stellar absorption features."""
from stack import *
from datetime import datetime,timezone
import time
BANDS={'stellar':(5164.,5187.),'oxygen':(6867.,6888.)}
GRID=np.arange(-60,81)/50.
PAD=70

def extract(q):
    rows={k:[] for k in BANDS}
    v=[]
    for r in q.itertuples():
        p=path(r)
        b=json.loads(p.with_suffix('.json').read_text())['berv']
        if b is None:continue
        with np.load(p) as g:
            x=g['wave'];y=g['flux']
        data={}
        for k,(lo,hi) in BANDS.items():
            ref=lo*np.exp(np.arange(-PAD,round(C*np.log(hi/lo))+PAD)/C)
            z=np.interp(ref,x,y,left=np.nan,right=np.nan)
            ok=np.isfinite(z)&(z>0)
            if ok.mean()<.98:break
            ids=np.arange(len(z))
            f=np.interp(ids,ids[ok],z[ok])
            f=np.clip(f/np.median(f),.02,1.5)
            data[k]=f-ndi.gaussian_filter1d(f,24.)
        if len(data)!=len(BANDS):continue
        v.append(b)
        for k in BANDS:rows[k].append(data[k])
    return np.array(v),{k:np.array(a) for k,a in rows.items()}

def alignment(y,v):
    """Mean cosine similarity across all pairs, no autocorrelation contribution."""
    n=len(y)
    # A linear interpolator smooths noise most at half-pixel offsets.
    # A Fourier translation keeps the same frequency response at all shifts.
    fourier=np.fft.rfft(y,axis=1)
    phase=2j*np.pi*v[:,None]*np.fft.rfftfreq(y.shape[1])
    assert np.abs(v).max()*np.abs(GRID).max()<PAD
    score=[]
    for scale in GRID:
        z=np.fft.irfft(fourier*np.exp(scale*phase),n=y.shape[1],axis=1)[:,PAD:-PAD]
        z-=z.mean(axis=1,keepdims=True)
        z/=np.linalg.norm(z,axis=1,keepdims=True)
        score.append((np.sum(z.sum(axis=0)**2)-n)/(n*(n-1)))
    return np.asarray(score)

def main():
    loc=SCR/'frames'
    loc.mkdir(exist_ok=True)
    t=pd.read_csv(ROOT/'selection.csv')
    while True:
        ready=[]
        for (pr,host,split),g in t.groupby(['priority','hostname','split']):
            p=loc/f"{digest(__file__)[:10]}_{pr}_{split}.csv"
            if not p.exists():
                if not all(path(r).exists() for r in g.itertuples()):continue
                v,arr=extract(g)
                print(host,split,len(v),len(g),flush=True)
                rows=[]
                for name,y in arr.items():
                    if len(v)<10:
                        rows.append(dict(host=host,split=split,band=name,available=len(g),used=len(v)))
                        continue
                    score=alignment(y,v)
                    def at(m):return float(score[GRID==m][0])
                    rows.append(dict(host=host,split=split,band=name,available=len(g),used=len(v),
                        span=np.ptp(v),best=GRID[score.argmax()],peak=score.max(),reversed=at(-1.),
                        fixed=at(0.),earth=at(1.)))
                pd.DataFrame(rows).to_csv(p,index=False)
            ready.append(pd.read_csv(p))
        if ready:
            out=pd.concat(ready,ignore_index=True)
            out.to_csv(ROOT/'frame_checks.csv' if len(out)==40 else SCR/'frames_partial.csv',index=False)
        if len(ready)==20 or '--watch' not in sys.argv:break
        if datetime.now(timezone.utc)>datetime(2026,12,16,0,15,tzinfo=timezone.utc):break
        time.sleep(150)
if __name__=='__main__':main()
