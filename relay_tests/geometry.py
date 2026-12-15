"""Early-only geometry and the adjoint of the survey's linear contrast."""
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SURVEY = ROOT.parent/"relay"
sys.dont_write_bytecode = True
sys.path.insert(0,str(SURVEY))
import model as survey

CACHE = ROOT/"cache"
CACHE.mkdir(exist_ok=True)
HOSTS = sorted(int(k) for k in survey.PLANETS.kepid.unique())
TOL = 1e-7
TAG = "relay-audit-v1"


def stable(*parts):
    return hashlib.sha256("|".join(map(str,[TAG,*parts])).encode()).hexdigest()


def read_early(kic):
    folder = survey.SCR/str(kic)
    files = json.loads((folder/"early.json").read_text())
    assert all(0<=r["quarter"]<=8 and r["kic"]==kic for r in files)
    data = survey.load(kic,"early")
    assert all(0<=q.number<=8 and q.kic==kic for q in data)
    return data


def objects(kic):
    return list(survey.PLANETS[survey.PLANETS.kepid==kic].itertuples())


def bracket(t,valid,idx,delta):
    target = t[idx]+delta
    upper = np.searchsorted(t,target,side="right")
    inside = (upper>0)&(upper<len(t))
    j = np.clip(upper,1,len(t)-1)
    span = t[j]-t[j-1]
    good = inside&valid[j]&valid[j-1]&(span<=1.1*survey.CADENCE)
    return good,j,(target-t[j-1])/span


def adjoint(t,valid,w,p,q):
    """Four row vectors reproduce each weighted control after mask interpolation."""
    idx = np.flatnonzero(valid&(w>0))
    h = np.zeros((4,len(t)))
    if not len(idx):
        return h
    pieces = []
    counts = np.zeros(len(idx),int)
    for dp in (-p,p):
        for dq in (-q,q):
            refs = [bracket(t,valid,idx,d) for d in (dp,dq,dp+dq)]
            ok = refs[0][0]&refs[1][0]&refs[2][0]
            counts += ok
            pieces.append((ok,refs))
    h[0,idx[counts>0]] = w[idx[counts>0]]
    for ok,refs in pieces:
        scale = w[idx[ok]]/counts[ok]
        for j,(_,upper,frac) in enumerate(refs,1):
            np.add.at(h[j],upper[ok]-1,scale*(1-frac[ok]))
            np.add.at(h[j],upper[ok],scale*frac[ok])
    return h


def combine(h):
    return h[0]-h[1]-h[2]+h[3]


def powers(f):
    return float(f@f)


def check_adjoint(t,f,w,h,p,q):
    """Direct comparison against the survey implementation for an arbitrary flux array."""
    c,_ = survey.corners(t,f,p,q)
    z = np.nansum(c*w[None,:],axis=1)
    assert np.allclose(z,h@np.nan_to_num(f),atol=2e-8,rtol=1e-10)
    assert np.max(np.abs(combine(h).sum()))<1e-8
    assert abs(combine(h)@(t-t[0]))<1e-7


class Budget:
    def __init__(self,a,b):
        self.pair = a,b
        self.windows = []
        self.quarters = 0
        self.val = np.zeros(9)

    def add(self,q,valid,w,h):
        # The flux time series never enters this calculation. Only availability does.
        active = h[0]>0
        self.windows.extend(q.t[active].tolist())
        self.quarters += int(active.any())
        self.val += np.r_[powers(w),powers(w[q.good]),powers(w[valid]),
                          powers(combine(h)),h@w,len(q.t)]

    def record(self):
        a,b = self.pair
        episodes = int(bool(self.windows))+int((np.diff(sorted(self.windows))>=.25).sum())
        full,masked,direct,noise2,e,x,y,z,grid = self.val
        ref = e-x-y+z
        eligible = episodes>=12 and self.quarters>=4 and e>=12-TOL
        ratio = max(a.koi_period,b.koi_period)/min(a.koi_period,b.koi_period)
        if noise2>0:
            assert ref<=np.sqrt(noise2*direct)+1e-6
        return dict(kic=a.kepid,src=a.kepoi_name,dst=b.kepoi_name,
                    source=a.kepler_name,receiver=b.kepler_name,ratio=ratio,
                    detuning=abs(ratio-round(ratio)),grid_n=int(grid),
                    geometric_w2=full,masked_w2=masked,direct_w2=direct,usable_w2=e,
                    noise_norm=np.sqrt(noise2),minus_src=x,minus_dst=y,plus_both=z,signal=ref,
                    gain=ref/e if e>0 else np.nan,
                    relative_snr=ref/np.sqrt(noise2*direct) if noise2*direct>0 else np.nan,
                    episodes=episodes,quarters=self.quarters,eligible=bool(eligible))


def process(kic):
    planets = objects(kic)
    total = {(p.kepoi_name,r.kepoi_name):Budget(p,r) for p in planets for r in planets if p!=r}
    for q in read_early(kic):
        flux,_ = survey.residual(q)
        valid = np.isfinite(flux)
        state = {p.kepoi_name:survey.orbit(q.t,p) for p in planets}
        for (src,dst),budget in total.items():
            a,b = budget.pair
            w = survey.visible(state[src],state[dst],b.r_R)
            h = adjoint(q.t,valid,w,a.koi_period,b.koi_period)
            budget.add(q,valid,w,h)
    return [v.record() for v in total.values()]


def write(data,name):
    data.to_csv(ROOT/name,index=False,float_format="%.11g",lineterminator="\n")


def sample(d):
    elig = d[d.eligible].copy()
    elig["tie"] = [stable(v.kic,v.src,v.dst) for v in elig.itertuples()]
    elig["host"] = [stable(v.kic) for v in elig.itertuples()]
    return elig.sort_values(["host","tie"]).drop_duplicates("kic").head(96)


def run(watch=False):
    campaign = hashlib.sha256()
    for path in [Path(__file__),SURVEY/"model.py",SURVEY/"planets.csv",SURVEY/"mask.csv"]:
        campaign.update(path.read_bytes().replace(b"\r\n",b"\n"))
    base = CACHE/campaign.hexdigest()[:14]
    base.mkdir(exist_ok=True)
    outstanding = HOSTS.copy()
    while outstanding:
        for kic in list(outstanding):
            meta = survey.SCR/str(kic)/"early.json"
            if not meta.is_file():
                continue
            stamp = hashlib.sha256(meta.read_bytes()).hexdigest()[:12]
            target = base/f"{kic}_{stamp}.json"
            if not target.is_file():
                d = pd.DataFrame(process(kic))
                temp = target.with_suffix(".tmp")
                d.to_json(temp,orient="records",double_precision=14)
                temp.replace(target)
            outstanding.remove(kic)
        print(f"Host coverage {len(HOSTS)-len(outstanding)}/{len(HOSTS)}",flush=True)
        if outstanding:
            if not watch:
                return
            time.sleep(60)
    data = []
    for kic in HOSTS:
        meta = survey.SCR/str(kic)/"early.json"
        stamp = hashlib.sha256(meta.read_bytes()).hexdigest()[:12]
        data.extend(json.loads((base/f"{kic}_{stamp}.json").read_text()))
    d = pd.DataFrame(data)
    assert len(d)==1578 and d.kic.nunique()==357
    write(d,"geometry.csv")
    chosen = sample(d)
    write(chosen,"sample.csv")
    print("Eligible",d.eligible.sum(),"Hosts",d.loc[d.eligible,"kic"].nunique(),"Selected",len(chosen))


if __name__=="__main__":
    run("--watch" in sys.argv)
