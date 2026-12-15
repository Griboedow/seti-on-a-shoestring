"""Find a four-sample clock origin before looking for a two-sector phase reference."""
import sys
import json
import numpy as np
from window import HERE,profiles,pin,NAMES
from audit import same
from exposure import weights
sys.path.insert(0,str(HERE.parent/"sector_track"))
from tracker import score,support
sys.path.insert(0,str(HERE.parent/"sector_reference"))
from angles import WORD,fractions

N=383
TRIALS=48


def injections(j,x):
    rng=np.random.default_rng([98760,j])
    labels=rng.integers(2,size=(TRIALS,2,386))
    bits=rng.integers(2,size=(TRIALS,1,437))
    u=fractions(bits)
    uniform=rng.random((TRIALS,1,386))
    for k in range(TRIALS):
        offset=k%4
        idx=(np.arange(x.shape[-1])-offset)//4+1
        seq=WORD[(np.arange(437)+k)%31]
        cycle=fractions(seq)
        both=labels[k,:1]
        base=both+u[k]
        for mode,turns,f in [("full",base,1.),("partial75",base,.75),("partial50",base,.50),
                             ("psk",both+.5,1.),("unrelated",labels[k]+u[k],1.),
                             ("random",both+uniform[k],1.),("periodic_axis",both+cycle,1.),
                             ("table",(seq[:386]+cycle)[None],1.)]:
            move=np.exp(1j*np.pi*turns[:,idx])
            yield mode,k,offset,x*(1-f+f*move)


def bins(x,offset):
    return x[:,offset:offset+4*N].reshape(2,N,4).mean(axis=-1)


def prepare(x,off,split,offset):
    y,z=bins(x,offset),bins(off,offset)
    w=weights(y,z)[0]
    starts=offset+4*np.arange(N)
    left=starts+3<split
    right=starts>=split
    w[~(left|right)]=0.
    cut=int((~right).sum())
    assert left.any() and right.any() and 2<cut<N-2
    energy=float(np.sum(abs(y[:,left])**2)/left.sum())
    return y,z,w,cut,energy


def classify(x,off,split,offset,detail=False):
    y,z,w,cut,energy=prepare(x,off,split,offset)
    areas=[d for _,_,d in support(w,cut)]
    f=score(np.angle(y),w,cut,2)["affine"]
    valid=all(a["eligible"] for a in areas)
    passed=bool(f["passed"][0])
    reverse_eligible=all(d["eligible"] for _,_,d in support(w[::-1],N-cut))
    reverse=blank=None
    if detail or passed:
        reverse=bool(score(np.angle(y[:,::-1]),w[::-1],N-cut,2)["affine"]["passed"][0])
        blank=bool(score(np.angle(z),w,cut,2)["affine"]["passed"][0])
    base=dict(offset=offset,energy=energy,eligible=valid,early_eligible=areas[0]["eligible"],
              early_two=float(f["two_0"][0]),passed=passed,reverse=reverse,
              reverse_eligible=reverse_eligible,blank=blank,
              accepted=passed and not reverse and not blank)
    if detail:
        base.update(cut=cut,support=areas,metrics={k:v[0].item() for k,v in f.items()})
    return base


def choose(rows):
    a=max(rows,key=lambda r:r["energy"])["offset"]
    subset=[r for r in rows if r["early_eligible"]]
    b=max(subset,key=lambda r:r["early_two"])["offset"] if subset else -1
    return a,b


def trial(x,off,split,offset):
    v=[classify(x,off,split,k) for k in range(4)]
    a,b=choose(v)
    ref=v[offset]
    return dict(truth=offset,power=a,phase=b,eligible=ref["eligible"],
                reverse_eligible=ref["reverse_eligible"],passed=ref["passed"],
                accepted=ref["accepted"],reverse=ref["reverse"],blank=ref["blank"],
                chosen_pass=bool(v[a]["accepted"]),native_rule=bool(a==b and v[a]["accepted"]
                and v[a]["reverse_eligible"]),energy=[r["energy"] for r in v],
                phase_score=[r["early_two"] if r["early_eligible"] else None for r in v])


def summary(v):
    assert len(v)==TRIALS
    t=np.array([r["truth"] for r in v])
    a,b=[np.array([r[k] for r in v])==t for k in ("power","phase")]
    yes=np.array([r["accepted"] for r in v])
    possible=np.array([r["reverse_eligible"] for r in v])
    return dict(n=len(v),eligible=sum(r["eligible"] for r in v),reverse_eligible=int(possible.sum()),
                power=int(a.sum()),phase=int(b.sum()),both=int((a&b).sum()),
                forward=sum(r["passed"] for r in v),retained=int(yes.sum()),
                power_accepted=int((yes&a).sum()),phase_accepted=int((yes&b).sum()),
                both_accepted=int((yes&a&b&possible).sum()),
                blind=sum(r["native_rule"] for r in v),
                all_power_offsets=sum(r["chosen_pass"] for r in v))


def run(create=False):
    for k in ("forecast","design","clock","exposure"):
        pin(k)
    d={}
    split=json.loads((HERE/"window.json").read_bytes())["splits"]
    for j,(name,x,off,t) in enumerate(profiles()):
        assert split[name]==t
        native=[classify(x,off,t,k,True) for k in range(4)]
        power,phase=choose(native)
        candidate=bool(power==phase and native[power]["reverse_eligible"] and native[power]["accepted"])
        trials={}
        for mode,idx,k,y in injections(j,x):
            rows=trials.setdefault(mode,[])
            assert idx==len(rows)
            rows.append(trial(y,off,t,k))
        counts={k:summary(v) for k,v in trials.items()}
        d[name]=dict(candidate=candidate,power=power,phase=phase,
                     native=native,summary=counts,trials=trials)
        if create:
            print(name,candidate,power,phase,flush=True)
            print({k:[v[u] for u in ("eligible","power","phase","power_accepted","both_accepted")]
                   for k,v in counts.items()},flush=True)
    file=HERE/"results.json"
    if create and not file.exists():
        file.write_bytes((json.dumps(d,indent=1,allow_nan=False)+"\n").encode())
    same(d,json.loads(file.read_bytes()),tol=1e-8)
    return d


if __name__=="__main__":
    run("--create" in sys.argv)
