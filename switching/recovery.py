"""Add two power states to measured field controls, testing recurrence in both halves."""
from levels import *

def inject(t,f,e,state,delta):
    # The field-star residuals, observing times, directions and error bars are unchanged.
    return t,f+state[:,None]*delta[None,:],e

def run():
    data=[]
    for part in ("early","late"):
        d=pd.read_csv(ROOT/f"{part}_visits.csv")
        data.append({k:arrays(x) for k,x in d[d.slot>0].groupby(["field","slot"]) if len(x)>=8})
    records=[]
    rng=np.random.default_rng(2026121553)
    matched=sorted(set(data[0]).intersection(data[1]))
    for i,k in enumerate(matched):
        a,b=[d[k] for d in data]
        high=[rng.integers(0,2,size=len(t)) for t,f,e in (a,b)]
        direction=all(recurrence(block[0],h.astype(bool),a[0][0])["recurs"] for block,h in zip((a,b),high))
        for fraction in [0.,.05,.10,.20,.40]:
            delta=fraction*np.median(a[1][:,1])*np.array([.88,1.])
            fitdata=inject(*a,high[0],delta)
            late=inject(*b,high[1],delta)
            model=fit(*fitdata)
            assert "lo1" in model
            seen=validate(*late,model)
            consistent=bool(model["eligible"] and seen["consistent"])
            passed=False
            if consistent:
                passed=validate(*late,model,seed=99200+i)["passes"]
            records.append(dict(field=k[0],slot=k[1],step=fraction,ideal_recurrence=direction,
                eligible=model["eligible"],consistent=consistent,passes=passed))
        if i%50==0:print(i,len(matched),flush=True)
    table=pd.DataFrame(records)
    result=table.groupby("step",as_index=False).agg(n=("field","size"),
          ideal=("ideal_recurrence","sum"),early=("eligible","sum"),
          consistent=("consistent","sum"),passes=("passes","sum"))
    print(result.to_string(index=False),flush=True)
    table.to_csv(ROOT/"recovery.csv",index=False,lineterminator="\n")
    result.to_csv(ROOT/"sensitivity.csv",index=False,lineterminator="\n")

if __name__=="__main__":run()
