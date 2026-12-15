"""Pair the two acquisition methods on new draws from the 2016 simulation design."""
from concurrent.futures import ProcessPoolExecutor
from resolve import INPUT, previous, base, check, resolve, pin, save, pd, np


def jobs():
    return [(kind,a,w,j) for kind,a in previous.CASES for w in base.WIDTHS
            for j in range(16,32)]+[("none",0,8,16)]


def score(x,off,model):
    rows = [check(x[s],model,previous.advance(s),off[s])[0] for s in "ABC"]
    ok = all(r["passed"] for r in rows)
    if ok:
        for s in "BC":
            n,_ = previous.test(x[s],off[s],model,previous.advance(s),[160512,ord(s)])
            ok &= n["passed"]
    return bool(ok),max(r["q"] for r in rows),max(r["timer"] for r in rows)


def replay(job):
    kind,deg,w,j = job
    start,ticks = previous.sequence(kind,w,j)
    x = {s:previous.inject(previous.data(s,"W3"),kind,deg,ticks[s]) for s in "ABC"}
    off = {s:previous.inject(previous.data(s,"HIP9480"),kind,deg,ticks[s]) if kind=="receiver"
           else previous.data(s,"HIP9480") for s in "ABC"}
    fit = resolve(x["A"])
    m = fit["chosen"]
    old = fit["initial"]
    first = score(x,off,old)
    ok,q,timer = score(x,off,m) if fit["changed"] else first
    def right(z):
        d = abs((z["origin"]-start+w//2)%w-w//2)
        return bool(kind not in ("sine","smooth","none") and z["w"]==w and d<=w//8)
    strict = ok and q<.2 and timer<.35
    n,errors = 0,0
    if strict and right(m) and kind in ("map","random"):
        choices,truth = previous.decisions(x["A"],m,0,ticks["A"])
        orientation = 1 if np.sum(choices*truth)>=0 else -1
        for s in "BC":
            choices,truth = previous.decisions(x[s],m,previous.advance(s),ticks[s])
            errors += int(np.sum(choices*orientation!=truth))
            n += len(truth)
    return dict(kind=kind,degree=deg,width=w,trial=j,start=start,fitted=m["w"],
                old_origin=old["origin"],origin=m["origin"],changed=fit["changed"],
                rho_before=fit["rho_initial"],rho_other=fit["rho_alternative"],
                q=q,timer=timer,old_passed=first[0],passed=ok,strict=strict,
                old_lock=first[0] and right(old),new_lock=ok and right(m),
                final_lock=strict and right(m),bits=n,errors=errors)


def summary(t):
    return t.groupby(["kind","degree"],as_index=False).agg(
        n=("trial","size"),before=("old_passed","sum"),corrected=("passed","sum"),
        strict=("strict","sum"),old_lock=("old_lock","sum"),new_lock=("new_lock","sum"),
        final_lock=("final_lock","sum"),bits=("bits","sum"),errors=("errors","sum"))


def run():
    pin("design.json",INPUT,True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        out = []
        for i,r in enumerate(pool.map(replay,jobs(),chunksize=4)):
            out.append(r)
            if (i+1)%128==0:
                print(i+1,flush=True)
    t = pd.DataFrame(out)
    save("trials",t)
    a = summary(t)
    save("sensitivity",a)
    print(a.to_string(index=False))


if __name__=="__main__":
    run()
