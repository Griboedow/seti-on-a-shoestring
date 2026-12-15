"""Score all directions in each completed host and freeze the early shortlist separately."""
from model import *
from datetime import datetime,timezone
from itertools import combinations
import hashlib,sys,time

def digest(p):
    data=(ROOT/p).read_bytes().replace(b"\r\n",b"\n")
    return hashlib.sha256(data).hexdigest()

def inputs():
    return {f:digest(f) for f in ["model.py","survey.py","protocol.md","planets.csv","mask.csv","fetch.py"]}

def process(kic,split):
    planets=list(PLANETS[PLANETS.kepid==kic].itertuples())
    totals={(p.kepoi_name,r.kepoi_name):Total() for p in planets for r in planets if p!=r}
    for q in load(kic,split):
        f,_=residual(q)
        state={p.kepoi_name:orbit(q.t,p) for p in planets}
        rot=offsets(q)
        for p,r in combinations(planets,2):
            c,_=corners(q.t,f,p.koi_period,r.koi_period)
            for a,b,terms in [(p,r,c),(r,p,c[[0,2,1,3]])]:
                x,y=a.kepoi_name,b.kepoi_name
                w=visible(state[x],state[y],b.r_R)
                totals[x,y].add(q,w,terms,rot)
    rows=[];quarters=[];null=[]
    names={p.kepoi_name:p.kepler_name for p in planets}
    for (a,b),total in totals.items():
        stats,z=total.finish()
        key=dict(kic=int(kic),src=a,dst=b,source=names[a],receiver=names[b])
        rows.append(dict(**key,**stats))
        quarters.extend([dict(**key,**v) for v in total.pieces])
        null.append(z)
    return rows,quarters,np.array(null)

def when():
    return datetime.now(timezone.utc)

def run(split,watch=False):
    campaign=inputs()
    tag=hashlib.sha256(json.dumps(campaign,sort_keys=True).encode()).hexdigest()[:10]
    cache=SCR/"analysis"/tag
    cache.mkdir(parents=True,exist_ok=True)
    if split=="late":
        lock=json.loads((ROOT/"lock.json").read_text())
        assert lock["inputs"]==campaign and lock["predictions"]==digest("predictions.csv")
    todo=list(PLANETS.kepid.unique())
    while todo:
        for kic in list(todo):
            if not (SCR/str(kic)/(split+".json")).exists():continue
            base=cache/f"{split}_{kic}"
            if not base.with_suffix(".json").exists():
                s,q,z=process(kic,split)
                np.save(base.with_suffix(".npy"),z)
                base.with_suffix(".tmp").write_text(json.dumps([s,q],allow_nan=False))
                base.with_suffix(".tmp").replace(base.with_suffix(".json"))
                print(when().isoformat(timespec="seconds"),split,kic,len(s),sum(v["eligible"] for v in s),flush=True)
            todo.remove(kic)
        if not todo and (ROOT/f"{split}_files.csv").exists():break
        if not watch or when()>=datetime(2026,12,16,0,20,tzinfo=timezone.utc):
            print("Outstanding hosts",len(todo))
            return
        time.sleep(60)
        if not todo:todo=list(PLANETS.kepid.unique())
    if not (ROOT/f"{split}_files.csv").exists():raise RuntimeError("Manifest is not ready")
    rows=[];quarters=[]
    for kic in PLANETS.kepid.unique():
        s,q=json.loads((cache/f"{split}_{kic}.json").read_text())
        rows.extend(s);quarters.extend(q)
    result=pd.DataFrame(rows)
    assert len(result)==1578 and result.kic.nunique()==357 and campaign==inputs()
    for f,data in [(split,result),(split+"_quarters",pd.DataFrame(quarters))]:
        data.to_csv(ROOT/(f+".csv"),index=False,float_format="%.13g",lineterminator="\n")
    if split=="early":
        selected=(result[result.eligible].sort_values(["z","kic","src","dst"],ascending=[False,True,True,True])
                      .drop_duplicates("kic").head(10))
        assert len(selected)==10
        selected.to_csv(ROOT/"predictions.csv",index=False,float_format="%.13g",lineterminator="\n")
        lock=dict(inputs=campaign,cache=tag,predictions=digest("predictions.csv"),manifest=digest("early_files.csv"))
        (ROOT/"lock.json").write_text(json.dumps(lock,indent=2))
        print(selected[["kic","source","receiver","episodes","z","rank"]].round(4).to_string(index=False))
    else:
        selection=pd.read_csv(ROOT/"predictions.csv")[["kic","src","dst","z"]].rename(columns={"z":"early_z"})
        checks=selection.merge(result,how="left",validate="one_to_one")
        checks["family_rank"]=np.minimum(1.,10*checks["rank"])
        checks["passes"]=checks.eligible & (checks["rank"]<=.005)&(checks.score>0)&(checks.direct>0)&(checks.positive>=4)
        checks.to_csv(ROOT/"checked.csv",index=False,float_format="%.13g",lineterminator="\n")
        print(checks[["kic","source","receiver","early_z","z","rank","passes"]].to_string(index=False))
        pooled(cache,result)

def pooled(cache,late):
    early=pd.read_csv(ROOT/"early.csv")
    keys=["kic","src","dst"]
    assert np.array_equal(early[keys].values,late[keys].values)
    ok=early.eligible&late.eligible
    products=[]
    for kic,g in late[ok].groupby("kic"):
        local=late.index[late.kic==kic].get_indexer(g.index)
        assert np.all(local>=0)
        fixed=early.loc[g.index,"z"].to_numpy()
        later=np.load(cache/f"late_{kic}.npy")[local]
        products.append((later*fixed[:,None]).mean(axis=0))
    val=np.mean(products,axis=0)
    summary=dict(hosts=len(products),pairs=int(ok.sum()),mean_product=val[0],
                 rank=float((1+np.sum(val[1:]>=val[0]))/len(val)),
                 null_avg=val[1:].mean(),null_sd=val[1:].std())
    (ROOT/"population.json").write_text(json.dumps(summary,indent=2))
    print(summary)

if __name__=="__main__":run("late" if "--late" in sys.argv else "early","--watch" in sys.argv)
