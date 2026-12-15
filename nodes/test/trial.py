"""Run only the four adopted dynamical forecasts as local quarter manifests arrive."""
import argparse
from datetime import datetime,timezone
import json
import time
import numpy as np
import pandas as pd
from orbit import (HERE,SCR,RELAY,DIRS,SPLITS,LIMIT,Trajectory,manifest,digest,lock,load,
                   circular,terms,survey,write,checks)

FIELDS = ["PDCSAP_FLUX","SAP_FLUX","SAP_BKG","MOM_CENTR1","MOM_CENTR2","POS_CORR1","POS_CORR2"]


def stamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def groups(row,split,quarter,geometry,t,w,alt,c):
    usable = np.isfinite(c[0])
    ids = np.flatnonzero(usable&(w>0))
    if not len(ids):
        return []
    out = []
    for ii in np.split(ids,np.flatnonzero(np.diff(t[ids])>=.25)+1):
        a,b = w[ii],alt[ii]
        num = c[:,ii]@a
        out.append(dict(kic=row.kic,split=split,quarter=quarter,geometry=geometry,
                        first_bkjd=t[ii[0]],last_bkjd=t[ii[-1]],n=len(ii),shared=int((b>0).sum()),
                        shares_cadence=bool((b>0).any()),weight2=float(a@a),dot=float(a@b),
                        direct=float(num[0]) if geometry=="dynamical" else None,
                        contrast=float(num@[1.,-1.,-1.,1.]) if geometry=="dynamical" else None))
    return out


def visibility(q,row,f,w,v):
    # Apply the same interpolation masks to isolated artificial beams.
    x,y = [terms(q,row,np.where(np.isfinite(f),weight,np.nan)) for weight in (w,v)]
    a,b = [np.nan_to_num(d[0]-d[1]-d[2]+d[3]) for d in (x,y)]
    ok = np.isfinite(x[0])
    assert np.array_equal(ok,np.isfinite(y[0]))
    return dict(dyn2=w[ok]@w[ok],circ2=v[ok]@v[ok],dot=w[ok]@v[ok],
                dyn_dyn=w@a,circ_circ=v@b,circ_dyn=v@a,dyn_circ=w@b)


def process(kic,split):
    row = DIRS[kic]
    quarters = load(kic,split)
    before = digest(manifest(kic,split))
    late = split=="late"
    s = Trajectory(kic,late)
    early_response = s.verify_early()
    coarse = Trajectory(kic,late,1.e-10)
    totals = {field:survey.Total() for field in FIELDS}
    ref = survey.Total()
    windows,calibration,quality = [],[],[]
    max_pos,max_weight,ncheck = 0.,0.,0
    for q in quarters:
        assert (q.t.min()>808.)==late
        w = s.profile(q.t)
        v = circular(q,row)
        output = SCR/f"beam_{kic}_{q.number:02d}.npz"
        np.savez_compressed(output,t=q.t,w=w)
        # Compare all direct/nonzero geometric weights with the looser
        # integration and add a systematic sample of the rest of the grid.
        select = (w>0)|(np.arange(len(w))%16==0)
        t = q.t[select,None]+survey.SUB
        pos = np.array(s.positions(t))
        approx = np.array(coarse.positions(t))
        delta = np.linalg.norm(pos-approx,axis=-1).max()
        max_pos = max(max_pos,float(delta))
        max_weight = max(max_weight,float(abs(coarse.profile(q.t[select])-w[select]).max()))
        ncheck += len(t)
        rot = survey.offsets(q)
        for field,total in totals.items():
            f,scale = survey.residual(q,field)
            c = terms(q,row,f)
            total.add(q,w,c,rot)
            if field!="PDCSAP_FLUX":
                continue
            if not late:
                ref.add(q,v,c,rot)
            windows.extend(groups(row,split,q.number,"dynamical",q.t,w,v,c))
            windows.extend(groups(row,split,q.number,"circular",q.t,v,w,c))
            calibration.append(visibility(q,row,f,w,v))
            med = np.nanmedian(q.fields[field][q.good])
            quality.append(dict(kic=kic,split=split,quarter=q.number,first_bkjd=q.t[0],last_bkjd=q.t[-1],
                 valid=int(q.good.sum()),median_pdc=med,scatter_ppm=scale/med*1.e6,
                 contrast=total.pieces[-1]["contrast"],direct=total.pieces[-1]["direct"],
                 first=total.pieces[-1]["first"],second=total.pieces[-1]["second"],both=total.pieces[-1]["both"],
                 weight2=total.pieces[-1]["weight2"],geometric_weight2=w@w,usable=total.pieces[-1]["usable"],
                 positive_samples=total.pieces[-1]["n"]))
    assert digest(manifest(kic,split))==before
    key = dict(kic=kic,source=row.source,receiver=row.receiver,split=split)
    stats = []
    for field,total in totals.items():
        score,_ = total.finish()
        score.update(**key,field=field,contrast=total.num[0],null_mean=np.divide(
              total.num[1:],np.sqrt(total.weight2[1:]),out=np.zeros(survey.NROT),where=total.weight2[1:]>0).mean())
        stats.append(score)
    primary = stats[0]
    primary["half_ok"] = checks(primary)
    primary["rank_ok"] = bool(primary["rank"]<=LIMIT) if late else None
    d = pd.DataFrame(windows)
    by = [d[d.geometry==g] for g in ("dynamical","circular")]
    nd,nc = by
    assert len(nd)==primary["episodes"]
    cal = pd.DataFrame(calibration).sum()
    assert abs(cal.dyn2-primary["weight2"])<1.e-6
    if not late:
        old,_ = ref.finish()
        published = pd.read_csv(RELAY/"predictions.csv").set_index("kic").loc[kic]
        for name,val in old.items():
            assert np.isclose(val,published[name],rtol=0.,atol=1.e-8),name
        assert np.isclose(cal.circ_dyn/cal.circ_circ,early_response,atol=1.e-9,rtol=0.)
    overlap = dict(**key,episodes_dynamical=len(nd),episodes_circular=len(nc),
         gained=int((~nd.shares_cadence).sum()),lost=int((~nc.shares_cadence).sum()),
         weight2_dynamical=cal.dyn2,weight2_circular=cal.circ2,
         gain=cal.dyn_dyn/cal.dyn2 if cal.dyn2>0 else None,
         direct_cosine=cal['dot']/np.sqrt(cal.dyn2*cal.circ2) if min(cal.dyn2,cal.circ2)>0 else None,
         circular_on_dynamical=cal.circ_dyn/cal.circ_circ if abs(cal.circ_circ)>1.e-10 else None,
         dynamical_on_circular=cal.dyn_circ/cal.dyn_dyn if abs(cal.dyn_dyn)>1.e-10 else None)
    verify = dict(**key,epoch=s.epoch,n_bodies=s.n,relative_energy_error=s.energy_error,
                  early_response=early_response,cadences_checked=ncheck,max_change_position_R=max_pos,
                  max_change_weight=max_weight,manifest_sha256=before)
    print(stamp(),split,row.source,"rank",primary["rank"],"z",round(primary["z"],3),
          "direct",round(primary["direct"],2),"positive",primary["positive"],"episodes",len(nd),
          "gained",overlap["gained"],"lost",overlap["lost"],flush=True)
    return dict(primary=[primary],diagnostics=stats[1:],quarters=quality,episodes=windows,
                overlap=[overlap],numerics=[verify])


def decisions(results):
    rows = []
    for kic,row in DIRS.items():
        e,l = [results[(kic,s)]["primary"][0] for s in SPLITS]
        decision = bool(e["half_ok"] and l["half_ok"] and l["rank_ok"])
        rows.append(dict(kic=kic,source=row.source,receiver=row.receiver,early_ok=e["half_ok"],
                         late_ok=l["half_ok"],late_rank=l["rank"],common_threshold=LIMIT,
                         rank_ok=l["rank_ok"],adjusted_rank=min(1.,14*l["rank"]),passes=decision))
    return pd.DataFrame(rows)


def serial(obj):
    if isinstance(obj,np.generic):
        return obj.item()
    raise TypeError(type(obj))


def run(watch):
    frozen = lock()
    ledger = SCR/"trial_inputs.json"
    if ledger.exists():
        assert json.loads(ledger.read_text())==frozen,"Inputs changed. Use a fresh scratch directory."
    else:
        ledger.write_text(json.dumps(frozen,indent=2)+"\n")
    results = {}
    todo = [(k,s) for s in SPLITS for k in DIRS]
    while todo:
        for kic,split in list(todo):
            if not manifest(kic,split).is_file():
                continue
            path = SCR/f"trial_{kic}_{split}.json"
            if not path.exists():
                result = process(kic,split)
                tmp = path.with_suffix(".part")
                tmp.write_text(json.dumps(result,allow_nan=False,default=serial))
                tmp.replace(path)
            data = json.loads(path.read_text())
            assert data["numerics"][0]["manifest_sha256"]==digest(manifest(kic,split))
            results[kic,split] = data
            todo.remove((kic,split))
            if split=="late" and data["primary"][0]["rank"]<=LIMIT:
                print("LATE RANK ALERT",kic,data["primary"][0],flush=True)
        if todo:
            if not watch:
                print("Waiting on",todo,flush=True)
                return
            time.sleep(45.)
    assert frozen==lock()
    for name in next(iter(results.values())):
        combined = pd.DataFrame([row for split in SPLITS for k in DIRS for row in results[k,split][name]])
        labels = [x for x in ("kic","source","receiver","split","field") if x in combined]
        write(combined[labels+[x for x in combined if x not in labels]],name+".csv")
    checked = decisions(results)
    write(checked,"decisions.csv")
    print(checked.to_string(index=False),flush=True)
    frozen["results"] = {name:digest(HERE/name) for name in
                         ["decisions.csv","primary.csv","diagnostics.csv","quarters.csv",
                          "episodes.csv","overlap.csv","numerics.csv"]}
    (HERE/"scores.json").write_text(json.dumps(frozen,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--watch",action="store_true")
    run(p.parse_args().watch)
