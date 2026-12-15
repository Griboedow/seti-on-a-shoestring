"""Matched beam injections at the forecast and 64 preselected quarter rotations."""
import argparse
import json
import time
import numpy as np
import pandas as pd
from orbit import HERE,SCR,DIRS,SPLITS,LIMIT,load,terms,survey,weights,checks,write,digest,lock,manifest

AMPLITUDES = (0,30,100,300,1000)
REPEATS = 64


def simulate(row,split):
    marker = SCR/f"trial_{row.kic}_{split}.json"
    archived = json.loads(marker.read_text())
    assert archived["numerics"][0]["manifest_sha256"]==digest(manifest(row.kic,split))
    primary = archived["primary"][0]
    quarters = load(row.kic,split)
    grids = []
    for q in quarters:
        flux = q.fields["PDCSAP_FLUX"]
        scale = np.nanmedian(flux[q.good])*1.e-6
        grids.append((q,weights(q),survey.offsets(q),scale))
    out = []
    for repeat in range(REPEATS+1):
        inputs = [(q,np.roll(w,rot[repeat]),rot,scale) for q,w,rot,scale in grids]
        for amplitude in AMPLITUDES:
            total = survey.Total()
            for q,w,rot,scale in inputs:
                f,_ = survey.residual(q,extra=w*(amplitude*scale))
                total.add(q,w,terms(q,row,f),rot)
            stats,_ = total.finish()
            if repeat==amplitude==0:
                for k,v in stats.items():
                    assert np.isclose(v,primary[k],rtol=0.,atol=1.e-8),k
            raw = np.divide(total.num,np.sqrt(total.weight2),out=np.zeros_like(total.num),where=total.weight2>0)
            rank = (1+np.sum(raw[1:]>=raw[0]-1.e-10))/len(raw)
            z = (raw[0]-raw[1:].mean())/stats["null_sd"] if stats["null_sd"]>0 else np.nan
            if stats["eligible"]:
                assert rank==stats["rank"]
            out.append(dict(kic=row.kic,split=split,repeat=repeat,ppm=amplitude,
                  eligible=stats["eligible"],episodes=stats["episodes"],quarters=stats["quarters"],
                  positive=stats["positive"],weight2=stats["weight2"],score=stats["score"],
                  direct=stats["direct"],contrast=total.num[0],z_descriptive=z,rank_descriptive=rank,
                  half_ok=checks(stats),half_pass=bool(checks(stats) and
                           (split=="early" or stats["rank"]<=LIMIT))))
    return pd.DataFrame(out)


def summarize(data):
    results = []
    for kic,row in DIRS.items():
        d = data[(data.kic==kic)&(data.repeat!=0)]
        for amp in AMPLITUDES:
            group = d[d.ppm==amp]
            e,l = [group[group.split==s].sort_values("repeat").reset_index(drop=True) for s in SPLITS]
            assert np.array_equal(e.repeat,l.repeat) and len(l)==REPEATS
            visible = e.eligible&l.eligible
            detected = e.half_pass&l.half_pass
            assert np.all(~detected|visible)
            results.append(dict(kic=kic,source=row.source,receiver=row.receiver,ppm=amp,draws=REPEATS,
                     early_eligible=e.eligible.sum(),late_eligible=l.eligible.sum(),both_eligible=visible.sum(),
                     early_pass=e.half_pass.sum(),late_pass=l.half_pass.sum(),detected=detected.sum(),
                     recovered=detected.mean(),given_coverage=detected.sum()/visible.sum() if visible.any() else np.nan,
                     median_score_early=e.score.median(),median_score_late=l.score.median()))
    return pd.DataFrame(results)


def run(watch):
    signature = dict(inputs=lock(),script=digest(HERE/"inject.py"))
    path = SCR/"injection_inputs.json"
    if path.exists():
        assert json.loads(path.read_text())==signature
    else:
        path.write_text(json.dumps(signature,indent=2))
    parts = {}
    pending = [(k,s) for s in SPLITS for k in DIRS]
    while pending:
        for kic,split in list(pending):
            marker = SCR/f"trial_{kic}_{split}.json"
            if not (manifest(kic,split).is_file() and marker.is_file()):
                continue
            assert json.loads((SCR/"trial_inputs.json").read_text())==signature["inputs"]
            f = SCR/f"injections_{kic}_{split}.csv"
            if not f.exists():
                data = simulate(DIRS[kic],split)
                write(data,f)
                print("Injected",kic,split,len(data),"cases",flush=True)
            parts[kic,split] = pd.read_csv(f)
            pending.remove((kic,split))
        if pending:
            if not watch:
                print("Pending",pending,flush=True)
                return
            time.sleep(45.)
    all_cases = pd.concat([parts[k,split] for split in SPLITS for k in DIRS],ignore_index=True)
    truth = all_cases[all_cases.repeat==0].copy()
    pairs = truth.groupby(["kic","ppm"]).half_pass.transform("all")
    truth["both_pass"] = pairs
    write(truth,"injected.csv")
    summary = summarize(all_cases)
    write(summary,"sensitivity.csv")
    all_cases[all_cases.repeat!=0].to_csv(HERE/"shifted.csv.gz",lineterminator="\n",index=False,
           compression=dict(method="gzip",mtime=0),float_format="%.11g")
    print(summary[["source","ppm","both_eligible","detected","given_coverage"]].to_string(index=False),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--watch",action="store_true")
    run(p.parse_args().watch)
