"""A new, much smaller command and a proportionally narrower native template."""
import json
import numpy as np
from archive import HERE, STAGES, seal, write, reduction
from measure import three, four, sensitivity, assess, table
from orientation import FINISH, cross, compare

NEXT = {"D":(3,50579,128,27*3600+16*60+44.125),
        "E":(3,56627,128,27*3600+28*60+40.125),
        "F":(3,62351,128,27*3600+40*60+.125)}
PLAN = ["orientation_lock.json", "repeat.md", "repeat.py"]
LAST = ["repeat_plan.json", "repeat_baseline.npz", "repeat_checks.json",
        "repeat_sky.csv", "repeat_sensitivity.csv", "repeat_injections.csv",
        "repeat_orientation.csv"] + [s+ext for s in NEXT for ext in (".npz", "_ranges.json")]


def narrow(r, den):
    # Only the two angle concentrations change scale. Retain the actual sign.
    shape, hemi = assess(r*(den/32))[:2]
    minority, agreement = assess(r)[2:4]
    ok = ((shape>=.35)&(hemi>=.4)&(minority>=.2)).all(axis=-1)&(agreement>=.8)&(r.shape[-1]>=24)
    return shape, hemi, minority, agreement, ok


def injected(stage, t, r, den):
    rng = np.random.default_rng([3507,list(NEXT).index(stage)])
    s = 2*rng.integers(2, size=(64,2,len(t)))-1
    amp = 4*np.pi/den
    shared = r+amp*s[:,:1]
    near = np.diff(t)==1
    shifted = np.stack((shared[:,0,:-1][:,near],shared[:,1,1:][:,near]),axis=1)
    tracks = dict(shared=shared, independent=r+amp*s, alternating=r[None]+amp*(1-2*(t%2)),
                  slip=shifted, jb_only=r+amp*s[:,:1]*np.array([[1],[0]]),
                  uniform=rng.uniform(-np.pi,np.pi,size=shared.shape))
    for f in (.5,.25,.1):
        tracks[f"fraction_{f}"] = r+np.angle(1-f+f*np.exp(1j*amp*s[:,:1]))
    for key, x in tracks.items():
        a,b,c,agree,ok = narrow(x,den)
        yield dict(stage=stage, divisor=den, model=key, packets=x.shape[-1], placements=len(ok),
                   passes=int(ok.sum()),shape=float(np.median(a.min(axis=1))),
                   hemisphere=float(np.median(b.min(axis=1))),minority=float(np.median(c.min(axis=1))),
                   agreement=float(np.median(agree))),ok


def evaluate(records, baseline):
    orientation, sky, accuracy, injections = [], [], [], []
    checks, pooled = {}, {}
    for stage, d in records.items():
        audit = list(compare(stage,d,baseline[stage]))
        orientation.extend(audit)
        orient = all(a["frames"]>=24 and a["opposite_deg"]<2 and a["same_deg"]>10
                     for a in audit if a["offset"]==0)
        t, r, controls, quality = three(d)
        keep, f, rev = four(d,t)
        checks[stage] = dict(**quality, four_valid=int(keep.sum()), orientation=orient)
        accuracy.extend(sensitivity(stage,-r,keep,-f))
        for den in (32,512):
            group = pooled.setdefault(str(den),{})
            for name, a in {"line":r, **controls, "reflected":rev}.items():
                u,v,w,agree,ok = narrow(-a,den)
                sky.append(dict(stage=stage, divisor=den, track=name, packets=a.shape[-1],
                                shape_jb=u[0], shape_wb=u[1], hemi_jb=v[0], hemi_wb=v[1],
                                minority_jb=w[0], minority_wb=w[1], agreement=agree,
                                shape_and_sign_pass=bool(ok)))
            for row, hit in injected(stage,t,-r,den):
                injections.append(row)
                k = row["model"]
                group[k] = group.get(k, True) & hit
    qualified = all(x["coverage"] and x["orientation"] for x in checks.values())
    checks["qualified"] = qualified
    checks["shared_tests"] = {}
    for den, group in pooled.items():
        good = {key:all(s["shape_and_sign_pass"] for s in sky
                        if s["track"]==key and s["divisor"]==int(den))
                for key in ("line","-90","90")}
        checks["shared_tests"][den] = dict(native=qualified and good["line"] and not good["-90"] and not good["90"],
                                            placements={k:int(v.sum()) for k,v in group.items()})
    return checks, orientation, sky, accuracy, injections


def run_repeat(online=False, raw=False):
    seal("orientation_lock.json",FINISH)
    seal("repeat_plan.json",PLAN,online)
    STAGES.update(NEXT)
    records = {s:reduction(s,325,online,raw) for s in NEXT}
    path = HERE/"repeat_baseline.npz"
    if online and not path.exists():
        np.savez_compressed(path,**{s:cross(s,d) for s,d in records.items()})
    with np.load(path) as a:
        baseline = dict(a)
    if raw:
        for s,d in records.items():
            np.testing.assert_array_equal(baseline[s],cross(s,d))
    checks, orient, sky, accuracy, injections = evaluate(records,baseline)
    if online:
        write("repeat_checks.json",checks)
    for name, rows in [("repeat_orientation.csv",orient), ("repeat_sky.csv",sky),
                       ("repeat_sensitivity.csv",accuracy), ("repeat_injections.csv",injections)]:
        table(name,rows,online)
    seal("repeat_lock.json",LAST,online)
    return records, checks


if __name__=="__main__":
    checks = run_repeat(online=True)[1]
    print(json.dumps(checks["shared_tests"],indent=2),checks["qualified"])
