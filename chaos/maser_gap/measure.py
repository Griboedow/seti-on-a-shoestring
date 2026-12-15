"""Station phase accuracy, native templates and paired software commands."""
import csv
import json
import numpy as np
from archive import HERE, PLAN, PILOT, OFFSETS, seal, write, reduction, choose

STAGES = ("A", "B", "C")
IMPLEMENTATION = ["pilot_lock.json", "measure.py"]
OUTPUT = ["implementation.json", "checks.json", "sky.csv", "sensitivity.csv",
          "injections.csv"] + [s+ext for s in STAGES for ext in (".npz", "_ranges.json")]
D = np.pi/32


def rms(z):
    return float(np.sqrt(np.mean(abs(z)**2))) if z.size else 0.


def three(d):
    # Index the three authorized positions before reading any flag or statistic.
    i = 4*np.arange(32)[:, None]+np.array([0,1,3])
    z = d["products"][i]
    rl = z[...,2]
    valid = d["valid"][i] & (abs(rl)>0)
    good = valid[:,:,:,0].all(axis=(1,2))
    t = np.flatnonzero(good)
    line = rl[good,:,:,0]
    v = np.angle(line)
    r = (2*v[:,0]-3*v[:,1]+v[:,2]).T
    quality = {}
    power_ok = True
    for a, name in enumerate(("JB","WB")):
        x = z[good,:,a,0]
        ref = rl[good,:,a,1:][valid[good,:,a,1:]]
        level, noise = rms(x[:, :, 2]), rms(ref)
        ratio = (level/noise) if noise else 0.
        power_ok &= ratio >= 5
        norm = np.zeros(2) if not len(t) else x[:,:,:2].real.mean(axis=(0,1))
        corr = abs(x[:,:,2].mean())/np.sqrt(np.prod(norm)) if min(norm)>0 else 0.
        quality[name] = dict(line_rms=level, comparison_rms=noise, contrast=ratio,
                             comparison_count=ref.size, coherent_ratio=float(corr),
                             conjugate_error=rms(x[:,:,2]-x[:,:,3].conj())/level if level else None,
                             rms_deg=rms(np.rad2deg(np.angle(np.exp(1j*r[a])))))
    compare = {}
    for offset in (-90, 90):
        j = int(np.flatnonzero(OFFSETS==offset)[0])
        ok = good & valid[:,:,:,j].all(axis=(1,2))
        w = np.angle(rl[ok,:,:,j])
        compare[str(offset)] = (2*w[:,0]-3*w[:,1]+w[:,2]).T
    quality.update(valid=t.tolist(), coverage=bool(len(t)>=24 and power_ok),
                   differential_rms_deg=rms(np.rad2deg(np.angle(np.exp(1j*(r[0]-r[1]))))))
    return t, r, compare, quality


def four(d, t):
    ix = 4*t[:,None]+np.arange(4)
    z = d["products"][ix,: ,0,2]
    keep = (d["valid"][ix,:,0] & (abs(z)>0)).all(axis=(1,2))
    p = np.angle(z[keep])
    return keep, (p[:,0]-p[:,1]-p[:,2]+p[:,3]).T, (p[:,0]-3*p[:,2]+2*p[:,3]).T


def assess(r):
    # Accept both one track [station, frame] and a set of placements.
    if r.shape[-1]==0:
        zeros = np.zeros(r.shape[:-1])
        return zeros, zeros, zeros, zeros[...,0], zeros[...,0].astype(bool)
    positive = np.sin(r)>=0
    shape = (-np.cos(8*r)).mean(axis=-1)
    hemi = np.cos(2*r).mean(axis=-1)
    minority = np.minimum(positive.mean(axis=-1), (~positive).mean(axis=-1))
    agree = (positive[...,0,:]==positive[...,1,:]).mean(axis=-1)
    passed = ((shape>=.35)&(hemi>=.4)&(minority>=.2)).all(axis=-1)&(agree>=.8)&(r.shape[-1]>=24)
    return shape, hemi, minority, agree, passed


def sky_row(stage, name, r):
    u,v,w,a,b = assess(r)
    return dict(stage=stage, track=name, packets=r.shape[-1], shape_jb=u[0], shape_wb=u[1],
                hemi_jb=v[0], hemi_wb=v[1], minority_jb=w[0], minority_wb=w[1],
                agreement=a, shape_and_sign_pass=bool(b))


def trial(stage, label, r, den, response):
    signs = np.array([1,-1])[:,None,None]
    answer = np.sin(r+signs*response)>=0
    correct = answer==(signs>0)
    joint = correct.all(axis=1)
    count = int(joint.sum())
    return dict(stage=stage, divisor=den, model=label, packets=r.shape[-1], tests=joint.size,
                jb=int(correct[:,0].sum()), wb=int(correct[:,1].sum()),
                agree=int((answer[:,0]==answer[:,1]).sum()), joint=count,
                both_inputs=int(joint.all(axis=0).sum()),
                accuracy=count/joint.size if joint.size else None, paid=count/64)


def sensitivity(stage, r, keep, f):
    for den in (32,64,128,256,512):
        d = np.pi/den
        yield trial(stage, "negative", r, den, 4*d)
        yield trial(stage, "passive", -r, den, 2*d)
        yield trial(stage, "twice_passive", -r, den, 4*d)
        yield trial(stage, "complete_subset", r[:,keep], den, 4*d)
        yield trial(stage, "reversal", f, den, 2*d)
        for frac in (.5,.25,.1):
            shift = np.angle((1-frac)+frac*np.exp(4j*d))
            yield trial(stage, f"fraction_{frac}", r, den, shift)


def placements(stage, t, r):
    gen = np.random.default_rng([3506,STAGES.index(stage)])
    s = 2*gen.integers(2, size=(64,2,len(t)))-1
    common = r+4*D*s[:,:1]
    across = np.diff(t)==1
    offset = np.stack((common[:,0,:-1][:,across], common[:,1,1:][:,across]),axis=1)
    rows = dict(shared=common, independent=r+4*D*s, jb_only=r+4*D*s[:,:1]*np.array([[1],[0]]),
                alternating=r[None]+4*D*(1-2*(t%2)), slip=offset,
                uniform=gen.uniform(-np.pi,np.pi,size=common.shape))
    for frac in (.5,.25,.1):
        rows[f"fraction_{frac}"] = r+np.angle(1-frac+frac*np.exp(4j*D*s[:,:1]))
    for name, a in rows.items():
        shape, hemi, minority, agree, win = assess(a)
        yield dict(stage=stage, model=name, packets=a.shape[-1], placements=len(win),
                   passes=int(win.sum()), shape=float(np.median(shape.min(axis=-1))),
                   hemisphere=float(np.median(hemi.min(axis=-1))),
                   minority=float(np.median(minority.min(axis=-1))),
                   agreement=float(np.median(agree))), win


def score(records):
    sky, accuracy, injections = [], [], []
    outputs, joint = {}, {}
    for stage in STAGES:
        d = records[stage]
        t, r, compare, quality = three(d)
        keep, f, rev = four(d, t)
        quality["four_valid"] = int(keep.sum())
        outputs[stage] = quality
        for label, x in {"line":r, **compare, "reflected":rev}.items():
            sky.append(sky_row(stage, label, x))
        accuracy.extend(sensitivity(stage, r, keep, f))
        for row, passed in placements(stage, t, r):
            key = row["model"]
            injections.append(row)
            joint[key] = joint.get(key, True) & passed
    outputs["all_stages"] = {key:int(passed.sum()) for key, passed in joint.items()}
    def all_pass(track):
        return all(s["shape_and_sign_pass"] for s in sky if s["track"]==track)
    outputs["native"] = (all(outputs[s]["coverage"] for s in STAGES) and all_pass("line")
                         and not any(all_pass(z) for z in ("-90","90")))
    return outputs, sky, accuracy, injections


def table(name, rows, online):
    path = HERE/name
    if online and not path.exists():
        with path.open("w", newline="") as fp:
            wr = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    with path.open() as fp:
        for x,y in zip(csv.DictReader(fp), rows, strict=True):
            assert list(x)==list(y)
            for k,v in y.items():
                if isinstance(v,(float,np.floating)):
                    np.testing.assert_allclose(float(x[k]), v, rtol=1e-10, atol=1e-10)
                else:
                    assert x[k]==("" if v is None else str(v))


def run(online=False, raw=False):
    seal("plan.json", PLAN)
    seal("pilot_lock.json", PILOT)
    pilot = choose(reduction("pilot",raw=raw))
    lock = json.loads((HERE/"feature.json").read_text())
    np.testing.assert_allclose(pilot.pop("rho"),lock.pop("rho"))
    assert pilot==lock and pilot["eligible"]
    seal("implementation.json", IMPLEMENTATION, online)
    records = {s:reduction(s,pilot["center"],online,raw) for s in STAGES}
    checks, sky, accuracy, injected = score(records)
    if online:
        write("checks.json", checks)
    for name, data in [("sky.csv",sky), ("sensitivity.csv",accuracy), ("injections.csv",injected)]:
        table(name, data, online)
    seal("results_lock.json", OUTPUT, online)
    return records, checks


if __name__ == "__main__":
    print(json.dumps(run(online=True)[1],indent=2))
