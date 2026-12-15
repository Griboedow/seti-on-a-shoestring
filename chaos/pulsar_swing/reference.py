"""A reserved calibration row to audit the failed first switched observation."""
import numpy as np
from archive import Reader, compare, record, pin
from pilot import diode, PLAN, PILOT

CHECK = ["pilot_lock.json","diode_check.md","reference.py"]
REF = ["diode_plan.json","reference_ranges.json","reference.npz","reference.json"]


def test(x,end,valid):
    result,d = diode(x,end,valid)
    phase = result["phase"]
    use = d["channels"]
    p = ((np.arange(len(x))+.5)*64e-6*11.123-phase)%1
    high = (p>=.05)&(p<.45)
    low = (p>=.55)&(p<.95)
    z = np.median(x[:,:2,use if use.any() else valid].sum(axis=1),axis=1)
    first = np.arange(len(x))<len(x)//2
    a = [float(z[high&m].mean()-z[low&m].mean()) for m in (first,~first)]
    diff = z[high].mean()-z[low].mean()
    median = np.median(z[high])-np.median(z[low])
    result.update(halves=a,contrast=float(median/diff) if diff else None,
                  accepted=bool(result["qualified"] and min(a)>0 and median>=.5*diff))
    d["power"] = z
    return result,d


def run(online=False):
    pin("intake.json",PLAN)
    pin("pilot_lock.json",PILOT)
    pin("diode_plan.json",CHECK,online)
    cal = Reader("cal",online)
    result,d = test(*cal.read(100*8192,8192))
    cal.close("reference")
    print(result,flush=True)
    compare("reference.npz",d,online)
    record("reference.json",result,online)
    pin("reference_lock.json",REF,online)


if __name__=="__main__":
    run(online=True)
