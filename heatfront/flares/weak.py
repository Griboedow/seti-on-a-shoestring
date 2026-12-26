"""Use only small events to check the displacement inferred from strong ones."""
import numpy as np
import pandas as pd

from positions import load, fit


def project(point, start, end):
    direction = end-start
    delta = point-start
    return delta @ direction / (direction @ direction)


def run():
    rng = np.random.default_rng(413811)
    waves = pd.read_csv("double.csv").query("corrected and harmonic==2")
    bright = pd.read_csv("positions.csv")
    events = pd.read_csv("events.csv").query("main and lower_rise<=0.05")
    results = []
    for sector,df in events.groupby("sector"):
        time,data,center,_ = load(sector)
        wave = waves.query("sector==@sector")[["col","row"]].values[0]
        flare = bright.query("sector==@sector")[["col","row"]].values.mean(axis=0)
        for pre in (False,True):
            def measure(t,signal=None,point=None):
                return fit(time,data,center,t,pre=pre,full=True,add=None if signal is None else (signal,point))
            measured = [measure(t) for t in df.time]
            valid = [item for item in measured if item is not None]
            point = np.average([v[1] for v in valid],weights=[v[2] for v in valid],axis=0)
            a = project(point,wave,flare)
            row = dict(sector=sector,pre=pre,n=len(valid),col=point[0],row=point[1],projection=a,
                       perpendicular=np.linalg.norm(point-wave-a*(flare-wave)))
            quiet=[]
            for t in time[::30]:
                test=measure(t)
                if test is not None and np.max(np.abs(test[0]))<.02:
                    quiet.append(t)
            ids = rng.integers(len(quiet),size=(len(valid),10000))
            for tag,center0 in [("wave",wave),("flare",flare)]:
                num = np.zeros((10000,2))
                den = np.zeros((10000,1))
                for indices,(signal,_,_) in zip(ids,valid):
                    tests = [measure(t,signal,center0) for t in quiet]
                    positions = np.array([item[1] for item in tests])[indices]
                    weights = np.array([item[2] for item in tests])[indices,None]
                    num += weights*positions
                    den += weights
                simulated = project(num/den,wave,flare)
                row[tag+"_pass"] = int(np.sum(simulated>.5))
                row[tag+"_lo"],row[tag+"_hi"] = np.quantile(simulated,[.025,.975])
            results.append(row)
    result = pd.DataFrame(results)
    print(result.to_string(index=False))
    result.to_csv("weak.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    run()
