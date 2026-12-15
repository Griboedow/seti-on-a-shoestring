"""Read-only bridge to the frozen survey and early orbit code."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
SCR.mkdir(exist_ok=True)
NODES = HERE.parent
RELAY = NODES.parent/"relay"
sys.dont_write_bytecode = True
sys.path[:0] = [str(NODES),str(RELAY),str(NODES.parent)]
from reproducibility.frozen_inputs import locked_sha256
import model as survey
from dynamics import System, STARS, R_EARTH, FITS, align
from response import PRED, CAT, Response, beam

assert Path(survey.__file__).resolve()==RELAY/"model.py"
HOSTS = PRED[PRED.kic.isin(STARS.kic)].copy()
assert set(HOSTS.kic)=={6541920,9020160,10130039,5792202}
DIRS = {p.kic:p for p in HOSTS.itertuples()}
KEY = dict(zip(STARS.kic,STARS.index))
END = 1620.
SPLITS = ("early","late")
LIMIT = .05/14


def write(data,path):
    path = HERE/path
    tmp = SCR/(path.name+".part")
    data.to_csv(tmp,index=False,lineterminator="\n",float_format="%.14g")
    tmp.replace(path)


def digest(path):
    return locked_sha256(path)


def lock():
    expected = json.loads((RELAY/"lock.json").read_text())
    for name,value in expected["inputs"].items():
        assert digest(RELAY/name)==value,name
    assert digest(RELAY/"predictions.csv")==expected["predictions"]
    data = {str(f.relative_to(NODES.parent).as_posix()):digest(f) for f in [
        *[RELAY/f for f in [*expected["inputs"],"predictions.csv"]],
        *[NODES/f for f in ["forecast.md","dynamics.py","states.csv","stars.csv","tilts.csv",
                             "quarters.csv","response.py","support.py","scenarios.py","sources.py",
                             "dynamics.csv","early_times.csv","orbit_fits.csv"]],
        *[HERE/f for f in ["plan.md","orbit.py","trial.py"]]]}
    data["nodes/support.csv.gz"] = hashlib.sha256((NODES/"support.csv.gz").read_bytes()).hexdigest()
    data["threshold"] = LIMIT
    return data


def manifest(kic,split):
    assert kic in DIRS and split in SPLITS
    return survey.SCR/str(kic)/(split+".json")


def load(kic,split):
    f = manifest(kic,split)
    assert f.is_file(),f.name
    data = json.loads(f.read_text())
    assert len(set(m["quarter"] for m in data))==len(data)
    for m in data:
        assert m["kic"]==kic and 0<=m["quarter"]<=17
        assert (m["quarter"]<9)==(split=="early")
    return survey.load(kic,split)


def radii(s,p):
    return [FITS.loc[k,"radius_Earth"]*R_EARTH/s.radius for k in (p.src,p.dst)]


class Trajectory(System):
    """Continue the exact earlier solution from BKJD 808 without resetting the orbit."""
    def __init__(self,kic,late,rtol=2.e-12):
        super().__init__(KEY[kic],rtol)
        self.kic = kic
        self.late = late
        self.row = DIRS[kic]
        self.ra,self.rb = radii(self,self.row)
        if late:
            state = self.sol[1](808.)
            fit = solve_ivp(self.rhs,(808.,END),state,method="DOP853",rtol=rtol,
                            atol=rtol/10,dense_output=True)
            assert fit.success
            self.after = fit.sol
            self.energy_error = max(self.energy_error,abs(self.energy(self.after(END))/self.energy(self.init)-1))

    def xyz(self,k,t):
        t = np.asarray(t)
        if np.max(t)<808.:
            return super().xyz(k,t)
        assert self.late and np.min(t)>=808. and np.max(t)<=END
        state = self.after(t.ravel()).reshape(2,self.n,3,-1)
        return (state[:,self.labels.index(k)]-state[:,0]).reshape(6,-1).T.reshape(t.shape+(6,))

    def positions(self,t):
        return [align(self,t,k) for k in (self.row.src,self.row.dst)]

    def profile(self,t):
        out = []
        for i in range(0,len(t),640):
            u = t[i:i+640,None]+survey.SUB
            out.append(beam(*self.positions(u),self.ra,self.rb))
        return np.concatenate(out)

    def verify_early(self):
        r = Response(self.row)
        w = beam(*self.positions(r.t),self.ra,self.rb)
        actual = r.single(w)
        ref = pd.read_csv(NODES/"dynamics.csv")
        ref = ref[(ref.kic==self.kic)&(ref.model=="first_fraction")].iloc[0]
        for name,val in actual.items():
            assert np.isclose(val,ref[name],atol=1.e-9,rtol=0.)
        return actual["response"]


def circular(q,row):
    a,b = (CAT.loc[k] for k in (row.src,row.dst))
    return survey.visible(survey.orbit(q.t,a),survey.orbit(q.t,b),b.r_R)


def terms(q,row,flux):
    keys = [row.src,row.dst]
    order = [k for k in survey.PLANETS[survey.PLANETS.kepid==row.kic].kepoi_name if k in keys]
    first,second = [CAT.loc[k].koi_period for k in order]
    c,_ = survey.corners(q.t,flux,first,second)
    return c if keys==order else c[[0,2,1,3]]


def weights(q):
    split = "early" if q.number<9 else "late"
    assert manifest(q.kic,split).is_file()
    f = SCR/f"beam_{q.kic}_{q.number:02d}.npz"
    with np.load(f) as data:
        assert np.array_equal(data["t"],q.t)
        return data["w"]


def checks(info):
    return bool(info["eligible"] and info["score"]>0 and info["direct"]>0 and info["positive"]>=4)
