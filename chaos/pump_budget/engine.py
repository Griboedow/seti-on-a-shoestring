"""Integrate signed work, positive supply and dissipation over complete pump cycles."""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"pump_window"))
from physics import GPU, D, W, matrix, initial, measure, radius

COUNT = 1024
DESIGNS = {"original": (1,1.,1.), "fast": (1,2.,1.5), "slow": (8,2.,1.5)}
FIELDS = ("net", "positive", "stiff", "stiff_plus", "link", "link_plus",
          "pump", "pump_plus", "cubic", "loss_x", "loss_y", "delta", "start",
          "balance", "coupling_balance", "end")


def pin(name):
    for path, digest in json.loads((HERE/(name+".json")).read_bytes()).items():
        b = (HERE/path).read_bytes()
        if not path.endswith((".npz",".png")):
            b = b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest() == digest, path


class Meter(GPU):
    def __init__(self):
        super().__init__()
        common = (HERE.parent/"pump_window"/"dynamics.cl").read_text().split("__kernel")[0]
        program = self.cl.Program(self.ctx, common+(HERE/"ledger.cl").read_text()).build(
            options=["-cl-std=CL1.2"])
        self.budget = self.cl.Kernel(program, "budget")
        self.trig = {}

    def evolve(self, z, pars, sign=0, rate=128):
        z = np.ascontiguousarray(z, dtype=np.float64)
        n = 4*pars[0]*rate
        key = n, rate
        if key not in self.trig:
            t = (1.5*W/rate)*np.arange(2*n+1)
            self.trig[key] = self.buf(np.column_stack((np.sin(t), np.cos(t))),
                                      self.cl.mem_flags.READ_ONLY)
        state = self.buf(z, self.cl.mem_flags.READ_WRITE)
        report = np.empty((len(z),len(FIELDS)))
        costs = self.cl.Buffer(self.ctx, self.cl.mem_flags.WRITE_ONLY, report.nbytes)
        m1,m2,m3,coeff = matrix(pars,sign)
        coeff[3] = (1+sign*.995*D/(4*pars[0]*W))**2-1
        self.budget(self.queue, (len(z),), None, state, self.trig[key], m1.tobytes(),
                    m2.tobytes(), m3.tobytes(), np.int32(n), np.float64(1/rate),
                    coeff.tobytes(), costs)
        q = np.empty_like(z)
        self.cl.enqueue_copy(self.queue, q, state, is_blocking=True)
        self.cl.enqueue_copy(self.queue, report, costs, is_blocking=True)
        assert np.isfinite(q).all() and np.isfinite(report).all()
        return q, report

    def sign_step(self, z, pars, signs, rate=128):
        out = np.empty_like(z)
        costs = np.empty((len(z),len(FIELDS)))
        for s in np.unique(signs):
            mask = signs == s
            out[mask], costs[mask] = self.evolve(z[mask], pars, int(s), rate)
        return out, costs


def residual(cost):
    scale = np.maximum(1.,np.maximum(cost[:,12],cost[:,1]))
    return np.max(abs(cost[:,13:15])/scale[:,None], axis=0)


def path(meter, pars, start, signs, paired=False):
    z = start
    angles, command, short = [], [], []
    total = np.zeros((len(z),len(FIELDS)))
    errors = []
    for s in signs:
        q1,w1 = meter.evolve(z,pars)
        q2,w2 = meter.sign_step(q1,pars,s)
        q3,w3 = meter.evolve(q2,pars)
        end,w4 = meter.evolve(q3,pars)
        costs = w1+w2+w3+w4
        total += costs
        for w in (w1,w2,w3,w4):
            errors.append(residual(w))
        if paired:
            _,free = meter.evolve(q1,pars)
            errors.append(residual(free))
            command.append(w2[:,:4]-free[:,:4])
        angle,_ = measure(z,q1,q3)
        angles.append(np.stack((angle,radius(z),radius(q1),radius(q3)),axis=1))
        short.append(costs.mean(axis=0))
        z = end
    stats = dict(costs=total/len(signs), by_packet=np.stack(short),
                 worst=np.max(errors, axis=0), end=z)
    if paired:
        stats.update(response=np.stack(angles), impulse=np.mean(command,axis=0))
    return stats


def validate(meter, z, pars, signs):
    a = z[::32]
    s = signs[::32]
    low,u = meter.sign_step(a,pars,s)
    high,v = meter.sign_step(a,pars,s,256)
    return dict(start=a, sign=s, end=low, work=u, fine_end=high, fine_work=v)


def simulate():
    pin("forecast")
    pin("model")
    meter = Meter()
    print(meter.device, flush=True)
    records = {}
    signs = 2*np.random.default_rng(70372).integers(2,size=(16,COUNT))-1
    repeat = np.broadcast_to(2*np.random.default_rng(70373).integers(2,size=COUNT)-1,(8,COUNT))
    for name,pars in DESIGNS.items():
        z = meter.run(initial(COUNT,70371),pars,cycles=64)
        records[name+"_initial"] = z
        test = validate(meter,z,pars,signs[0])
        parts = [("test",test), ("send",path(meter,pars,z,signs,True)),
                 ("idle",path(meter,pars,z,np.zeros_like(signs)))]
        if name == "fast":
            parts.append(("repeat",path(meter,pars,z,repeat,True)))
        for group, spec in parts:
            records.update({name+"_"+group+"_"+k:v for k,v in spec.items()})
            if "worst" in spec:
                print(name,group, "residual",spec["worst"], "work",spec["costs"].mean(axis=0)[:4],flush=True)
    path_out = HERE/"integrals.npz"
    if not path_out.exists():
        np.savez_compressed(path_out,**records)
    else:
        for k,v in np.load(path_out,allow_pickle=False).items():
            np.testing.assert_allclose(records[k],v,rtol=1e-8,atol=1e-9)


if __name__ == "__main__":
    simulate()
