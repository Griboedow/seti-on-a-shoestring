"""Score every scheduled action and account for complete four-return intervals."""
import json
import numpy as np
from scipy.special import rel_entr
from engine import HERE, pin, COUNT, FIELDS, DESIGNS
from physics import SIGMA, probability, D, W


def channel(c, work, length):
    c = np.array(c)
    assert c.shape == (2,3) and np.all(c >= -1e-14)
    np.testing.assert_allclose(c.sum(axis=1),1.,atol=1e-12)
    info = float(rel_entr(c,c.mean(axis=0)).sum()/2/np.log(2.))
    return dict(correct=(c[0,0]+c[1,2])/2, coverage=1-c[:,1].mean(), rows=c.tolist(),
                information=info, bit_rate=info/length, length=length,
                net_per_input=work[0], positive_per_input=work[1],
                bits_per_net=info/work[0], bits_per_positive=info/work[1],
                net_power=work[0]/length, positive_power=work[1]/length)


def outcomes(r, signs):
    assert r.shape == (*signs.shape,4)
    present = (r[...,1:]>=.1).all(axis=-1)
    p = probability(r[...,0], np.sqrt(14)*SIGMA)
    return np.stack((present*(1-p),~present,present*p),axis=-1)


def majority(out):
    n,m,_ = out.shape
    p = np.ones((m,1))
    for step in out:
        q = np.zeros((m,p.shape[1]+2))
        for j in range(3):
            q[:,j:j+p.shape[1]] += p*step[:,j,None]
        p = q
    v = p[:,n+1:].sum(axis=1)+p[:,n]*.5
    return np.stack((1-v,np.zeros(m),v),axis=1)


def summarize(a):
    return dict(mean=float(a.mean()), se=float(a.std(ddof=1)/np.sqrt(len(a))),
                p05=float(np.percentile(a,5)), p95=float(np.percentile(a,95)))


def energy(z):
    return (z**2 @ np.array([1.,1.,4.,4.]))


def report(b):
    summary = {}
    signs = 2*np.random.default_rng(70372).integers(2,size=(16,COUNT))-1
    repeat = 2*np.random.default_rng(70373).integers(2,size=COUNT)-1
    for name,pars in DESIGNS.items():
        get = lambda k:b[name+"_"+k]
        d = summary[name] = {}
        z = get("initial")
        assert z.shape == (COUNT,4)
        np.testing.assert_array_equal(get("test_start"),z[::32])
        np.testing.assert_array_equal(get("test_sign"),signs[0,::32])
        low,high = get("test_work"),get("test_fine_work")
        norm = np.maximum(1.,low[:,1])
        d["refinement"] = (abs(low-high)/norm[:,None]).max(axis=0).tolist()
        assert max(d["refinement"]) < .001
        for scheme in (("send","idle","repeat") if name=="fast" else ("send","idle")):
            prefix = scheme+"_"
            costs = get(prefix+"costs")
            v = costs.mean(axis=0)
            rows = get(prefix+"by_packet")
            np.testing.assert_allclose(v,rows.mean(axis=0),atol=1e-11)
            assert np.all(costs[:,[1,3,5,7,8,9,10]]>=-1e-12)
            np.testing.assert_allclose(costs[:,0],costs[:,[2,4,6]].sum(axis=1),atol=1e-10)
            np.testing.assert_allclose(costs[:,1],costs[:,[3,5,7]].sum(axis=1),atol=1e-10)
            np.testing.assert_allclose(costs[:,0]-costs[:,8:12].sum(axis=1),costs[:,13],atol=1e-10)
            np.testing.assert_allclose(costs[:,11]*len(rows),energy(get(prefix+"end"))-energy(z),atol=2e-10)
            worst = get(prefix+"worst")
            assert worst.max() < .0001
            q = d[scheme] = dict(work=dict(zip(FIELDS,v.tolist())), residual=worst.tolist(),
                                 switch_fraction=v[3]/v[1])
            if scheme == "idle":
                assert np.all(costs[:,2:4]==0)
                continue
            more = get(prefix+"impulse")
            q["same_start_change"] = {field:summarize(a) for field,a in zip(FIELDS[:4],more.T)}
            if scheme == "repeat":
                bits = repeat
                h = majority(outcomes(get(prefix+"response"), np.broadcast_to(bits,(8,COUNT))))
                length = 8
            else:
                bits = signs
                h = outcomes(get(prefix+"response"),bits)
                length = 1
            q["channel"] = channel([h[bits==s].mean(axis=0) for s in (-1,1)],v*length,64*pars[0]*length)
        send, idle = get("send_costs"), get("idle_costs")
        d["paired_change"] = {k:summarize(send[:,j]-idle[:,j]) for j,k in enumerate(FIELDS[:2])}
        d["relative_change"] = send[:,0].mean()/idle[:,0].mean()-1
        phase = W*np.arange(65536)/65536
        r = 1+.995*D*np.array([-1.,1.])[:,None]/(4*pars[0]*W)
        t = .995*D*np.array([-1.,1.])[:,None]
        new = (np.cos(t)*np.cos(phase)-np.sin(t)/r*np.sin(phase)
               +1j*(np.sin(t)*r*np.cos(phase)+np.cos(t)*np.sin(phase)))
        theta = np.angle(new*np.exp(-1j*phase))
        p = probability(2*np.sign(t)*theta,np.sqrt(14)*SIGMA).mean(axis=1)
        d["passive_accuracy"] = p.tolist()
    fast,slow = [summary[k]["send"]["channel"] for k in ("fast","slow")]
    rep = summary["fast"]["repeat"]["channel"]
    summary["ratios"] = dict(net_slow_fast=slow["net_per_input"]/fast["net_per_input"],
                             power_slow_fast=slow["net_power"]/fast["net_power"],
                             rate_fast_slow=fast["bit_rate"]/slow["bit_rate"],
                             repeat_cost=rep["positive_per_input"]/slow["positive_per_input"])
    return summary


if __name__ == "__main__":
    pin("model")
    pin("forecast")
    with np.load(HERE/"integrals.npz",allow_pickle=False) as b:
        d = report(b)
    path = HERE/"summary.json"
    if not path.exists():
        path.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    for name in DESIGNS:
        print(name,d[name]["send"]["channel"],d[name]["relative_change"])
    print("repeat",d["fast"]["repeat"]["channel"],d["ratios"])
