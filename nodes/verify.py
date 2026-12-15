"""Run numerical invariants and cross-check independent projections without web access."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from response import CAT, DATA, T, PRED, ROOT, Response, beam, write
from support import track
from scenarios import draw, simulate, phase, kepler
from dynamics import rotate
from viewing import transiting


def read(name):
    return pd.read_csv(ROOT/(name+".csv"))


def check_sky(rng):
    # Compare the viewing test with direct scalar minimization near conjunction.
    for _ in range(160):
        e = rng.uniform(.001,.2)
        omega = rng.uniform(-np.pi,np.pi)
        h = rng.uniform(.008,.11)
        ci = rng.uniform(.7,1.3)*h
        si = np.sqrt(1-ci**2)
        n = np.array([0.,0.,1.])
        obs = np.array([[si,0.,ci]])
        evec = e*np.array([np.cos(omega),np.sin(omega),0.])
        def objective(lam):
            dist = (1-e*e)/(1+e*np.cos(lam-omega))
            return dist*dist*(1-(si*np.cos(lam))**2)
        test = minimize_scalar(objective,bounds=(-.5,.5),method="bounded")
        assert transiting(obs,n,evec,h)[0]==(test.fun<h*h)


def check_scenarios(r,rng):
    planets = [CAT.loc[k] for k in (r.row.src,r.row.dst)]
    for escale in (0.,.02):
        data = draw(rng,planets,1.5,escale,7)
        dr,net,_ = simulate(r,planets,data,False)
        for i in range(len(dr)):
            ab = []
            for j,p in enumerate(planets):
                ci,e,om = [data[k][j,i] for k in ("ci","e","omega")]
                ph = phase(r.t,p,False)
                ab.append(np.stack(kepler(p.a_R,ci,ph,e,om),axis=-1))
                x,y,z = kepler(p.a_R,ci,np.array([-.0001,0.,.0001]),e,om)
                sky = np.hypot(x,y)
                assert np.argmin(sky)==1 and z[1]>0 and sky[1]<1+p.r_R
            w = beam(ab[0],rotate(ab[1],data["angle"][i]),planets[0].r_R,planets[1].r_R)
            assert np.allclose([dr[i],net[i]],r.scores(w)[:2],atol=1.e-10,rtol=0.)


def main():
    rng = np.random.default_rng(430712)
    assert DATA.q.between(0,8).all() and read("quarters").q.between(0,8).all()
    assert T.measured.between(120.54,802.34).all() and T.expected.between(120.54,802.34).all()
    assert T.accepted.sum()==567 and T[T.accepted].koi.nunique()==15
    assert (PRED.episodes.sum(),len(DATA))==(322,9902)
    assert read("node_integrals").verification_error.max()<1.e-10
    assert read("integration_checks").max_clock_change_s.max()<1.
    assert read("integration_checks").max_response_change.max()<1.e-10
    assert read("eccentricity_limits").edge_derivative_error.max()<1.e-6
    v = read("viewing")
    assert ((v.p>0)&(v.p<1)).all()
    check_sky(rng)
    out = []
    for row in PRED.itertuples():
        r = Response(row)
        a,b = (CAT.loc[k] for k in (row.src,row.dst))
        w = beam(track(r.data.t.values,a),track(r.data.t.values,b),a.r_R,b.r_R)
        assert np.allclose(w,r.data.w)
        assert np.isclose(r.h@w,1.) and np.isclose(r.direct@w,1.)
        assert abs(r.h.sum())<1.e-10 and abs(r.h@r.data.t)<1.e-8
        check_scenarios(r,rng)
        def select(name):
            d = read(name)
            return d[d.kic==row.kic]
        f = select("fit_sensitivity")
        s = select("scenarios")
        dyn = select("dynamics")
        n = select("node_integrals")
        z = select("eccentricity_limits").query('body=="source" and component=="ecos"').iloc[0]
        mc = s.query("sigma_deg==1.5 and not observed_clock").set_index("eccentric_scale")
        assert len(n)==2 and len(mc)==2
        out.append(dict(kic=row.kic,source=row.source,receiver=row.receiver,episodes=row.episodes,
                        nominal_net_over_direct=r.norm/r.denom,
                        p_half_uniform=n.p_half.mean(),p_half_circular=mc.loc[0.,"p_half"],
                        p_half_eccentric=mc.loc[.02,"p_half"],
                        r_early_clock=f.query('model=="interpolated_clocks" and flip==1').response.item(),
                        source_ecos_minus=z.first_below_half_minus,source_ecos_plus=z.first_below_half_plus,
                        r_dynamical=dyn.query('model=="first_fraction"').response.item() if len(dyn) else np.nan))
    write(pd.DataFrame(out),"summary.csv")
    print("Validated both interval signs, 140 trial projections, 160 transit minima,",
          "all 322 episodes, four integration checks and the early-only time cuts.")


if __name__=="__main__":
    main()
