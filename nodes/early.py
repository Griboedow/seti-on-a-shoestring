"""Three independent early Kepler-11 solutions from Migaszewski et al. (2012)."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from dynamics import System, align, R_SUN, beam
from response import CAT, PRED, ROOT, Response, write

AU = 149597870700.
GAUSSIAN = .01720209895
M_EARTH = 3.0034896e-6 # Solar units
EPOCH = 131.51128     # See the explicit 1000-day epoch diagnostic.
ELEMENTS = pd.read_csv(ROOT/"early_elements.csv")


def basis(inc,node,omega):
    """I toward Earth, J and K on sky. Ascending node crosses toward Earth."""
    co,so = np.cos(node),np.sin(node)
    ci,si = np.cos(inc),np.sin(inc)
    c,s = np.cos(omega)[:,None],np.sin(omega)[:,None]
    u = np.column_stack((np.zeros_like(inc),co,so))
    v = np.column_stack((si,-so*ci,co*ci))
    return c*u+s*v,-s*u+c*v


class Early(System):
    def __init__(self,slug,kind="canonical"):
        d = ELEMENTS[ELEMENTS.model==slug]
        self.labels = ["star"]+list(d.koi)
        self.n = len(self.labels)
        # Parent-model stellar radii from Tables 2 and 4. Use the survey
        # radius ratios for the two planets because Tables 5/6/9 omit radii.
        self.radius = (1.140 if slug=="IVa" else 1.161)*R_SUN
        self.fraction = 0.
        self.epoch = EPOCH
        self.mu = np.r_[.95,d.mass_earth.values*M_EARTH]*GAUSSIAN**2*(AU/self.radius)**3
        a = d.a_au.values*AU/self.radius
        e = d.e.values
        inc,node,omega,M = np.deg2rad(d[["i_deg","node_deg","omega_deg","M_deg"]].to_numpy().T)
        u,v = basis(inc,node,omega)
        E = M.copy()
        for _ in range(5):
            E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
        q0 = u*(a*(np.cos(E)-e))[:,None]+v*(a*np.sqrt(1-e*e)*np.sin(E))[:,None]
        mu = self.mu[0]+self.mu[1:] if kind!="star_only_split" else self.mu[0]
        speed = np.sqrt(mu/a)/(1-e*np.cos(E))
        v0 = -u*(speed*np.sin(E))[:,None]+v*(speed*np.sqrt(1-e*e)*np.cos(E))[:,None]
        # Canonical heliocentric coordinates and barycentric momenta.
        # Also bracket two ways to interpret the rounded orbital elements.
        if kind=="canonical":
            v0 *= (self.mu[0]/mu)[:,None]
        pos = np.vstack(([0.,0.,0.],q0))
        pos -= np.average(pos,weights=self.mu,axis=0)
        if kind=="astrocentric":
            vel = np.vstack(([0.,0.,0.],v0))
            vel -= np.average(vel,weights=self.mu,axis=0)
        else:
            vel = np.vstack((-self.mu[1:]@v0/self.mu[0],v0))
        self.normals = np.cross(u,v)
        init = np.stack((pos,vel),axis=0).ravel()
        self.sol = []
        for end in (118.,808.):
            res = solve_ivp(self.rhs,(self.epoch,end),init,method="DOP853",rtol=4.e-12,
                            atol=4.e-13,dense_output=True)
            assert res.success
            self.sol.append(res.sol)
        self.energy_error = max(abs(self.energy(s(s.ts[-1]))/self.energy(init)-1) for s in self.sol)


def phase_check(model,k,t0):
    """Phase offset in cycles using only the supplied osculating ellipse."""
    p = CAT.loc[k]
    q = ELEMENTS[(ELEMENTS.model==model)&(ELEMENTS.koi==k)].iloc[0]
    f = np.pi/2-np.deg2rad(q.omega_deg)
    E = np.arctan2(np.sqrt(1-q.e*q.e)*np.sin(f),q.e+np.cos(f))
    phase = (np.deg2rad(q.M_deg)-E+q.e*np.sin(E))/(2*np.pi)
    return (phase-(t0-p.koi_time0bk)/p.koi_period+.5)%1.-.5


def main():
    row = next(r for r in PRED.itertuples() if r.kic==6541920)
    r = Response(row)
    keys = [row.src,row.dst]
    ra,rb = [CAT.loc[k].r_R for k in keys]
    clocks,table,windows = [],[],r.windows()
    for model in ELEMENTS.model.unique():
        for variant in ["canonical","star_only_split","astrocentric"]:
            s = Early(model,variant)
            incl,node = np.degrees(s.geometry(*keys))
            times = [s.transits(k) for k in keys]
            for k,t in zip(keys,times):
                observed = abs(t.dynamical_offset_min)
                clocks.append(dict(model=model,variant=variant,koi=k,
                         phase_published=phase_check(model,k,EPOCH+1000),
                         phase_minus1000=phase_check(model,k,EPOCH),transits=len(t),
                         median_error_min=t.error_min.median(),median_b=t.dynamical_b.median(),
                         median_abs_min=observed.median(),median_abs_before640_min=observed[t.measured<640].median(),
                         median_abs_after640_min=observed[t.measured>=640].median()))
            for retime in [False,True]:
                pa,pb = [align(s,r.t,k,t if retime else None) for k,t in zip(keys,times)]
                f = beam(pa,pb,ra,rb)
                summary = r.single(f)
                table.append(dict(model=model,variant=variant,retime=retime,mutual_deg=incl,roll_deg=node,
                                  rel_energy_error=s.energy_error,**summary))
                if variant=="canonical":
                    windows[model+("_retimed" if retime else "")] = r.scores(f)[2]
                print(model,variant,retime,round(summary["response"],3),
                      [round(abs(t.dynamical_offset_min).median(),2) for t in times],flush=True)
    write(pd.DataFrame(clocks),"early_element_clocks.csv")
    write(pd.DataFrame(table),"early_solutions.csv")
    write(windows,"early_solution_windows.csv")


if __name__=="__main__":
    main()
