"""Integrate arbitrarily oriented published system states through Kepler Q0–8."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from response import ROOT, PRED, CAT, Response, beam, write, values
from scenarios import kepler,phase

G = 6.674279896547770e-11   # Judkovsky et al. (2024), Table 6 note
DAY = 86400.
R_SUN = 695700000.
R_EARTH = 6371000.
STATE = pd.read_csv(ROOT/"states.csv")
STARS = pd.read_csv(ROOT/"stars.csv").set_index("host")
FITS = pd.read_csv(ROOT/"tilts.csv").query("adopted==1").set_index("koi")
STARTS = pd.read_csv(ROOT/"quarters.csv").groupby("kic").start.min()


class System:
    def __init__(self,host,rtol):
        s = STATE[STATE.host==host].sort_values("index")
        self.labels = ["star"]+list(s.koi)
        self.radius = STARS.loc[host,"radius"]*R_SUN
        # The published epoch is an integer. A common half-day discrepancy
        # arose in all eight transit clocks. Also test restoring the fractional
        # day of the first archived cadence without fitting it to the orbit.
        self.fraction = STARTS.loc[STARS.loc[host,"kic"]]%1.
        self.epoch = s.epoch.iloc[0]+self.fraction
        self.mu = G*DAY**2/self.radius**3*np.r_[s.Mstar.iloc[0],s.Mp]
        self.n = len(self.mu)
        pos = np.vstack((np.zeros((1,3)),s[["x","y","z"]].values/self.radius))
        vel = np.vstack((np.zeros((1,3)),s[["vx","vy","vz"]].values*DAY/self.radius))
        # Confirm both the coordinate origin and the mass convention.
        radii = np.linalg.norm(pos[1:],axis=-1)
        speed2 = np.sum(vel[1:]**2,axis=-1)
        axes = 1/(2/radii-speed2/(self.mu[0]+self.mu[1:]))
        self.axis_error = np.max(np.abs(axes*self.radius/s.a.to_numpy()-1))
        assert self.axis_error<1.e-10
        normals = np.cross(pos[1:],vel[1:])
        self.normals = normals/np.linalg.norm(normals,axis=-1)[:,None]
        self.axis = axes
        self.evec = np.cross(vel[1:],normals)/(self.mu[0]+self.mu[1:])[:,None]-pos[1:]/radii[:,None]
        # Uniform translation and boost to a barycentric frame.
        pos -= np.average(pos,weights=self.mu,axis=0)
        vel -= np.average(vel,weights=self.mu,axis=0)
        init = np.stack((pos,vel),axis=0).ravel()
        self.init = init
        self.sol = []
        for end in (118.,808.):
            res = solve_ivp(self.rhs,(self.epoch,end),init,method="DOP853",rtol=rtol,
                            atol=rtol/10,dense_output=True)
            assert res.success
            self.sol.append(res.sol)
        self.energy_error = max(abs(self.energy(s(s.ts[-1]))/self.energy(init)-1) for s in self.sol)

    def energy(self,flat):
        q,v = flat.reshape(2,self.n,3)
        i,j = np.triu_indices(self.n,k=1)
        return .5*np.sum(self.mu*np.sum(v*v,axis=1))-np.sum(
            self.mu[i]*self.mu[j]/np.linalg.norm(q[i]-q[j],axis=1))

    def rhs(self,t,flat):
        q,v = flat.reshape(2,self.n,3)
        d = q[None,:,:]-q[:,None,:]
        s = np.einsum("ijk,ijk->ij",d,d)
        np.fill_diagonal(s,np.inf)
        acc = np.einsum("ij,ijk,j->ik",s**-1.5,d,self.mu)
        return np.concatenate((v.ravel(),acc.ravel()))

    def geometry(self,a,b):
        n1,n2 = (self.normals[self.labels.index(k)-1] for k in (a,b))
        pa1,pa2 = (np.arctan2(-v[1],v[2]) for v in (n1,n2))
        return np.arccos(n1@n2),(pa2-pa1+np.pi)%(2*np.pi)-np.pi

    def elements(self,k):
        j = self.labels.index(k)-1
        normal = self.normals[j]
        angle = np.arctan2(-normal[1],normal[2])
        # Along the ascending node, then a quarter turn in the orbit plane.
        nx = np.cross([1.,0.,0.],normal)
        nx /= np.linalg.norm(nx)
        ny = np.cross(normal,nx)
        return dict(koi=k,a_R=self.axis[j],signed_cos=-normal[0],
                    node_angle_deg=np.degrees(angle),ecos=self.evec[j]@nx,esin=self.evec[j]@ny)

    def xyz(self,k,t):
        i = self.labels.index(k)
        t = np.asarray(t)
        x = t.ravel()
        assert np.min(x)>=118 and np.max(x)<808
        r = np.empty((len(x),6))
        for early,solution in enumerate(self.sol):
            select = (x<self.epoch) if early==0 else (x>=self.epoch)
            if not np.any(select):
                continue
            all_state = solution(x[select]).reshape(2,self.n,3,-1)
            r[select] = (all_state[:,i]-all_state[:,0]).reshape(6,-1).T
        return r.reshape(t.shape+(6,))

    def transits(self,k):
        v = values(k)
        times = []
        beta = []
        def slope(t):
            r = self.xyz(k,t)
            return r[1]*r[4]+r[2]*r[5]
        for t in v.linear:
            guess = brentq(slope,t-.32,t+.32,xtol=1.e-10)
            r = self.xyz(k,guess)
            times.append(guess)
            assert r[0]>0
            beta.append(np.hypot(*r[1:3]))
        v["dynamical"] = times
        v["integer_epoch"] = v.dynamical-self.fraction
        v["integer_offset_min"] = 1440*(v.measured-v.integer_epoch)
        v["dynamical_offset_min"] = 1440*(v.measured-v.dynamical)
        v["dynamical_b"] = beta
        return v


def align(src,time,k,warp=None):
    if warp is not None:
        time = time-np.interp(time,warp.measured,warp.dynamical_offset_min)/1440
    return src.xyz(k,time)[...,[1,2,0]]


def rotate(ab,dtheta):
    x,y,z = np.moveaxis(ab,-1,0)
    co,si = np.cos(dtheta),np.sin(dtheta)
    return np.stack((x*co-y*si,x*si+y*co,z),axis=-1)


def model(s,r):
    a,b = r.row.src,r.row.dst
    incl,node = s.geometry(a,b)
    ra,rb = (FITS.loc[k,"radius_Earth"]*R_EARTH/s.radius for k in (a,b))
    ta,tb = (s.transits(k) for k in (a,b))
    x,y = align(s,r.t,a),align(s,r.t,b)
    p,q = align(s,r.t,a,ta),align(s,r.t,b,tb)
    x0,y0 = align(s,r.t+s.fraction,a),align(s,r.t+s.fraction,b)
    # Two independent reference clocks. A pure noon shift and a median
    # estimate obtained only from the source planet's accepted transits.
    def shifted(offset):
        t = r.t+s.fraction-offset
        return beam(align(s,t,a),align(s,t,b),ra,rb)
    profiles = {"half_day":shifted(.5),
                "source_clock":shifted(ta.integer_offset_min.median()/1440),"integer_epoch":beam(x0,y0,ra,rb),
                "first_fraction":beam(x,y,ra,rb),"retimed":beam(p,q,ra,rb),
                "common_node":beam(x,rotate(y,-node),ra,rb),
                "survey_radii":beam(x,y,CAT.loc[a].r_R,CAT.loc[b].r_R)}
    # Factorial diagnostic with two fixed osculating ellipses and the same
    # transit clocks. Each intervention changes geometry without reintegration.
    for circular in (False,True):
        tracks = []
        for k in (a,b):
            elem = s.elements(k)
            ec,es = elem["ecos"],elem["esin"]
            u = phase(r.t,CAT.loc[k],True)
            e = 0. if circular else np.hypot(ec,es)
            pos = np.stack(kepler(elem["a_R"],elem["signed_cos"],u,e,np.arctan2(es,ec)),axis=-1)
            tracks.append(rotate(pos,np.deg2rad(elem["node_angle_deg"])))
        label = "fixed_circle" if circular else "fixed_ellipse"
        profiles[label] = beam(*tracks,ra,rb)
        profiles[label+"_aligned"] = beam(tracks[0],rotate(tracks[1],-node),ra,rb)
    return profiles,[ta,tb],np.degrees(incl),np.degrees(node),np.stack((x,y,p,q))


def main():
    out,windows,checks,clocks,offsets,elements = [],[],[],[],[],[]
    for row in PRED.itertuples():
        host = int(float(row.src[1:]))
        if host not in STARS.index:
            continue
        r = Response(row)
        a,b = row.src,row.dst
        trial = System(host,1.e-10)
        refined = System(host,2.e-12)
        coarse,c0,_,_,grid0 = model(trial,r)
        profiles,c1,inc,node,grid = model(refined,r)
        timing = pd.concat(c1)
        elements.extend(refined.elements(k) for k in (a,b))
        clocks.append(timing)
        for t,other in (c1,c1[::-1]):
            offset = t.integer_offset_min
            offsets.append(dict(kic=row.kic,koi=t.koi.iloc[0],source=t.koi.iloc[0]==row.src,n=len(t),
                    measured_error_min=t.error_min.median(),catalog_mad_min=abs(t.clock_min).median(),
                    offset_min=offset.median(),offset_from_other_min=other.integer_offset_min.median(),
                    first_fraction_min=refined.fraction*1440,
                    raw_abs_min=abs(offset).median(),noon_abs_min=abs(offset-720).median(),
                    first_abs_min=abs(t.dynamical_offset_min).median(),
                    other_planet_abs_min=abs(offset-other.integer_offset_min.median()).median()))
        checks.append(dict(kic=row.kic,bodies=refined.n,relative_axis_error=refined.axis_error,
                 rel_energy_error=refined.energy_error,maximum_position_change_R=np.max(abs(grid-grid0)),
                 max_clock_change_s=np.max(abs(pd.concat(c0).dynamical-timing.dynamical))*DAY,
                 max_response_change=max(abs(r.h@(coarse[k]-profiles[k])) for k in profiles)))
        w = r.windows()
        for name,f in profiles.items():
            w[name] = r.scores(f)[2]
            info = dict(kic=row.kic,source=row.source,receiver=row.receiver,model=name,
                        incl_deg=inc,relative_roll_deg=node,events=row.episodes,
                        corrected_epoch=refined.epoch,fraction_days=refined.fraction,
                        transit_count=len(timing),
                        catalog_median_min=np.median(abs(timing.clock_min)),
                        integer_median_min=np.median(abs(timing.integer_offset_min)),
                        dynamical_median_min=np.median(abs(timing.dynamical_offset_min)),
                        timing_error_min=np.median(timing.error_min),**r.single(f))
            out.append(info)
            print(row.source,row.receiver,name,np.round([inc,node,info["direct"],info["response"],
                  info["catalog_median_min"],info["dynamical_median_min"]],4),flush=True)
        windows.append(w)
    write(pd.DataFrame(out),"dynamics.csv")
    write(pd.concat(windows),"dynamical_windows.csv")
    write(pd.concat(clocks),"dynamical_times.csv")
    write(pd.DataFrame(checks),"integration_checks.csv")
    write(pd.DataFrame(offsets),"epoch_checks.csv")
    write(pd.DataFrame(elements),"elements.csv")


if __name__=="__main__":
    main()
