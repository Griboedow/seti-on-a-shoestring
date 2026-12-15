"""Independent circular-vector, support and white-noise checks, using no observed flux."""
from itertools import combinations
import json
import numpy as np
from geometry import ROOT,HOSTS,objects,survey,adjoint,combine,check_adjoint


def xyz(t,p):
    inc = np.arccos(p.koi_impact/p.a_R)
    v = (t-p.koi_time0bk)*(2*np.pi/p.koi_period)
    R = np.array([[1.,0.,0.],[0.,np.cos(inc),-np.sin(inc)],[0.,np.sin(inc),np.cos(inc)]])
    r = p.a_R*np.stack([np.sin(v),np.cos(v),np.zeros_like(v)],axis=1)
    return r@R.T


def vector_beam(x,y,r1,r2):
    dist = np.linalg.norm(y-x,axis=1)
    cosine = (y[:,2]-x[:,2])/dist
    transverse = np.linalg.norm((y-x)[:,:2],axis=1)
    clear = (np.linalg.norm(x[:,:2],axis=1)>1+r1)&(np.linalg.norm(y[:,:2],axis=1)>1+r2)
    return clear&(cosine>np.cos(np.pi/90))&(transverse>r2)


def main():
    rng = np.random.default_rng(2026121501)
    mismatches = total = events = simultaneous = 0
    worst_orbit = 0.
    for k in HOSTS:
        t = rng.uniform(125,800,size=256)
        flat = (t[:,None]+survey.SUB[None,:]).ravel()
        stars = objects(k)
        independent = [xyz(flat,p) for p in stars]
        calculated = [survey.orbit(t,p) for p in stars]
        for x,y in zip(independent,calculated):
            worst_orbit = max(worst_orbit,np.max(np.abs(x-np.stack(y[:3],axis=-1).reshape(-1,3))))
        for i,j in combinations(range(len(stars)),2):
            both = []
            for a,b in [(i,j),(j,i)]:
                active = vector_beam(independent[a],independent[b],stars[a].r_R,stars[b].r_R)
                actual = survey.visible(calculated[a],calculated[b],stars[b].r_R)
                mismatches += int(np.sum(np.abs(active.reshape(-1,9).mean(axis=1)-actual)>1e-10))
                events += int(active.sum())
                total += len(t)
                both.append(active)
            simultaneous += int(np.sum(both[0]&both[1]))
    assert mismatches==0 and simultaneous==0
    checks = 0
    noise_draws = []
    for _ in range(32):
        n = 1200
        t = 150+survey.CADENCE*(np.arange(n)+.003*np.cos(np.arange(n)*.002))
        valid = rng.random(n)>.12
        w = (rng.random(n)<.09)*rng.random(n)
        p,q = rng.uniform(1,10,2)
        h = adjoint(t,valid,w,p,q)
        x = rng.normal(size=n)
        x[~valid] = np.nan
        check_adjoint(t,x,w,h,p,q)
        aff = np.where(valid,.75*t+1.,np.nan)
        c,_ = survey.corners(t,aff,p,q)
        assert np.nanmax(np.abs(c[0]-c[1]-c[2]+c[3]))<1e-9
        noise = combine(h)
        if np.linalg.norm(noise)>1e-6:
            noise_draws.extend((rng.standard_normal((256,n))@noise/np.linalg.norm(noise)).tolist())
        checks += 1
    assert abs(np.std(noise_draws)-1)<.04
    out = dict(directional_cadences=total,illuminated_subsamples=events,
               max_coordinate_discrepancy=float(worst_orbit),
               visibility_mismatches=mismatches,simultaneous_opposite_subsamples=simultaneous,
               mask_tests=checks,white_noise_draws=len(noise_draws),
               measured_to_predicted_noise=float(np.std(noise_draws)))
    (ROOT/"checks.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    print(out)


if __name__=="__main__":
    main()
