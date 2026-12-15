"""Compare published inclinations and orbital shapes without changing the windows."""
import numpy as np
import pandas as pd
from angular import intervals
from dynamics import R_SUN, rotate
from response import CAT, PRED, ROOT, Response, beam, write, values
from scenarios import FITS, phase, kepler

TILT = pd.read_csv(ROOT/"tilts.csv")
CHORD = pd.read_csv(ROOT/"chords.csv")
CATALOG = FITS.set_index(["pl_name","reference"])
C = 299792458.


def times(p):
    t = values(p.name)
    n = len(t)
    info = dict(koi=p.name,planet=p.kepler_name,n=n)
    if n:
        info.update(dict(median_error_min=t.error_min.median(),
                    median_abs_min=abs(t.clock_min).median(),p90_abs_min=abs(t.clock_min).quantile(.9),
                    min_bkjd=t.measured.min(),max_bkjd=t.measured.max()))
    return info


def options(r,p):
    """Emit A and B tracks, radii, and the sky roll of B relative to A."""
    t = r.t
    radii = [k.r_R for k in p]
    phi = [phase(t,k,False) for k in p]
    def sky(a,b,u):
        return np.stack((a*np.sin(u),b*np.cos(u),np.sqrt(a*a-b*b)*np.cos(u)),axis=-1)
    def common(bs,angles=None):
        return [sky(k.a_R,b,u) for k,b,u in zip(p,bs,phi if angles is None else angles)]
    def literature(ref):
        return [CATALOG.loc[(k.kepler_name,ref)] for k in p]
    impact = [k.koi_impact for k in p]
    yield "catalog",common(impact),radii,0.
    yield "interpolated_clocks",common(impact,[phase(t,k,True) for k in p]),radii,0.
    # First-order light travel across the orbits. Hold observed transit epochs
    # fixed, comparing events on the same distant wavefront.
    retarded = []
    for k,u in zip(p,phi):
        scale = np.sqrt(k.a_R**2-k.koi_impact**2)*R_SUN*k.koi_srad/C*2*np.pi/(86400*k.koi_period)
        x = u
        for _ in range(4):
            x = u+scale*(np.cos(x)-1)
        retarded.append(x)
    yield "light_time",common(impact,retarded),radii,0.
    for ref,slug in [("Q1-Q12 KOI Table","q12"),("Rowe et al. 2014","rowe2014"),
                     ("Ofir et al. 2025","ofir2025"),("Lissauer et al. 2013","lissauer2013"),
                     ("Gautier et al. 2012","gautier2012")]:
        if all((k.kepler_name,ref) in CATALOG.index for k in p):
            alt = literature(ref)
            bs = [v.pl_imppar for v in alt]
            if np.isfinite(bs).all():
                yield slug+"_impact",common(bs),radii,0.
                if slug=="q12":
                    alt_phase = [(t-(v.pl_tranmid-2454833))*2*np.pi/v.pl_orbper for v in alt]
                    yield slug+"_impact_clock",common(bs,alt_phase),radii,0.
    # Alternative fits in Judkovsky et al. Tables 1 and 2. First order in
    # inclination. Positive sky-normal x corresponds to negative projected y.
    sel = TILT[TILT.koi.isin([k.name for k in p])]
    for run,g in sel.groupby("run"):
        if len(g)!=2:
            continue
        keys = [k.name for k in p]
        fit = g.set_index("koi").loc[keys]
        c = CHORD[CHORD.run==run].set_index("koi").loc[keys]
        bs = [-v.b0-v.db_year*t/365.25 for v in c.itertuples()]
        roll = fit.Ix.iloc[1]-fit.Ix.iloc[0]
        yield f"judkovsky_run{run}_linear",common(bs),radii,roll
    if r.row.kic==6541920:
        lit = literature("Lissauer et al. 2013")
        # d then c. Osculating eccentricity vectors only. Do not extrapolate
        # osculating periods as if they were the observed mean periods.
        vec = [(-.003,.002),(.016,.020)]
        for direction in (0,1,-1):
            tracks = []
            for v,(ec,es),u in zip(lit,vec,phi):
                e = np.hypot(ec,es)*abs(direction)
                w = np.arctan2(direction*es,direction*ec)
                ci = v.pl_imppar*(1+direction*es)/(v.pl_ratdor*(1-e*e))
                tracks.append(np.stack(kepler(v.pl_ratdor,ci,u,e,w),axis=-1))
            yield f"lissauer2013_shape{direction}",tracks,[v.pl_ratror for v in lit],0.
    if r.row.kic==6850504:
        # Muller et al. Table 3. Each tuple contains a/R*, i, t0 (BKJD),
        # period and the radius ratio. Buchhave et al. Table 4 uses sqrt(e).
        mu = [(10.60,87.687,134.501962,3.69611590,.01805),
              (22.764,89.967,138.608470,10.85408479,.02878)]
        buch = [(v.pl_ratdor,v.pl_orbincl,v.pl_tranmid-2454833,v.pl_orbper,v.pl_ratror)
                for v in literature("Buchhave et al. 2016")]
        vec = [(.01,-.13),(.26,.29)]
        for slug,pars in (("muller2022",mu),("buchhave2016",buch)):
            for mode in ("circular","shared_density"):
                tracks = []
                for k,(a,i,t0,period,rad) in zip(p,pars):
                    axis = a if mode=="circular" else k.a_R
                    u = (t-t0)*2*np.pi/period
                    tracks.append(sky(axis,axis*np.cos(np.deg2rad(i)),u))
                yield slug+"_"+mode,tracks,[v[-1] for v in pars],0.
        for direction in (1,-1):
            tracks = []
            for (a,i,t0,period,rad),(x,y) in zip(buch,vec):
                e = x*x+y*y
                om = np.arctan2(direction*y,direction*x)
                u = (t-t0)*2*np.pi/period
                tracks.append(np.stack(kepler(a,np.cos(np.deg2rad(i)),u,e,om),axis=-1))
            yield f"buchhave2016_shape{direction}",tracks,[v[-1] for v in buch],0.
        bono = literature("Bonomo et al. 2023")
        assert all(v.pl_orbeccenlim==1 for v in bono)
        tracks = [sky(k.a_R,k.a_R*np.cos(np.deg2rad(v.pl_orbincl)),
                      (t-(v.pl_tranmid-2454833))*2*np.pi/v.pl_orbper) for k,v in zip(p,bono)]
        yield "bonomo2023_circular",tracks,radii,0.


def main():
    out,clocks = [],[]
    for row in PRED.itertuples():
        r = Response(row)
        planets = [CAT.loc[k] for k in (row.src,row.dst)]
        clocks.extend([times(p) for p in planets])
        for name,(a,b),(ra,rb),roll in options(r,planets):
            for sign in ([1] if name.startswith("judkovsky") else [1,-1]):
                receiver = rotate(b*np.array([1.,sign,1.]),np.deg2rad(roll))
                f = beam(a,receiver,ra,rb)
                summary = r.single(f)
                if name=="catalog" and sign==1:
                    assert abs(summary["response"]-1)<1.e-10
                edges,curves = intervals(a,receiver,ra,rb,r)
                half = (curves[:,1]>=.5)
                out.append(dict(kic=row.kic,source=row.source,receiver=row.receiver,model=name,
                           flip=sign,roll_deg=roll,events=row.episodes,
                           p_half_random_node=np.diff(edges)@half/(2*np.pi),
                           best_over_nodes=np.max(curves[:,1]),**summary))
    write(pd.DataFrame(out),"fit_sensitivity.csv")
    write(pd.DataFrame(clocks),"timing_coverage.csv")


if __name__=="__main__":
    main()
