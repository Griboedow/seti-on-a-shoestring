"""Synthetic alignments on actual Q0–8 time stamps and the frozen direction mask."""
import numpy as np
from geometry import survey, stable, Budget, bracket, adjoint

OFFSETS = (0.,.002,.01,.05,.25)
PPM = (30,100,300,1000)


def transit_state(t,p,count=9,seconds_per_radius=None):
    """Test denser exposure sampling or an arrival-time correction at both planets."""
    sub = survey.CADENCE*((np.arange(count)+.5)/count-.5)
    elapsed = t[:,None]+sub[None,:]-p.koi_time0bk
    omega = 2*np.pi/p.koi_period
    axis = np.sqrt(p.a_R**2-p.koi_impact**2)
    u = omega*elapsed
    if seconds_per_radius is not None:
        # Positive z shortens the travel time. The transit anchor already
        # contains the flight time at inferior conjunction.
        for _ in range(2):
            delay = axis*(np.cos(u)-1)*seconds_per_radius/86400
            u = omega*(elapsed+delay)
    x,y,z = p.a_R*np.sin(u),p.koi_impact*np.cos(u),axis*np.cos(u)
    return x,y,z,x*x+y*y>(1+p.r_R)**2


def nominal(t,a,b):
    return survey.visible(survey.orbit(t,a),survey.orbit(t,b),b.r_R)


def episode_draws(kic,a,b,data):
    active = np.concatenate([q.t[w>0] for q,w in data])
    assert len(active)>0 and np.all(np.diff(active)>0)
    episode = np.cumsum(np.r_[0,np.diff(active)>=.25])
    seed = int(stable(kic,a.kepoi_name,b.kepoi_name,"duty")[:16],16)
    rng = np.random.default_rng(seed)
    keep = (rng.random((4,episode[-1]+1))<.25)[:,episode]
    result = {}
    j = 0
    for q,w in data:
        mask = w>0
        n = mask.sum()
        x = np.zeros((4,len(w)))
        x[:,mask] = keep[:,j:j+n]*w[mask]
        j += n
        result[q.number] = x
    assert j==len(active)
    return result


def variants(q,a,b,w,draw,lo,hi,radius):
    """Yield the injected flux shape. The search always uses the same w."""
    t = q.t
    sa,sb = survey.orbit(t,a),survey.orbit(t,b)
    yield "none",np.zeros_like(w)
    yield "reference",w
    for x in PPM:
        yield f"ppm_{x}",w
    for theta in (.5,1.,4.):
        yield f"angle_{theta:g}",survey.visible(sa,sb,b.r_R,theta)
    yield "reverse",survey.visible(sb,sa,a.r_R)
    yield "impact_flip",survey.visible(sa,survey.orbit(t,b,sign=-1),b.r_R)
    shift = .15 if b.koi_impact<=.85 else -.15
    changed = b._replace(koi_impact=b.koi_impact+shift)
    yield "impact_0p15",survey.visible(sa,survey.orbit(t,changed),b.r_R)
    for angle in (2.,-2.):
        yield f"node_{angle:+g}",survey.visible(sa,survey.orbit(t,b,angle=angle),b.r_R)
    for name,offset in [("clock_10",10.),("clock_30",30.),
                        ("clock_ramp",30.*(t[:,None]-lo)/(hi-lo)),
                        ("ttv",30.*np.sin(2*np.pi*(t[:,None]-400)/150))]:
        yield name,survey.visible(sa,survey.orbit(t,b,time_error=offset/1440),b.r_R)
    sec = radius*6.957e8/299792458.
    yield "light_time",survey.visible(transit_state(t,a,9,sec),transit_state(t,b,9,sec),b.r_R)
    for i,d in enumerate(draw):
        yield f"duty_{i+1}",d
    u = 2*np.pi*(t-a.koi_time0bk)/a.koi_period
    v = 2*np.pi*(t-b.koi_time0bk)/b.koi_period
    yield "additive",(2+np.cos(u)+np.cos(v))/4
    yield "dense_45",survey.visible(transit_state(t,a,45),transit_state(t,b,45),b.r_R)


def detuned(a,b,epsilon):
    outer,inner = (a,b) if a.koi_period>b.koi_period else (b,a)
    n = max(2,round(outer.koi_period/inner.koi_period))
    p = (n+epsilon)*inner.koi_period
    ratio = p/outer.koi_period
    orbit = outer._replace(koi_period=p,koi_time0bk=400.-(400.-outer.koi_time0bk)*ratio,
                           a_R=outer.a_R*ratio**(2/3))
    return (orbit,inner) if outer is a else (inner,orbit)


def exact_signal(t,valid,w,a,b):
    """Evaluate the same valid signs at continuous orbital times, without interpolation."""
    ids = np.flatnonzero(valid&(w>0))
    if not len(ids):
        return 0.
    num = np.zeros(len(ids))
    count = np.zeros(len(ids))
    for dp in (-a.koi_period,a.koi_period):
        for dq in (-b.koi_period,b.koi_period):
            keep = np.logical_and.reduce([bracket(t,valid,ids,d)[0] for d in (dp,dq,dp+dq)])
            now = t[ids[keep]]
            num[keep] += w[ids[keep]]-nominal(now+dp,a,b)-nominal(now+dq,a,b)+nominal(now+dp+dq,a,b)
            count[keep] += 1
    return w[ids]@(num/np.maximum(count,1))


def integer_test(a,b,quarters):
    out = []
    for eps in OFFSETS:
        x,y = detuned(a,b,eps)
        budget = Budget(x,y)
        exact = 0.
        for q,valid in quarters:
            w = nominal(q.t,x,y)
            h = adjoint(q.t,valid,w,x.koi_period,y.koi_period)
            budget.add(q,valid,w,h)
            exact += exact_signal(q.t,valid,w,x,y)
        row = budget.record()
        row["offset_cycles"] = eps
        row["continuous_gain"] = exact/row["usable_w2"] if row["usable_w2"]>0 else np.nan
        out.append(row)
    return out
