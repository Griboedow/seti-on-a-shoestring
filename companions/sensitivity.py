"""Conditional sensitivity using DR4 sky fields and actual visit sequences."""
from service import *
from wide import fetch_fields,geometry,acceptable,KMS_PER_AU_YR,ESCAPE
from epochs import curve,Search,harmonic,residual,NPHASE

MAG_BINS=[16.,17.,18.,19.,20.,21.]


def wide_sensitivity():
    stars=load("stellar.csv")
    f=fetch_fields(stars)
    pool={row["source_id"]:row for field in f.values() for row in field}
    for r in stars:
        pool.pop(r["source_id"],None)
    field=list(pool.values())
    g=np.array([num(r,"phot_g_mean_mag") for r in field])
    e=np.array([[num(r,k) for k in ("parallax_error","pmra_error","pmdec_error")] for r in field])
    ok=np.array([not yes(r["unreliable_astrometry"]) for r in field])&np.all(np.isfinite(e)&(e>0),axis=1)
    rng=np.random.default_rng(20261216)
    labels={r["code"]:r["role"] for r in load("matches.csv")}
    partial=[]
    for r in stars:
        if labels[r["code"]]!="target" or not acceptable(r):
            continue
        low,high=geometry(r)
        if low>=high:
            continue
        coverage=np.log(high/low)/np.log(20)
        plx=num(r,"parallax")
        se=np.array([num(r,k) for k in ("parallax_error","pmra_error","pmdec_error")])
        n=2000
        for mag in MAG_BINS:
            avail=np.flatnonzero(abs(g-mag)<.5)
            if not len(avail):
                continue
            j=rng.choice(avail,size=n,replace=True)
            test_err=np.sqrt(e[j]**2+se**2+.03**2)
            pf,pe,pn=(rng.normal(size=(n,3))*test_err).T
            usable=ok[j]&((plx+pf)>=5*e[j,0])
            sepau=np.exp(rng.uniform(np.log(low),np.log(high),n))
            speed=(ESCAPE/np.sqrt(2.))*np.sqrt(1.5/sepau)*plx/KMS_PER_AU_YR
            phi=rng.uniform(0,2*np.pi,n)
            pm=np.hypot(pe+speed*np.cos(phi),pn+speed*np.sin(phi))
            cut=ESCAPE*np.sqrt(3./sepau)*plx/KMS_PER_AU_YR+2*test_err[:,1:].max(axis=1)
            match=usable&(abs(pf)<=3*test_err[:,0])&(pm<cut)
            partial.append(dict(code=r["code"],g=mag,coverage=coverage,field_stars=len(avail),
                                draw_count=n,with_quality=usable.sum(),accepted=match.sum(),
                                fraction_in_annulus=match.mean(),fraction_full=coverage*match.mean()))
    save("wide_injections.csv",partial)
    d=pd.DataFrame(partial)
    fgk=d[d.code.str.startswith("C")]
    print(fgk.groupby("g").mean(numeric_only=True).to_string())
    print("annulus coverage",fgk.drop_duplicates("code").coverage.describe())


def orbit_sensitivity():
    inputs=[r for r in load("epoch_inputs.csv") if r["code"].endswith("_1") and int(r["visits"])]
    out=[]
    for rec in inputs:
        z=curve(rec["source_id"])
        s=Search(z)
        if not s.ok:
            continue
        rng=np.random.default_rng(int(rec["source_id"])+515)
        for period in (50.,185.,500.):
            for draw in range(3):
                inc=rng.uniform(-1,1)
                a,phi=rng.uniform(0,2*np.pi,2)
                rot=lambda ang:np.array([[np.cos(ang),-np.sin(ang)],[np.sin(ang),np.cos(ang)]])
                beta=(rot(phi)@np.diag([1.,inc])@rot(a)).reshape(4)
                signal=harmonic(z.t,z.x,period)@beta
                keep=lambda v,q:np.sum(residual(q,v)**2)/np.sum(v*v)
                for amp in (.1,.3,1.,3.):
                    result=s.evaluate(z.y+amp*signal,rng)
                    periods=abs(1/result["period"]-1/period)*np.ptp(z.t)
                    out.append(dict(code=rec["code"],period=period,draw=draw,amplitude=amp,cos_i=inc,
                                    retain_search=keep(signal[s.k],s.q),retain_valid=keep(signal[s.v],s.qv),
                                    best_period=result["period"],cycles_away=periods,close=int(periods<=1),
                                    improves=int(result["valid_gain"]>0),phase_p=result["phase_p"],
                                    flag=result["flag"],recovered=int(result["flag"] and periods<=1)))
        print("injected",rec["code"],len(out),flush=True)
    save("orbit_injections.csv",out)
    d=pd.DataFrame(out)
    agg=d.groupby(["period","amplitude"]).agg(n=("improves","size"),n_close=("close","sum"),
          n_improved=("improves","sum"),n_flag=("flag","sum"),n_recovered=("recovered","sum"),
          median_train_fraction=("retain_search","median"),median_valid_fraction=("retain_valid","median"),
          valid_fraction_p10=("retain_valid",lambda x:x.quantile(.10))).reset_index()
    agg.to_csv(ROOT/"recovery.csv",index=False)
    print(agg.to_string(index=False))


if __name__=="__main__":
    import sys
    if "wide" in sys.argv or len(sys.argv)==1:
        wide_sensitivity()
    if "orbit" in sys.argv or len(sys.argv)==1:
        orbit_sensitivity()
