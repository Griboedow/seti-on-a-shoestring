"""Audit duplicate on-board times, simultaneous measurements and detector effects."""
import numpy as np
from astropy.io import fits
from scipy.stats import rankdata
from epochs import source_file
from fit import (SEED, DA, data, field_clean, solve, representative, rms, summarize,
                  plain, collapse, design, ROOT, TARGET, FIELD)


def overlap_controls(dat, da):
    a,b,i,j,x,y,xa,ya,xb,yb = dat
    tt = a["time"][i]-b["time"][j]
    both = a["valid"][i] & b["valid"][j]
    dt = a["clock"][i]-b["clock"][j]
    pix = a["pixel"][i]-b["pixel"][j]
    gate = a["gates"][i] == b["gates"][j]
    good = (a["used_by_agis_al"][i]>0)&(b["used_by_agis_al"][j]>0)
    # Use each member's exact pointing. Remove only an astrometric baseline from the reference.
    _, ra, ca = solve(xa,ya,da)
    cb, rb = plain(xb[:,:5],yb)
    true_a = design(a)[i] @ ca
    true_b = design(b)[j,:,:5] @ cb
    ea = a["y"][i]-true_a
    eb = b["y"][j]-true_b
    ea -= np.nanmedian(np.where(both,ea,np.nan),axis=1)[:,None]
    eb -= np.nanmedian(np.where(both,eb,np.nan),axis=1)[:,None]
    groups = a["groups"][i]
    rng = np.random.default_rng(SEED+1)
    weights = rng.exponential(size=(4096,a["groups"].max()+1))
    records = []
    def corr(test,z,h,group):
        x1 = z - z.mean()
        x2 = h - h.mean()
        w = np.stack([np.bincount(group, weights=p, minlength=weights.shape[1])
                      for p in (np.ones_like(x1), x1, x2, x1*x2, x1*x1, x2*x2)])
        n,v1,v2,c,u1,u2 = (w@weights.T)
        ref = (c-v1*v2/n)/np.sqrt((u1-v1*v1/n)*(u2-v2*v2/n))
        lo,hi = np.quantile(ref,[.025,.975])
        records.append(dict(test=test,n=len(z),groups=len(np.unique(group)),
                            target_rms=rms(z),field_rms=rms(h),difference_rms=rms(z-h),
                            r=np.corrcoef(z,h)[0,1],rank_r=np.corrcoef(rankdata(z),rankdata(h))[0,1],
                            r025=lo,r975=hi))
    for label,select in [("all",np.ones(len(i),bool)),("close_time",abs(dt)<.25),
                         ("longer_delay",abs(dt)>=.25),("close_pixels",abs(pix)<100),
                         ("far_pixels",abs(pix)>=100)]:
        corr("visits_"+label,ra[select],rb[select],groups[select])
    g = np.broadcast_to(groups[:,None],both.shape)
    for label,select in [("all",both),("both_used",both&good),("same_gate",both&gate),
                         ("different_gate",both&~gate),("same_gate_near",both&gate&(abs(pix[:,None])<100)),
                         ("drop_AF1",both&(np.arange(9)>0))]:
        corr("ccd_"+label,ea[select],eb[select],g[select])
    summarize("correlations.csv",records)
    paired = []
    for k in range(len(i)):
        m = both[k]
        paired.append(dict(target_transit=a["transit_id"][i[k]],field_transit=b["transit_id"][j[k]],
                           group=groups[k],row=a["row"][i[k]],fov=a["fov"][i[k]],
                           clock_offset_s=dt[k],ac_pixel_offset=pix[k],common_ccds=m.sum(),
                           median_abs_exposure_dt_s=np.median(abs(tt[k,m]))*1e-9,
                           same_gate=(gate[k]&m).sum(),target_residual_mas=ra[k],field_residual_mas=rb[k]))
    summarize("paired.csv",paired)
    print("Paired",len(i),both.sum(),np.quantile(abs(dt),[0,.5,1]),np.quantile(abs(pix),[0,.5,1]))
    for r in records:
        print(r["test"],r["n"],np.round([r["r"],r["r025"],r["r975"],r["rank_r"]],3))


def field_checks(dat):
    a,b,i,j,x,y,xa,ya,xb,yb = dat
    tests = []
    for label, use, med in [("all_mean",b["valid"],False),("all_median",b["valid"],True),
                             ("agis_mean",b["valid"] & (b["used_by_agis_al"]>0),False),
                             ("agis_median",b["valid"] & (b["used_by_agis_al"]>0),True)]:
        xx,yy = representative(b,use,med,orbital=False)
        valid = use.sum(1)>=5
        for match_only in [False, True]:
            mask=valid.copy()
            if match_only:
                mask &= np.isin(np.arange(len(xx)),j)
            dx,dy = xx[mask], yy[mask]
            f,r = plain(dx,dy)
            s = np.linalg.svd(f[-4:].reshape(2,2),compute_uv=False)
            tests.append(dict(test=label+("_matched" if match_only else ""),n=mask.sum(),
                              rms_5p_mas=rms(field_clean(dx,dy)),rms_9p_mas=rms(r),
                              major_mas=s[0],minor_mas=s[1]))
    summarize("field.csv",tests)
    out = []
    for source,d in [(TARGET,a),(FIELD,b)]:
        z = fits.getdata(source_file(source),1)
        clock = ((z["transit_id"]>>17)&0x000003FFFFFFFFFF)*.0002048
        step = np.diff(np.sort(clock))
        raw_rows = len(z)
        unique_ids = len(np.unique(z["transit_id"]))
        print(source,"raw",raw_rows,"unique",unique_ids,"minimum",step.min(),"intervals below 1 s",(step<1).sum())
        out.append(dict(source=source,raw_rows=raw_rows,unique_ids=unique_ids,
                        min_step_s=step.min(),subsecond_steps=(step<1).sum(),usable=len(d["clock"]),
                        groups=d["groups"].max()+1,valid_ccd=d["valid"].sum(),
                        used_ccd=(d["valid"] & (d["used_by_agis_al"]>0)).sum()))
    summarize("identifiers.csv",out)
    # Show all CCDs for the first field visit and both subsecond detections.
    xx,yy = collapse(b,b["valid"])
    f,r = plain(xx[:,:5],yy)
    early = design(b)[:,:,:5]@f
    k = np.where(np.diff(b["clock"])<1)[0]
    pick = np.unique(np.r_[0,k,k+1])
    out=[]
    order = np.array([np.flatnonzero(z["transit_id"]==tid)[0] for tid in b["transit_id"]])
    ipd_all = np.stack(z["ipd_error_al"])[order,1:]
    cal = np.sqrt(np.maximum(0.,b["err"]**2-ipd_all**2))
    for u in pick:
        row=np.flatnonzero(z["transit_id"]==b["transit_id"][u])[0]
        for c in np.flatnonzero(b["valid"][u]):
            err=b["err"][u,c]
            ipd=z["ipd_error_al"][row][c+1]
            sample = (b["valid"][:,c] & (b["gates"][:,c]==b["gates"][u,c]))
            sample[u] = False
            ref = cal[sample,c]
            out.append(dict(transit=b["transit_id"][u],AF=c+1,bjd_tdb=b["t"][u,c],pixel=b["pixel"][u],
                            clock_s=b["clock"][u],tcb_ns=z["obs_time_tcb"][row][c+1],
                            al_mas=b["y"][u,c],residual_5p_mas=b["y"][u,c]-early[u,c],
                            agis_used=bool(b["used_by_agis_al"][u,c]),error_mas=err,ipd_mas=ipd,
                            cal_excess_mas=cal[u,c],gate=int(b["gates"][u,c]),others=len(ref),
                            others_median_cal_mas=np.median(ref),others_max_cal_mas=np.max(ref)))
    import pandas as pd
    pd.DataFrame(out).to_csv(ROOT/"field_details.csv",index=False,float_format="%.16g",lineterminator="\n")
    print("Field and target angular distance",np.hypot((a["ra0"][0]-b["ra0"][0])*
          np.cos(np.deg2rad(a["dec0"][0])),a["dec0"][0]-b["dec0"][0])*3600)


if __name__=="__main__":
    d = data()
    overlap_controls(d, DA())
    field_checks(d)
