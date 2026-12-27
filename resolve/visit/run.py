"""Reproduce aperture, field, profile-pipeline and injected contrasts from compact tables."""
import sys
import numpy as np
import pandas as pd
from download import ROOT, PROJECT, frames

sys.dont_write_bytecode = True
sys.path.insert(0,str(PROJECT / "resolve/detector"))
from model import calibrate

PAIR = ["63976a","63980a"]
F, V = frames()
IDS = V.scan_id.tolist()
FIRST, SECOND = (IDS.index(scan) for scan in PAIR)
PEAK = pd.read_csv(PROJECT / "epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").combined_W2.item()
ANGLE = 2*np.pi*(V.phase.values-PEAK)
X = np.column_stack((np.ones(len(V)),np.cos(ANGLE),np.sin(ANGLE),
                     np.cos(2*ANGLE),np.sin(2*ANGLE)))
WT = V.y.values*np.sqrt(V.w.values)


def fit(y):
    ok = np.isfinite(y) & (y > 0)
    result = dict(scans=sum(ok), paired=bool(ok[FIRST] and ok[SECOND]))
    if not result["paired"]:
        return result
    delta = 100*np.log(y[SECOND]/y[FIRST])
    result["pair"] = delta
    ok[[FIRST,SECOND]] = False
    if sum(ok) < 7:
        return result
    a = X[ok]*WT[ok,None]
    result["condition"] = np.linalg.cond(a)
    if result["condition"] > 10:
        return result
    matrix = np.linalg.pinv(a)*WT[ok]
    beta = matrix @ (100*np.log(y[ok]))
    contrast = X[SECOND]-X[FIRST]
    forecast = contrast @ beta
    result.update(c1=beta[1], predicted=forecast, residual=delta-forecast)
    special = IDS.index("63961b")
    if ok[special]:
        result["weight_63961b"] = (contrast@matrix)[sum(ok[:special])]
    return result


def per_scan(g, column):
    return g.groupby("scan_id")[column].mean().reindex(IDS).to_numpy()


def main():
    d = pd.read_csv(ROOT / "photometry.csv.gz").merge(
        pd.read_csv(ROOT / "responses.csv.gz"),on=["index","designation"],validate="one_to_one")
    d = d.merge(F,left_on="index",right_index=True,validate="many_to_one")
    fits, controls, points, injections, frames_out = [],[],[],[],[]
    for mode, base, unit in [("strict","sum","gain"),("offcenter","corrected","unit"),
                             ("core","core","core_unit"),("spatial","spatial","spatial_unit")]:
        for r in [2.,3.5,5.]:
            z = d.assign(raw=d[f"{base}{r}"], unit=d[f"{unit}{r}"]).dropna(subset="raw")
            subset = z[z.role == "target"]
            info = dict(mode=mode, radius=r, frames=len(subset))
            c = calibrate(z)
            calibrated = c is not None
            if not calibrated:
                c = z
            target = c[c.role == "target"]
            if calibrated:
                for v in target.itertuples():
                    frames_out.append(dict(**info,index=v.index,scan_id=v.scan_id,frame_num=v.frame_num,
                                           raw=v.raw,frame=v.frame,surface=v.surface,frame_gain=v.frame_gain,
                                           spatial_gain=v.surface_gain))
            for method in (["raw","frame","surface"] if calibrated else ["raw"]):
                y = per_scan(target,method)
                row = dict(**info, method=method, **fit(y))
                fits.append(row)
                for scan, value, profile in zip(IDS,y,V.y):
                    points.append(dict(**info,method=method,scan_id=scan,counts=value,
                                       profile_mjy=profile,relative=100*np.log(value/np.nanmedian(y))
                                       if np.isfinite(value) else np.nan))
            y = per_scan(target,"raw")
            for label, series in [("profile",V.y),("profile_field",V.y/V["all"])]:
                fits.append(dict(**info,method=label,**fit(np.where(np.isfinite(y),series,np.nan))))
            if not calibrated:
                continue
            for star,g in c[c.role=="test"].groupby("designation"):
                y = per_scan(g,"surface")
                reference = dict(**info,star=star, mag=g.w2mpro.iloc[0])
                controls.append(dict(**reference, **fit(y)))
                if not np.isfinite(y[[FIRST, SECOND]]).all():
                    continue
                gain = g.loc[g.scan_id==PAIR[1],"unit"].mean()
                for drop in (0.,1.4,4.33,6.67):
                    changed = y.copy()
                    changed[SECOND] -= gain*(1-np.exp(-drop/100))*np.nanmedian(y)
                    injections.append(dict(**reference,drop=drop,**fit(changed)))
    fits, controls, points, injections = map(pd.DataFrame, (fits, controls, points, injections))
    for k,data in [("contrasts",fits),("comparison",controls),("scans",points),("injections",injections)]:
        data.to_csv(ROOT / (k+".csv"), index=False, float_format="%.10g")
    pd.DataFrame(frames_out).to_csv(ROOT / "target.csv", index=False, float_format="%.11g")
    core = points[(points["mode"]=="core") & (points.radius==3.5)]
    direct = core.pivot(index="scan_id",columns="method",values="relative").loc[IDS]
    for key, y in [("profile",V.y.values),("profile_field",(V.y/V["all"]).values)]:
        direct[key] = 100*np.log(y/np.median(y))
    remain = np.delete(np.arange(len(V)),[FIRST,SECOND])
    coeff = (X[SECOND]-X[FIRST]) @ np.linalg.pinv(X[remain]*WT[remain,None])*WT[remain]
    direct["weight"] = np.nan
    direct.loc[np.array(IDS)[remain],"weight"] = coeff
    for key in ["profile","profile_field"]:
        direct["impact_"+key] = direct.weight*(direct.surface-direct[key])
    direct.to_csv(ROOT / "attribution.csv", float_format="%.10g")
    output = []
    for (mode,r),group in injections.groupby(["mode","radius"]):
        source = fits[(fits["mode"]==mode)&(fits.radius==r)&(fits.method=="surface")].iloc[0]
        for col in ["pair","residual"]:
            original = group[group["drop"]==0][col].dropna()
            item = dict(mode=mode,radius=r,test=col,n=len(original),target=source[col],
                        q05=original.quantile(.05),median=original.median(),q95=original.quantile(.95))
            if pd.notna(source[col]):
                item["as_low"] = (original <= source[col]).sum()
            for drop, sample in group.groupby("drop"):
                valid = sample[col].dropna()
                assert len(valid) == len(original)
                item[f"hits_{drop}"] = (valid < item["q05"]).sum()
            output.append(item)
    power = pd.DataFrame(output)
    power.to_csv(ROOT / "power.csv", index=False, float_format="%.9g")
    print(fits.query("radius == 3.5").round(4).to_string(index=False))
    print(power.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
