"""Estimate missing fractions with calibration stars. Blind to target and test-star fluxes."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pixels import ROOT, frames, reader, stamps, save, RADII
from extract import normal, weight


def reconstruct(d, data, radius, spatial, checks, fractions):
    dx,dy,z,bad,sat = data
    w = weight(dx,dy,radius)
    active = w > 0
    holes = bad & active
    sub = d[f"corrected{radius}"].notna().to_numpy()
    training = sub & (d.role.values == "cal")
    test = sub & (d.role.values == "test")
    target = d.role.values == "target"
    norm = np.where(training,d[f"corrected{radius}"].values,1)
    valid = active & ~bad & training[:,None,None]
    required = holes | (active & test[:,None,None])
    coords = [dx,dy]
    if spatial:
        for column in ["x","y"]:
            coords.append(np.broadcast_to(.3*d[column].values[:,None,None]/1024, dx.shape))
    tree = cKDTree(np.column_stack([a[valid] for a in coords]))
    rates = (z/norm[:,None,None])[valid]
    near = tree.query(np.column_stack([a[required] for a in coords]),k=25)[1]
    expected = np.zeros_like(w)
    expected[required] = np.median(rates[near], axis=1).clip(min=0)
    fractions[f"{spatial}_{radius}"] = expected[target].ravel()
    measured = w*np.where(bad,0,z)
    kernel = w*normal(dx)*normal(dy)

    def estimate(mask, ix):
        loss = np.sum((w[ix]*expected[ix])*mask,axis=(1,2))
        flux = np.sum(measured[ix]*(~mask),axis=(1,2))
        gain = np.sum(kernel[ix]*(~mask),axis=(1,2))
        keep = ((loss <= .30) & (flux > 0) & (d.nsky.values[ix] >= 100)
                & ~(sat[ix]&active[ix]).any(axis=(1,2)))
        scale = np.where(keep,1-loss,np.nan)
        return flux/scale, gain/scale, loss

    flux,gain,loss = estimate(holes, np.ones(len(d),dtype=bool))
    center = (dx[test,6,6]**2+dy[test,6,6]**2)**.5
    for j in np.flatnonzero(target & holes.any(axis=(1,2))):
        imposed = holes[j] & active[test]
        additional = (imposed & ~holes[test]).any(axis=(1,2))
        altered,_,_ = estimate(imposed | holes[test],test)
        error = altered/flux[test] - 1
        for k in np.flatnonzero(additional):
            checks.append(dict(spatial=spatial,radius=radius,pattern=d["index"].iloc[j],
                               index=d["index"].values[test][k],star=d.designation.values[test][k],
                               center=center[k],error=error[k]))
    return flux,gain,loss


def main():
    d = pd.read_csv(ROOT / "photometry.csv.gz")
    data = stamps(d,frames()[0],reader)
    checks, fractions = [], {}
    for spatial, key in [(False,"core"),(True,"spatial")]:
        for r in RADII:
            flux,gain,loss = reconstruct(d,data,r,spatial,checks,fractions)
            d[f"{key}{r}"],d[f"{key}_unit{r}"],d[f"{key}_loss{r}"] = flux,gain,loss
    v = pd.DataFrame(checks)
    report = []
    for (spatial,r,idx),g in v.groupby(["spatial","radius","pattern"]):
        for near in ([False,True] if idx==9 else [False]):
            sub = g[g.center <= .35] if near else g
            good = sub.dropna(subset="error")
            report.append(dict(spatial=spatial,radius=r,pattern=idx,centered=near,
                               trials=len(sub),accepted=len(good),stars=good.star.nunique(),
                               median=good.error.median(),abs_q90=good.error.abs().quantile(.9)))
    summary = pd.DataFrame(report)
    print(summary.query("pattern==9").to_string(index=False))
    summary.to_csv(ROOT / "mask_checks.csv", index=False, float_format="%.9g")
    save(v,"mask_trials.csv.gz")
    save(pd.DataFrame(fractions),"fractions.csv.gz")
    save(d.filter(regex="^(index|designation|core|spatial)"),"responses.csv.gz")
    print(d[d.role=="target"].filter(regex="index|^core3|^spatial3|^core_loss3"))


if __name__ == "__main__":
    main()
