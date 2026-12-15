"""Check the shape of the leading comparisons and the tentative W4 component."""
import numpy as np
import pandas as pd
from analyze import (CACHE, ROOT, TAU, fit, design, gap, matched, orbital, paired,
                     random, load_data, write)
from retrieve import scans as merge_scans

FEATURED = ["LHS 1817", "AM Her", "BL Hyi", "V834 Cen", "V1043 Cen", "V2301 Oph",
            "MQ Dra", "RR Cae", "DE CVn", "EG UMa", "V471 Tau", "Wolf 1130", "GJ 207.1"]


def bootstrap(args, key, n=19999):
    phi, y2, e2, y3, e3 = args
    x = design(phi)
    rng = random((key, "bootstrap"))
    m = len(phi)
    freq = rng.multinomial(m, np.full(m, 1/m), size=n)
    freq = freq[(freq>0).sum(axis=1)>=6]

    def amplitudes(y, e):
        xt = x.T * (freq/e**2)[:,None,:]
        b = np.linalg.solve(xt @ x, (xt @ y)[:,:,None])[:,:,0]
        return b[:,1] + 1j*b[:,2]

    z2, z3 = amplitudes(y2, e2), amplitudes(y3, e3)
    h = z3/z2
    lag0 = paired(*args)["lag"]
    lag = lag0 + (np.angle(h)/TAU-lag0+.5)%1-.5
    info = {"draws":len(h)}
    for k, v in [("ratio",abs(h)),("lag",lag),("amp2",abs(z2)),("amp3",abs(z3))]:
        for tag, a in zip(("lo","hi"),np.quantile(v,[.025,.975])):
            info[f"{k}_{tag}"] = a
    return info


def w4_test(w, z3, key, n=19999):
    t = w.bjd.to_numpy()
    phi = orbital(t, w.period.iloc[0])
    y, e = w.y_mJy.to_numpy(), w.e_mJy.to_numpy()
    wave = np.cos(TAU*phi - np.angle(z3))
    def score(y, e):
        wt = e**-2
        diff = y-np.average(y, weights=wt, axis=-1)[...,None]
        v = (wave-(wt*wave).sum(axis=-1)[...,None]/wt.sum(axis=-1)[...,None])
        signed = (wt*diff*v).sum(axis=-1)/np.sqrt((wt*v*v).sum(axis=-1))
        return signed, fit(phi, y, e)["r2"]
    a, b = score(y,e)
    rng = random((key, "W4"))
    ca = cb = 0
    for j in range(0,n,400):
        ix = np.argsort(rng.random((min(400,n-j), len(y))),axis=-1)
        ap, bp = score(y[ix], e[ix])
        ca += (ap >= a-1e-12).sum()
        cb += (bp >= b-1e-12).sum()
    return dict(p4_projected=(ca+1)/(n+1), p4_free=(cb+1)/(n+1))


def diagnostics(name, block):
    key = (name, block.season.iloc[0])
    args = matched(block)
    if args is None or gap(args[0]) > .4:
        return None
    d = paired(*args)
    r = dict(name=name, season=key[1], n=len(args[0]), ratio=d["Habs"], lag=d["lag"],
             **bootstrap(args, key))
    waves = {}
    for band in (1,2,3,4):
        w = block[block.band==band]
        if len(w)<8:
            continue
        phi = orbital(w.bjd.values, w.period.iloc[0])
        if gap(phi)>.4:
            continue
        f = fit(phi,w.y_mJy.values,w.e_mJy.values)
        waves[band] = f["z"]
        for item in ("mean","mean_err","amp","amp_err","frac","phase","phase_err"):
            r[f"{item}{band}"] = float(f[item])
        r[f"max_sat{band}"] = w.sat.max()
        if band==4 and f["mean"] >= 5*f["mean_err"] and 3 in waves:
            r.update(w4_test(w, waves[3], key))
    for band in (1,4):
        if band not in waves or 2 not in waves:
            continue
        z = waves[band] / waves[2]
        r[f"H{band}2_all"] = abs(z)
        r[f"lag{band}2_all"] = np.angle(z)/TAU
    return r


def apertures():
    data = pd.concat([pd.read_csv(CACHE / f, dtype={"scan_id":str, "cc_flags":str})
                      for f in ("frames_four.csv","nearby_four.csv")], ignore_index=True)
    data = data[data.good & data.name.isin(FEATURED) & (data.band <= 3)]
    result = []
    for ap in (1,2):
        for clean in (True,False):
            q = data[data[f"sigm_{ap}"] > 0].copy()
            if clean:
                q = q[q[f"flg_{ap}"] == 0].copy()
            # No aperture correction. Use the fractional signal only.
            q["y_mJy"] = 10**(-.4*q[f"mag_{ap}"])
            q["e_mJy"] = q.y_mJy*.4*np.log(10)*q[f"sigm_{ap}"]
            v = merge_scans(q)
            for key, block in v.groupby(["name","season","band"]):
                name, season, band = key
                phi = orbital(block.bjd.values,block.period.iloc[0])
                if len(phi)<8 or gap(phi)>.4:
                    continue
                f = fit(phi,block.y_mJy.values,block.e_mJy.values)
                result.append(dict(name=name,season=season,band=band,aperture=ap,
                    clean_flags=clean,n=len(phi),mjd=block.mjd.mean(),frac=f["frac"],
                    snr=f["snr"],phase=f["phase"],phase_err=f["phase_err"]))
    return pd.DataFrame(result)


def main():
    sample, scans = load_data()
    q = scans[(scans.run=="four") & scans.name.isin(FEATURED)]
    rows = [diagnostics(name,g) for (name,_),g in q.groupby(["name","season"])]
    d = pd.DataFrame([r for r in rows if r])
    write(d,"checks.csv")
    write(apertures(),"aperture.csv")
    print(d[["name","season","ratio","ratio_lo","ratio_hi","lag","lag_lo","lag_hi",
             "H12_all","H42_all","p4_projected","p4_free"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
