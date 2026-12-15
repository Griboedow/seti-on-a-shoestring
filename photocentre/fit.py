"""Independent circular-orbit fit, visit medians and a simultaneous reference star."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from epochs import ROOT, read, design, collapse, match, plain, canonical_hash, TARGET, FIELD, P, T, M1, A_SIN
from light import DA, physical, inputs, system_mags

SEED = 181714
HASH = {TARGET:"aaf7b4a8ba0ec8c956749bc843a4a4a9fa25de42d7a5e771da0f8166e6a84e89",
        FIELD:"ce2f72c814e1df7e8b5a5364e6962405fdec7765c52482cf3ac74bf16de3bf24"}


def representative(d, use, med=True, orbital=True):
    # Evaluate a median at a common scan position, compensating the scan rotation
    # during each transit before reducing the individual CCD measurements.
    x, y = collapse(d, use)
    n = use.sum(axis=1)
    if med:
        xx = design(d)
        nf = 9 if orbital else 5
        ok = n > 0
        for _ in range(3):
            coeff = plain(x[ok, :nf], y[ok])[0]
            z = d["y"] - xx[:, :, :nf] @ coeff
            y[ok] = np.nanmedian(np.where(use[ok], z[ok], np.nan), axis=1) + x[ok,:nf] @ coeff
    return x, y


def clock_change(x, period, epoch, date):
    # Exact for the mean epoch. The neglected differential phase shear within
    # a 40 s visit is below 1e-7 rad even for a five-sigma period perturbation.
    delta = 2*np.pi*((date-epoch)/period - (date-T)/P)
    c, s = np.cos(delta)[:,None], np.sin(delta)[:,None]
    return np.column_stack((x[:, :-4], c*x[:, -4:-2]+s*x[:, -2:], c*x[:, -2:]-s*x[:, -4:-2]))


def solve(x, y, da, weight=None, sense=None, fixed_mass=None, **options):
    if weight is None:
        weight = np.ones(len(y))
    w = np.sqrt(weight)
    xx = x*w[:,None]
    yy = y*w
    free = plain(xx, yy)[0]
    # Profile out position, proper motion and ancillary terms by QR. The last
    # five design columns are parallax and the four projected orbit components.
    q, _ = np.linalg.qr(xx[:,:-5], mode="reduced")
    z = np.column_stack((xx[:,-5:], yy))
    z -= q @ (q.T @ z)
    reduced = np.linalg.qr(z, mode="r")
    start = np.array([.76, np.arctan2(free[-3], free[-4]), free[-5]])
    solutions = []
    for sign in ([sense] if sense is not None else [-1,1]):
        def fun(p):
            m, theta, pi = p
            c, _, _ = physical(m if fixed_mass is None else fixed_mass, theta, pi, sign, da, **options)
            return reduced @ np.r_[pi, c, -1.]
        result = least_squares(fun, start, bounds=([.40,-12.,58.],[1.18,12.,65.]),
                               ftol=2e-11, xtol=2e-11, gtol=1e-11)
        assert result.success
        solutions.append((result.cost, sign, result.x))
    solutions.sort(key=lambda t: t[0])
    _, sign, (mass, theta, pi) = solutions[0]
    if fixed_mass is not None:
        mass = fixed_mass
    coeff, beta, inc = physical(mass, theta, pi, sign, da, **options)
    blade = np.r_[pi, coeff]
    base = plain(xx[:, :-5], yy - xx[:,-5:] @ blade)[0]
    residual = y - x @ np.r_[base, blade]
    sv = np.linalg.svd(free[-4:].reshape(2, 2), compute_uv=False)
    stats = dict(n=len(y), mass=mass, incl_deg=inc, beta=beta, parallax_mas=pi,
                 semimajor_mas=np.linalg.norm(coeff[:2]), theta_deg=(np.rad2deg(theta)+180)%360-180, sense=sign,
                 rms_mas=np.sqrt(np.average(residual**2, weights=weight)),
                 null_rms_mas=np.linalg.norm(plain(xx[:,:-4], yy)[1])/np.sqrt(np.sum(weight)),
                 free_major_mas=sv[0], free_minor_mas=sv[1])
    if len(solutions) == 2:
        stats["opposite_rms_mas"] = np.sqrt(2 * solutions[1][0] / np.sum(weight))
    return stats, residual, np.r_[base, blade]


def field_clean(xb, yb, weight=None):
    if weight is None:
        weight = np.ones(len(yb))
    w = np.sqrt(weight)
    field = plain(xb[:, :5]*w[:,None], yb*w)[0]
    return yb - xb[:, :5] @ field


def data():
    for src, checksum in HASH.items():
        assert canonical_hash(src) == checksum
    a, b = read(TARGET), read(FIELD)
    i, j = match(a, b)
    joint = a["valid"][i] & b["valid"][j]
    ok = joint.sum(1) >= 5
    i,j = i[ok],j[ok]
    wa, wb = np.zeros_like(a["valid"]), np.zeros_like(b["valid"])
    wa[i], wb[j] = joint[ok], joint[ok]
    x, y = representative(a, a["valid"])
    xa, ya = representative(a, wa)
    xb, yb = representative(b, wb, orbital=False)
    return a, b, i, j, x, y, xa[i], ya[i], xb[j], yb[j]


def summarize(path, records):
    pd.DataFrame(records).to_csv(ROOT / path, index=False, float_format="%.11g", lineterminator="\n")


def rms(z):
    return float(np.sqrt(np.mean(z**2)))


def assess(da, dat):
    a,b,i,j,x,y,xa,ya,xb,yb = dat
    rec = []
    def add(test, d=x, v=y, model=da, **kw):
        r, resid, co = solve(d, v, model, **kw)
        rec.append(dict(test=test, **r))
        return r,resid,co
    best, res, coeff = add("visit_median")
    xf, yf = collapse(a, a["valid"])
    add("visit_mean", xf, yf)
    add("visit_inverse_variance", *collapse(a, np.where(a["valid"], 1./np.maximum(a["err"], .01)**2, 0.)))
    add("matched_target_median", xa,ya)
    rb = field_clean(xb, yb)
    paired, rdiff, co = add("paired_median", xa,ya-rb)
    ix = a["valid"][i] & b["valid"][j]
    wt, wf = np.zeros_like(a["valid"]),np.zeros_like(b["valid"])
    wt[i], wf[j] = ix, ix
    u,v = collapse(a,wt)
    z,t = collapse(b,wf)
    add("paired_mean", u[i], v[i]-field_clean(z[j],t[j]))
    for name, mask in (("agis",a["used_by_agis_al"]>0),("early_ccds",np.arange(9)<4),
                       ("late_ccds",np.arange(9)>4),("gate_0",a["gates"]==0),("gate_12",a["gates"]==12)):
        valid = a["valid"] & mask
        ok = valid.sum(axis=1) >= (5 if name=="agis" else 2)
        q,r = representative(a,valid)
        add(name,q[ok],r[ok])
    for name, mask in [("preceding",a["fov"]==1),("following",a["fov"]==2),
                       ("first_21_groups",a["groups"]<21),("last_15_groups",a["groups"]>=21)]:
        add(name,x[mask],y[mask])
    for k in range(9):
        ok = a["valid"][:,k]
        add(f"only_AF{k+1}",design(a)[ok,k,:],a["y"][ok,k])
    for kind in ("geometry","calibration","acceleration"):
        psi = np.arctan2(x[:,0], x[:,1])
        if kind == "geometry":
            aug = np.column_stack((np.sin(2*psi),np.cos(2*psi),np.sin(3*psi),np.cos(3*psi)))
        elif kind == "calibration":
            aug = np.column_stack((a["fov"]==2, a["ac_rate"], a["zeta"],
                                   np.nanmean(np.where(a["valid"],a["gates"]==12,np.nan),axis=1),
                                   np.nanmean(np.where(a["valid"],a["colour_factor_al"],np.nan),axis=1),
                                   *[a["row"]==r for r in range(2,8)]))
        else:
            aug = x[:,:2]*(a["year"].mean(axis=1)[:,None]**2)
        add(kind, np.column_stack((aug,x)))
    for m in [.64,1.03]:
        add(f"mass_{m}",fixed_mass=m)
    for f in [0.,.01,.03,.05,.10]:
        add(f"constant_beta_{f}",beta=f)
    for t0 in [6200,6300,7200]:
        add(f"constant_T_{t0}",model=DA(temperature=t0))
    for delta in [-300,300]:
        add(f"T_shift_{delta}",model=DA(shift=delta))
    add("linear_grid",model=DA(degree=1))
    add("G4_total_only",beta_scale=10**(.4*(system_mags("gaiadr4")[0]-system_mags()[0])))
    for scale in [.9,1.1]:
        add(f"light_scale_{scale}", beta_scale=scale)
    summarize("fits.csv", rec)
    summarize("atmosphere.csv",[da.details(m,best["parallax_mas"]) for m in
                               sorted([.50,.589,.64,.70,.80,.90,1.,1.03,1.11,best["mass"]])])
    print(pd.DataFrame(rec)[["test","n","mass","incl_deg","beta","rms_mas"]].to_string(index=False),flush=True)
    return best, paired


if __name__ == "__main__":
    inputs()
    assess(DA(),data())
