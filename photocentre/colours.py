"""Empirical colour check using nearby M dwarfs from the pre-existing GCNS table."""
import gzip
import requests
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from fit import summarize, DA, ROOT, TARGET
from epochs import SCR

STARFILE = ROOT.parent / "twins" / "data" / "stars.tsv.gz"


def sample():
    cols = ("GaiaEDR3 Plx e_Plx Gmag BPmag RPmag RFG RFBP RFRP RUWE IPDfmp WDprob "
            "Jmag e_Jmag Ksmag e_Ksmag").split()
    path = STARFILE if STARFILE.exists() else SCR / "gcns.tsv.gz"
    if not path.exists():
        response = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                                params={"-source":"J/A+A/649/A6/table1c","-out.max":"unlimited",
                                        "-out":",".join(cols)},timeout=(20,300))
        response.raise_for_status()
        assert b"#INFO\tError=" not in response.content
        path.write_bytes(gzip.compress(response.content,mtime=0))
    with gzip.open(path,"rt",encoding="utf-8") as f:
        names = next(s for s in f if s.strip() and not s.startswith("#")).rstrip().split("\t")
        next(f)
        next(f)
        cat = pd.read_csv(f,names=names,usecols=cols,sep="\t",skipinitialspace=True,comment="#")
    assert len(cat) == 331312 and cat.GaiaEDR3.is_unique and cat.GaiaEDR3.dtype.kind=="i"
    t = cat.loc[cat.GaiaEDR3==TARGET].iloc[0]
    q = cat[(cat.Plx>10)&(cat.Plx/cat.e_Plx>50)&(cat.GaiaEDR3!=TARGET)&(cat.RUWE<1.3)&
            (cat.IPDfmp==0)&(cat.RFG>100)&(cat.RFBP>30)&(cat.RFRP>100)&
            (cat.e_Ksmag<.05)&(cat.e_Jmag<.05)].copy()
    q["mk"] = q.Ksmag+5*np.log10(q.Plx/100.)
    q["rk"] = q.RPmag-q.Ksmag
    q["br"] = q.BPmag-q.RPmag
    q["gr"] = q.Gmag-q.RPmag
    q["jk"] = q.Jmag-q.Ksmag
    return q,t


def evaluate(q,t,model,adopted,parallax,mass,label,dist=100,dm=.75,dc=.15,djk=.10,exclude_wd=True):
    # There is no cut on BP-RP itself. Membership is fixed across all trial WD fractions.
    # Predict BP-RP from two much redder variables, using catalogue parallaxes for both.
    observed = np.array([t.Gmag,t.BPmag,t.RPmag,t.Ksmag])
    mk = t.Ksmag+5*np.log10(t.Plx/100.)
    rk, jk = t.RPmag-t.Ksmag,t.Jmag-t.Ksmag
    p = q[(q.Plx>1000./dist)&(abs(q.mk-mk)<dm)&(abs(q.rk-rk)<dc)&(abs(q.jk-jk)<djk)]
    if exclude_wd:
        p = p[p.WDprob<.2]
    x = np.column_stack((np.ones(len(p)), p.mk-mk, p.rk-rk))
    y = p.br.to_numpy()
    co = least_squares(lambda c:x@c-y, np.linalg.lstsq(x,y,rcond=None)[0],
                       loss="soft_l1",f_scale=.06).x
    residual = y-x@co
    star = model.details(mass,parallax)
    mags = np.array([star[k] for k in ("abs_G","abs_BP","abs_RP","abs_Ks")])
    weights = 10.**(.4*(observed-mags))
    weights /= weights[0]
    fraction = np.linspace(0,.15,1501)
    g,bp,rp,ks = observed[:,None]-2.5*np.log10(1-weights[:,None]*fraction)
    pred = co[0]+co[1]*(ks-t.Ksmag)+co[2]*(rp-ks-rk)
    resid = bp-rp-pred
    assert np.min(np.diff(resid))>0
    q16,q50,q84 = np.interp(np.quantile(residual,[.16,.5,.84]),resid,fraction)
    b = np.interp(adopted,fraction,resid)
    def percentile(delta):
        return np.mean(residual <= delta)
    gr = p.gr.to_numpy()
    cg = least_squares(lambda c:x@c-gr, np.linalg.lstsq(x,gr,rcond=None)[0],
                       loss="soft_l1",f_scale=.025).x
    rgr = g-rp-(cg[0]+cg[1]*(ks-t.Ksmag)+cg[2]*(rp-ks-rk))
    result = dict(test=label,n=len(p),mass=mass,control_BP_RP=co[0],observed_BP_RP=resid[0]+co[0],
                  predicted_resid_before=resid[0],predicted_resid_after=b,
                  control_cdf_before=percentile(resid[0]),control_cdf_after=percentile(b),
                  beta_16=q16,beta_50=q50,beta_84=q84, adopted_beta=adopted,
                  residual_sigma=1.4826*np.median(np.abs(residual-np.median(residual))),
                  GR_resid_before=rgr[0],GR_resid_after=np.interp(adopted,fraction,rgr),
                  GR_sigma=1.4826*np.median(np.abs(gr-x@cg-np.median(gr-x@cg))))
    baseline = pd.DataFrame(dict(source=p.GaiaEDR3,RPK=p.rk,absolute_Ks=p.mk,
                                 BP_RP=p.br,BP_RP_residual=residual))
    return result,baseline


def main():
    q,t = sample()
    da = DA()
    best = pd.read_csv(ROOT/"fits.csv").iloc[0]
    rows = []
    for label, opts in [("default",{}),("near_40pc",dict(dist=40)),("near_65pc",dict(dist=65)),
                        ("narrow_Ks",dict(dm=.4)),("wide_Ks",dict(dm=1.2)),
                        ("narrow_RP_Ks",dict(dc=.08)),("unrestricted_J_Ks",dict(djk=10.)),
                        ("unrestricted_WDprob",dict(exclude_wd=False)),
                        ("low_mass_spectrum",dict(m=.50)),("high_mass_spectrum",dict(m=1.11))]:
        record, baseline = evaluate(q,t,da,best.beta,best.parallax_mas,opts.pop("m",best.mass),label,**opts)
        rows.append(record)
        if label == "default":
            baseline.to_csv(ROOT/"comparison_stars.csv",index=False,float_format="%.9g",lineterminator="\n")
    summarize("colours.csv",rows)
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
