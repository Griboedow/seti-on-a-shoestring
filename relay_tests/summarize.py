"""Descriptive summaries. All four duty realizations at a star count as one host."""
import numpy as np
import pandas as pd
from geometry import ROOT,write,sample


def distribution(g):
    return dict(p16=g.quantile(.16),median=g.median(),p84=g.quantile(.84))


def group_summary(g):
    keep = g.eligible
    q = g.loc[keep]
    out = dict(directions=len(g),hosts=g.kic.nunique(),geometric_nonzero=(g.geometric_w2>0).sum(),
               usable_nonzero=(g.usable_w2>0).sum(),eligible=keep.sum(),
               eligible_hosts=q.kic.nunique(),eligible_gain_below_half=(q.gain<.5).sum(),
               total_geometric_w2=g.geometric_w2.sum(),total_direct_w2=g.direct_w2.sum(),
               total_usable_w2=g.usable_w2.sum())
    for col in ["ratio","gain","relative_snr","direct_fraction","corner_fraction","usable_fraction",
                "minus_src_fraction","minus_dst_fraction","plus_both_fraction"]:
        for label,value in distribution(q[col]).items():
            out[f"{col}_{label}"] = value
    return out


def geometry():
    g = pd.read_csv(ROOT/"geometry.csv")
    chosen = pd.read_csv(ROOT/"sample.csv")
    assert len(g)==1578 and g.kic.nunique()==357
    assert np.array_equal(sample(g)[["kic","src","dst"]],chosen[["kic","src","dst"]])
    for key in ["geometric","masked","direct","usable"]:
        assert (g[key+"_w2"]>=0).all()
    assert (g.geometric_w2>=g.masked_w2-1e-6).all()
    assert (g.masked_w2>=g.direct_w2-1e-6).all()
    assert (g.direct_w2>=g.usable_w2-1e-6).all()
    assert np.nanmax(abs(g.relative_snr))<=1+1e-6
    g["direct_fraction"] = g.direct_w2/g.geometric_w2
    g["corner_fraction"] = g.usable_w2/g.direct_w2
    g["usable_fraction"] = g.usable_w2/g.geometric_w2
    for term in ("minus_src","minus_dst","plus_both"):
        g[term+"_fraction"] = g[term]/g.usable_w2
    rows = []
    for name,v in [("all",g),("under_0p01",g[g.detuning<.01]),
                   ("0p01_to_0p05",g[(g.detuning>=.01)&(g.detuning<.05)]),
                   ("0p05_up",g[g.detuning>=.05])]:
        rows.append(dict(group=name,**group_summary(v)))
    write(pd.DataFrame(rows),"coverage.csv")
    print(pd.DataFrame(rows)[["group","directions","eligible","eligible_hosts","gain_median",
                              "relative_snr_median","direct_fraction_median","corner_fraction_median"]])
    d = pd.read_csv(ROOT/"detuning.csv")
    summary = []
    for eps,v in d.groupby("offset_cycles"):
        row = dict(offset=eps,hosts=len(v),nonzero=(v.usable_w2>0).sum(),eligible=v.eligible.sum())
        for subset,k in [(v[v.usable_w2>0],"nonzero"),(v[v.eligible],"eligible")]:
            for col in ("gain","continuous_gain","relative_snr"):
                for label,x in distribution(subset[col]).items():
                    row[k+"_"+col+"_"+label] = x
        summary.append(row)
    write(pd.DataFrame(summary),"periods.csv")
    print(pd.DataFrame(summary)[["offset","nonzero","eligible","nonzero_gain_median",
                                "nonzero_continuous_gain_median","eligible_gain_median"]])


def experiments():
    x = pd.read_csv(ROOT/"injections.csv")
    assert x.groupby("kic").size().eq(25).all() and x.kic.nunique()==len(pd.read_csv(ROOT/"sample.csv"))
    assert np.isfinite(x[["noise_ppm","background_ratio","delta_z","passed","ppm"]]).all().all()
    ref = x[x.scenario=="reference"].set_index("kic")
    assert np.allclose(x[x.scenario=="none"].delta_z,0.)
    assert np.allclose(ref.isolated,1.)
    # Duty draws are correlated replicates at the same host.
    x["scenario"] = x.scenario.str.replace("^duty_[1-4]$","duty",regex=True)
    s = x.groupby(["kic","scenario"],as_index=False).mean(numeric_only=True)
    groups = []
    for name,v in s.groupby("scenario"):
        a = dict(scenario=name,hosts=len(v),passed=v.passed.sum(),fraction=v.passed.mean(),
                 absent=(v.beam_w2==0).sum(),no_overlap=(v.coincident_w2==0).sum())
        for col in ["ppm","isolated","linear","after_median","direct","net","delta_z"]:
            for key,stat in distribution(v[col]).items():
                a[col+"_"+key] = stat
        groups.append(a)
    out = pd.DataFrame(groups)
    write(out,"sensitivity.csv")
    print(out[["scenario","hosts","fraction","absent","linear_median","net_median",
               "delta_z_median"]].round(3).to_string(index=False))
    quartiles = []
    for axis in ["background_ratio","noise_ppm","median_occupied","usable_w2"]:
        ordered = ref.sort_values([axis,"kic"])
        n = len(ordered)//4
        for suffix,ids in [("low",ordered.index[:n]),("high",ordered.index[-n:])]:
            for scenario in ("ppm_30","ppm_100","ppm_300","ppm_1000","reference"):
                g = s[(s.scenario==scenario)&s.kic.isin(ids)]
                quartiles.append(dict(axis=axis,quartile=suffix,scenario=scenario,hosts=len(g),
                         min_value=g[axis].min(),max_value=g[axis].max(),
                         background=g.background_ratio.median(),noise_ppm=g.noise_ppm.median(),
                         w2=g.usable_w2.median(),occupied=g.median_occupied.median(),
                         passed=g.passed.sum(),fraction=g.passed.mean(),delta_z=g.delta_z.median(),
                         linear=g.linear.median(),after_median=g.after_median.median(),net=g.net.median()))
    v = pd.DataFrame(quartiles)
    write(v,"quartiles.csv")
    base = ref[["ppm","noise_ppm","background_ratio","median_occupied","strong_unclipped","usable_w2"]]
    print(base.describe(percentiles=[.16,.5,.84]).round(4).to_string())
    print(v[v.scenario=="ppm_100"].round(3).to_string(index=False))


if __name__=="__main__":
    geometry()
    experiments()
