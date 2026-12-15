import json

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from retrieve import cache, fetch, root

fields = "spkid,full_name,pdes,neo,class,H,diameter,albedo,rot_per,orbit_id,epoch,e,a,sigma_a,q,i,moid,t_jup,data_arc,first_obs,last_obs,n_obs_used,n_del_obs_used,n_dop_obs_used,rms,A1,A1_sigma,A2,A2_sigma,A3,A3_sigma"


def sbdb():
    pars = {
        "fields": fields,
        "sb-kind": "a",
        "full-prec": "true",
        "sb-cdata": json.dumps(
            {"OR": ["A1|DF", "A2|DF", "A3|DF"]}, separators=(",", ":")
        ),
    }
    file = cache / "sbdb.json"
    data = json.loads(
        fetch(
            file,
            "https://ssd-api.jpl.nasa.gov/sbdb_query.api",
            pars,
            lambda t: '"data"' in t,
        )
    )
    rows = pd.DataFrame(data["data"], columns=data["fields"])
    assert len(rows) == int(data["count"]) and rows.spkid.is_unique
    for k in rows.columns:
        if k not in (
            "full_name",
            "pdes",
            "neo",
            "class",
            "orbit_id",
            "first_obs",
            "last_obs",
        ):
            rows[k] = pd.to_numeric(rows[k])
    rows["full_name"] = rows.full_name.str.strip()
    for c in ("A1", "A2", "A3"):
        rows[c + "_snr"] = rows[c].abs() / rows[c + "_sigma"]
    return rows


def randomization(d, matched):
    # Condition on the numbers above 1 au and the number of negative signs.
    # Within each stratum the paired count is affine in a hypergeometric rv.
    p = np.array([1.0])
    by = d.groupby([d.H.ge(24), d.e.ge(0.20)]) if matched else [(None, d)]
    for key, g in by:
        n = len(g)
        outer = int((g.a > 1).sum())
        neg = int((g.A2 < 0).sum())
        pr = np.zeros(n + 1)
        for k in range(max(0, outer + neg - n), min(outer, neg) + 1):
            pr[n - outer - neg + 2 * k] = hypergeom.pmf(k, n, outer, neg)
        p = np.convolve(p, pr)
    assert abs(p.sum() - 1) < 1e-10
    return p


def run():
    d = sbdb()
    print("All", len(d), "NEO", (d.neo == "Y").sum())
    for col in ("A1", "A2", "A3"):
        print(col, d[col].notna().sum(), d[col + "_snr"].ge(3).sum())
    near = d.loc[(d.neo == "Y") & (d.a > 0) & (d.e < 1) & d.A2_snr.ge(3)].copy()
    print("near", len(near), "negative", (near.A2 < 0).sum())
    near["delta_a"] = near.a - 1.0
    near["toward"] = near.A2 * near.delta_a < 0
    near["da_au_yr_proxy"] = (
        365.25 * 2 * near.A2 / (0.01720209895 * near.a**0.5 * (1 - near.e**2))
    )
    near["scale_yr_proxy"] = abs(near.delta_a / near.da_au_yr_proxy)
    tests = []
    for width, snr, exclude in [
        (0.05, 3, False),
        (0.02, 3, False),
        (0.01, 3, False),
        (0.05, 5, False),
        (0.05, 3, True),
    ]:
        v = near.loc[
            near.delta_a.abs().le(width)
            & (near.A2_snr >= snr)
            & (~near.pdes.eq("2006 RH120") if exclude else True)
        ].copy()
        n = len(v)
        k = int(v.toward.sum())
        for matched in [False, True]:
            p = randomization(v, matched)
            tests.append(
                dict(
                    window_au=width,
                    min_snr=snr,
                    exclude_rh120=exclude,
                    stratified=matched,
                    n=n,
                    n_negative=int(v.A2.lt(0).sum()),
                    n_above_1au=int(v.delta_a.gt(0).sum()),
                    n_toward=k,
                    null_mean=np.dot(p, np.arange(n + 1)),
                    p_one_sided=p[k:].sum(),
                )
            )
    result = pd.DataFrame(tests)
    print(result.to_string(index=False))
    result.to_csv(root / "sign_test.csv", index=False)
    t = near.loc[near.delta_a.abs() <= 0.05].sort_values("scale_yr_proxy")
    t.to_csv(root / "near_earth.csv", index=False)
    print(
        t[["full_name", "a", "A2", "A2_snr", "data_arc", "toward", "scale_yr_proxy"]]
        .head(10)
        .to_string(index=False)
    )
    a3 = d.loc[d.A3.notna()].sort_values("A3_snr", ascending=False)
    print(
        a3[
            ["full_name", "neo", "a", "A2", "A2_snr", "data_arc", "A3", "A3_snr"]
        ].to_string(index=False)
    )
    a3.to_csv(root / "normal_acceleration.csv", index=False)


if __name__ == "__main__":
    run()
