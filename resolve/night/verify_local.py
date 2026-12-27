"""Recompute all within-visit fits and compare Gaussian draws with normal integrals."""
from scipy.integrate import quad
from scipy.stats import norm
import numpy as np
import pandas as pd
from verify import ROOT, PROJECT, inputs

tables = inputs()
clock = pd.read_csv(PROJECT / "epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").iloc[0]
local = pd.read_csv(ROOT / "local.csv")
known = pd.read_csv(PROJECT / "outside/coincide/optical.csv")
impact = pd.read_csv(ROOT / "impact.csv")
for row in local.itertuples():
    d = tables[row.series]
    g = d[d.unit == row.unit]
    if row.series == "W2":
        pos = [np.argmin(abs(g.bjd.values - x)) for x in (row.first, row.second)]
        ref = g.iloc[pos]
    else:
        selected = known.loc[known.tel == int(row.series[-1]), "bjd"]
        ref = g[g.bjd.isin(selected)]
    remaining = g[(g.block == ref.block.iloc[0]) & ~g.index.isin(ref.index)]
    assert len(remaining) == row.n
    theta = ((g.bjd.values-clock.epoch)/clock.period % 1-clock.combined_W2)*2*np.pi
    x = pd.DataFrame(np.column_stack((np.ones(len(g)), np.cos(theta), np.sin(theta),
                                       np.cos(2*theta),np.sin(2*theta))), index=g.index)
    q = x.loc[remaining.index].values / remaining.sd.values[:,None]
    cond = np.linalg.cond(q)
    assert abs(cond-row.condition) < 1e-4 and row.eligible == (cond <= 10 and len(q)>=7)
    if not row.eligible:
        continue
    y = remaining.value.to_numpy(copy=True)
    if row.field:
        y -= 100*np.log(remaining["all"].values)
    cov = np.linalg.inv(q.T @ q)
    beta = cov @ (q.T @ (y/remaining.sd.values))
    v = x.loc[ref.index].values[1]-x.loc[ref.index].values[0]
    sigma = (v @ cov @ v)**.5
    total = np.sqrt(sigma**2 + sum(ref.sd**2))
    np.testing.assert_allclose([beta[1], v@beta, cov[1,1]**.5, sigma, total],
                               [row.c1, row.predicted, row.c1_se, row.prediction_se, row.total_se],
                               atol=2e-6, rtol=0)
    if not row.selected or row.field:
        continue
    weights = v @ cov @ q.T / remaining.sd.values
    np.testing.assert_allclose(weights, impact.prediction_weight, atol=1e-6, rtol=0)
    rho = cov[1] @ v / (np.sqrt(cov[1,1])*sigma)
    for r in pd.read_csv(ROOT / "reversals.csv").itertuples():
        mu = r.imposed_c1 / np.sqrt(cov[1,1])
        edge = -2 - r.expected_diff/sigma
        def density(z):
            return norm.pdf(z) * norm.cdf((edge-rho*z)/np.sqrt(1-rho**2))
        joint = quad(density, -np.inf, -2-mu)[0]
        for prob, count in [(norm.cdf(-mu),r.negative_c1), (joint,r.both_cuts)]:
            assert abs(prob - count/r.draws) < 5*np.sqrt(prob*(1-prob)/r.draws)
        print("Imposed",r.imposed_c1,"analytic P(negative), P(both):",norm.cdf(-mu),joint)
print(len(local), "local fits or coverage decisions and injection frequencies verified")
