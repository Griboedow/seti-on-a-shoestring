"""Orbital modulation and prespecified W3 prediction from the simultaneous W2 data."""
import zlib
import numpy as np
import pandas as pd
from sample import ROOT, CACHE
from retrieve import F0

# Values fixed before control photometry. Use this epoch only for convenience.
T0 = 2458357.72859
H = .4984 + .1193j
TAU = 2*np.pi
SEED = 18171215


def random(key):
    return np.random.default_rng(SEED + zlib.crc32(str(key).encode()))


def orbital(t, period):
    return np.remainder((t - T0) / period, 1)


def gap(phi):
    a = np.sort(phi)
    return np.max(np.diff(np.r_[a, a[0]+1]))


def design(phi):
    x = TAU * phi
    return np.stack([np.ones_like(x), np.cos(x), np.sin(x)], axis=-1)


def fit(phi, flux, err):
    # Supports shared sampling (injections) or flux arrays with one trial per row.
    x = design(phi)
    w = err ** -2
    xtw = x.T * w[..., None, :]
    cov = np.linalg.inv(xtw @ x)
    b = ((cov @ xtw) * flux[..., None, :]).sum(axis=-1)
    model = b @ x.T
    chi = ((flux-model)**2 * w).sum(axis=-1)
    chi0 = ((flux-np.average(flux, axis=-1, weights=w)[..., None])**2 * w).sum(axis=-1)
    red = chi / (len(phi) - 3)
    cov = cov * np.maximum(1, red)[..., None, None]
    z = b[..., 1] + 1j*b[..., 2]
    amp = abs(z)
    unit = np.stack([z.real, z.imag], axis=-1) / np.maximum(amp[..., None], 1e-20)
    perp = np.stack([-unit[..., 1], unit[..., 0]], axis=-1)
    def sig(v):
        return np.sqrt(np.einsum("...i,...ij,...j->...", v, cov[..., 1:, 1:], v))
    amp_err = sig(unit)
    phase_err = sig(perp) / np.maximum(amp, 1e-20) / TAU
    return dict(mean=b[..., 0], mean_err=np.sqrt(cov[..., 0, 0]), z=z, amp=amp,
                amp_err=amp_err, snr=amp/amp_err, phase=np.angle(z)/TAU % 1,
                phase_err=phase_err, frac=amp/b[..., 0],
                var_noise=cov[..., 1, 1]+cov[..., 2, 2], redchi=red,
                r2=1-chi/np.maximum(chi0, 1e-30), chi0=chi0)


def prediction(phi, y, e, z, chi0):
    v = y - np.real(z[..., None] * np.exp(-1j*TAU*phi))
    v -= np.average(v, weights=e**-2, axis=-1)[..., None]
    return 1-((v/e)**2).sum(axis=-1)/np.maximum(chi0, 1e-30)


def paired(phi, y2, e2, y3, e3):
    f, g = fit(phi, y2, e2), fit(phi, y3, e3)
    transfer = g["z"]/f["z"]
    lag = np.angle(transfer) / TAU
    delta = np.angle(transfer / H) / TAU
    pred = prediction(phi, y3, e3, f["z"]*H, g["chi0"])
    both = (f["snr"] >= 3) & (g["snr"] >= 3)
    spectral = (both & (abs(transfer/H) >= 1/1.5) & (abs(transfer/H) <= 1.5)
                & (abs(delta) <= .1) & (pred > 0))
    close = (spectral & (f["frac"] >= .028) & (f["frac"] <= .112)
             & (g["frac"] >= .0575) & (g["frac"] <= .230) & (g["frac"] > f["frac"]))
    r = dict(Habs=abs(transfer), lag=lag, lag_resid=delta, pred_r2=pred,
             score=np.minimum(f["r2"], pred), both=both, spectral=spectral, close=close)
    for k, s in [(2, f), (3, g)]:
        for j in ("mean", "mean_err", "amp", "amp_err", "snr", "frac", "r2", "redchi"):
            r[f"{j}{k}"] = s[j]
    return r


def permute(args, obs, key, n=9999):
    phi, y2, e2, y3, e3 = args
    rng = random(key)
    count = 0
    for j in range(0, n, 250):
        ix = np.argsort(rng.random((min(250, n-j), len(phi))), axis=1)
        d = paired(phi, y2[ix], e2[ix], y3[ix], e3[ix])
        count += np.count_nonzero(d["score"] >= obs - 1e-12)
    return (count + 1)/(n+1)


def inject_pair(args, obs, key, n=3000):
    phi, _, e2, _, e3 = args
    rng = random((key, "pair-inject"))
    m2, m3 = obs["mean2"], obs["mean3"]
    a = TAU * (phi - rng.uniform(size=(n, 1)))
    wave = np.cos(a - np.angle(H))
    y2 = m2*(1+.056*np.cos(a)) + e2*rng.normal(size=a.shape)
    base3 = m3 + e3*rng.normal(size=a.shape)
    r = {}
    for kind, amp in (("frac", .115*m3), ("transfer", .056*m2*abs(H))):
        d = paired(phi, y2, e2, base3 + amp*wave, e3)
        r[kind+"_inject_amp3"] = amp/m3
        r[kind+"_inject_detect"] = d["both"].mean()
        r[kind+"_inject_match"] = d["spectral"].mean()
        r[kind+"_inject_close"] = d["close"].mean()
    return r


def matched(block, frequency=None):
    records = [block[block.band == b].set_index("scan_id").sort_index() for b in (2, 3)]
    both = records[0].index.intersection(records[1].index)
    if len(both) < 8:
        return None
    a, b = [v.loc[both] for v in records]
    t = .5*(a.bjd.values + b.bjd.values)
    period = a.period.iloc[0] if frequency is None else 1/frequency
    return orbital(t, period), a.y_mJy.values, a.e_mJy.values, b.y_mJy.values, b.e_mJy.values


def pair_screen(scans, groups):
    rows = []
    for (name, season), block in scans[scans.run == "four"].groupby(["name", "season"]):
        args = matched(block)
        if args is None:
            continue
        r = dict(name=name, group=groups[name], season=season, n=len(args[0]), gap=gap(args[0]),
                 start_mjd=block.mjd.min(), span_d=block.mjd.max()-block.mjd.min())
        if r["gap"] <= .40:
            obs = paired(*args)
            r.update({k: np.asarray(v).item() for k, v in obs.items()})
            r["precise"] = all(obs[f"mean{b}"] >= 5*obs[f"mean_err{b}"] for b in (2, 3))
        else:
            r["precise"] = False
        rows.append(r)
    screen = pd.DataFrame(rows)
    use = screen.loc[screen.precise].drop_duplicates("name")
    screen["selected"] = screen.index.isin(use.index)
    return screen


def pair_results(scans, screen):
    rows = []
    for r in screen[screen.selected].to_dict("records"):
        name, season = r["name"], r["season"]
        block = scans[(scans.name == name) & (scans.run == "four") & (scans.season == season)]
        args = matched(block)
        key = (name, season)
        r["perm_p"] = permute(args, r["score"], key)
        r.update(inject_pair(args, r, key))
        alias = abs(1/.066155-1/block.period.iloc[0])
        alt = paired(*matched(block, frequency=alias))
        r["alias_score"] = alt["score"]
        r["alias_r2_2"] = alt["r22"]
        r["alias_r2_3"] = alt["r23"]
        loo = pd.DataFrame([paired(*(np.delete(x, j) for x in args))
                            for j in range(len(args[0]))])
        r["loo_match_fraction"] = loo.spectral.mean()
        r["loo_ratio_min"] = loo.Habs.min()
        r["loo_ratio_max"] = loo.Habs.max()
        r["loo_delta_max"] = abs(loo.lag_resid).max()
        rows.append(r)
    result = pd.DataFrame(rows)
    sub = result[~result.group.isin(["target", "nearby"])].sort_values("perm_p")
    result.loc[sub.index, "holm_p"] = np.minimum(1, np.maximum.accumulate(
        sub.perm_p.values * np.arange(len(sub), 0, -1)))
    return result.sort_values(["group", "score"], ascending=[True, False])


def single(block, key):
    t = block.bjd.to_numpy()
    period = block.period.iloc[0]
    phi = orbital(t, period)
    u = dict(n=len(t), gap=gap(phi), mjd=block.mjd.mean(), span_d=np.ptp(t),
             sat=block.sat.max(), offset=block.offset.max(), period=period,
             usable=False)
    y, e = block.y_mJy.values, block.e_mJy.values
    u["weighted_mean"] = np.average(y, weights=e**-2)
    u["weighted_err"] = 1/np.sqrt((e**-2).sum())
    if (len(t) < 8) or u["gap"] > .40:
        return u
    f = fit(phi, y, e)
    f.pop("z")
    u.update({k: np.asarray(v).item() for k,v in f.items()})
    u["usable"] = bool(f["mean"] >= 5*f["mean_err"])
    if not u["usable"]:
        return u
    u["mag"] = -2.5 * np.log10(f["mean"]/F0[block.band.iloc[0]])
    u["debiased_power"] = (f["amp"]**2 - f["var_noise"]) / f["mean"]**2
    # Positive fitted amplitude has a noise floor. Also give an injection
    # baseline at this cadence and the independently supplied count errors.
    n = 1000 if block.run.iloc[0] != "neo" else 400
    rng = random((key, "single-inject"))
    err = e * rng.normal(size=(n, len(t)))
    model = np.cos(TAU * (phi - rng.uniform(size=(n, 1))))
    amp = .115 if block.band.iloc[0] == 3 else .056
    r = fit(phi, f["mean"]*(1 + amp*model) + err, e)
    noise = fit(phi, f["mean"] + err, e)
    u["inject_detect"] = np.mean(r["snr"] >= 3)
    u["noise_median"] = np.median(noise["frac"])
    u["noise_detect"] = np.mean(noise["snr"] >= 3)
    return u


def load_data():
    sample = pd.concat([pd.read_csv(ROOT / f, dtype={"source_id":str})
                        for f in ("sample.csv", "nearby.csv")], ignore_index=True)
    inputs = [ROOT / "scans_four.csv", ROOT / "scans_three.csv",
              CACHE / "scans_neo.csv", ROOT / "scans_nearby.csv"]
    scans = pd.concat([pd.read_csv(f, dtype={"scan_id":str}) for f in inputs], ignore_index=True)
    assert not scans.duplicated(["name", "run", "band", "scan_id"]).any()
    assert scans.groupby("name").period.nunique().max() == 1
    return sample, scans


def write(d, name):
    d.to_csv(ROOT / name, index=False, float_format="%.9g")


def main():
    sample, scans = load_data()
    groups = sample.set_index("name").group.to_dict()
    screen = pair_screen(scans, groups)
    write(screen, "paired_coverage.csv")
    pairs = pair_results(scans, screen)
    write(pairs, "paired.csv")
    print(pairs[["name", "group", "n", "frac2", "frac3", "Habs", "lag", "score", "holm_p",
                 "spectral", "close"]].round(4).to_string(index=False), flush=True)
    single_rows = []
    for key, block in scans.groupby(["name", "run", "season", "band"]):
        name, run, season, band = key
        single_rows.append(dict(name=name, group=groups[name], run=run, season=season,
                                band=band, **single(block, key)))
    single_rows = pd.DataFrame(single_rows)
    write(single_rows, "band_fits.csv")
    summary = []
    for star in sample.itertuples():
        g = single_rows[single_rows.name == star.name]
        h = g[g.usable]
        r = dict(name=star.name, group=star.group, d_pc=1000/star.parallax,
                 period_d=star.period_d, paired=star.name in set(pairs.name))
        for band in (1, 2, 3, 4):
            q = g[(g.band == band) & (g.run == "four")]
            r[f"max_n{band}"] = q.n.max() if len(q) else 0
            k = q[q.usable].sort_values("mjd")
            if len(k):
                row = k.iloc[0]
                for col in ("mag", "frac", "snr", "sat", "inject_detect", "season"):
                    r[f"{col}{band}"] = row[col]
        late = h[(h.band == 2) & (h.run == "neo")]
        r["later_n"] = len(late)
        if len(late):
            for col in ("mag", "frac", "noise_median", "inject_detect", "sat"):
                r["later_"+col] = late[col].median()
            r["later_debiased_rms"] = np.sqrt(max(0, late.debiased_power.mean()))
            r["later_above_3"] = (late.snr >= 3).sum()
            r["later_max_frac"] = late.frac.max()
        summary.append(r)
    out = pd.DataFrame(summary)
    write(out, "comparison.csv")
    print(out.groupby("group")[["mag1", "mag2", "mag3", "mag4", "later_frac"]].count())


if __name__ == "__main__":
    main()
