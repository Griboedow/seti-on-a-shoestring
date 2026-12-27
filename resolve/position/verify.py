"""Offline cross-check of field calibration and measured-profile injections."""
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
ROOT = HERE.parents[1]
# Use only the independent FITS reader and SVD helper from the host audit.
audit = runpy.run_path(str(HERE.parent / "host/verify.py"))
import hashlib
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial.distance import cdist

close = np.testing.assert_allclose
residual = audit["residual"]
TARGET = ROOT / "five/irregular/scratch" / (ROOT / "smear/inputs.sha256").read_text().split()[1]
A_ID, B_ID = 6254212221163830016, 6254212221163829376


def catalog(name):
    g = pd.read_csv(SCR / (name + ".csv")).set_index("source_id")
    assert g.index.is_unique and g.phot_g_mean_mag.max() < 18
    elapsed = (2017.8-g.ref_epoch) / 3600000
    g["lon"] = g.ra + elapsed*g.pmra.fillna(0)/np.cos(np.radians(g.dec))
    g["lat"] = g.dec + elapsed*g.pmdec.fillna(0)
    return g


def separation(g, a, d):
    dl = np.sin(np.radians(g.lon-a)/2)
    dd = np.sin(np.radians(g.lat-d)/2)
    h = dd**2 + np.cos(np.radians(g.lat))*np.cos(np.radians(d))*dl**2
    return 7200*np.degrees(np.arcsin(np.sqrt(h)))


def pixel(g, hdr):
    # Analytic tangent projection from HDU 1 FLUX keywords, independent of HDU 2 WCS.
    da = np.radians(g.lon-hdr["1CRVL5"])
    dec, ref = np.radians([g.lat, hdr["2CRVL5"]])
    den = np.sin(ref)*np.tan(dec) + np.cos(ref)*np.cos(da)
    xy = np.degrees([np.sin(da), np.cos(ref)*np.tan(dec)-np.sin(ref)*np.cos(da)]) / den
    matrix = np.diag([hdr["1CDLT5"], hdr["2CDLT5"]]) @ np.array(
        [[hdr["11PC5"], hdr["12PC5"]], [hdr["21PC5"], hdr["22PC5"]]])
    return np.linalg.solve(matrix, xy) + [hdr["1CRPX5"]-1, hdr["2CRPX5"]-1]


def binary(ix):
    binary = pd.read_csv(HERE / "binary.csv").set_index(["release", "source_id"])
    with fits.open(TARGET) as hd:
        raw = hd[1].data
        xy = np.column_stack(np.where((hd[2].data & 1) != 0)[::-1])
        pos = np.c_[raw["POS_CORR1"][ix], raw["POS_CORR2"][ix]].astype(float)
        for release in ["DR3", "DR4"]:
            g = catalog(release.lower())
            a, b = [pixel(g.loc[k], hd[1].header) for k in [A_ID, B_ID]]
            for sid, v in [(A_ID, a), (B_ID, b)]:
                row = binary.loc[(release, sid)]
                close(v, [row.x, row.y], atol=1.e-8)
                close([g.loc[sid].lon, g.loc[sid].lat], [row.ra, row.dec], atol=1.e-9, rtol=0)
            close(b-a, [-2.48/3.97, 2.18/3.97], atol=.003)
    print("DR4 B minus A in pixels", b-a)
    return b, xy, pos


def profiles():
    with fits.open(HERE.parent / "host/scratch/prf.fits") as hd:
        p = {str(k): hd[k].data.astype(float) for k in (1, 4, 5)}
        v = np.array([[hd[k].header["CRVAL1P"], hd[k].header["CRVAL2P"], 1] for k in [1, 4, 5]])
        p["linear"] = sum(w*pat for w, pat in zip([550, 231, 1] @ np.linalg.inv(v), p.values()))
    axis = (np.arange(550)-274.5)/50
    return {k: RegularGridInterpolator((axis, axis), z, bounds_error=False, fill_value=0)
            for k, z in p.items()}


def model(interp, pixels, centers):
    delta = pixels[None, :, :] - centers[:, None, :]
    z = np.maximum(0, interp(delta[:, :, ::-1]))
    return z/z.sum(axis=1, keepdims=True)


def fit(interp, coords, initial, rates):
    obs = rates/rates.sum(axis=1, keepdims=True)
    wt = 1/(.002+np.maximum(0, obs))
    xy = initial.copy()
    # Solve the two weighted normal equations explicitly for each frame.
    for _ in range(8):
        pred = model(interp, coords, xy)
        a, b = [(model(interp, coords, xy+d)-pred)*1000 for d in [[.001, 0], [0, .001]]]
        aa, ab, bb, u, v = [(wt*term).sum(axis=1)
                            for term in [a*a, a*b, b*b, a*(obs-pred), b*(obs-pred)]]
        det = aa*bb-ab*ab
        xy += np.clip(np.c_[(bb*u-ab*v)/det, (aa*v-ab*u)/det], -.15, .15)
    return np.c_[xy-initial, abs(obs-model(interp, coords, xy)).sum(axis=1)]


def path(epic):
    return SCR / f"ktwo{epic}-c15_lpd-targ.fits.gz"


def calibrators(prf):
    geo = pd.read_csv(HERE.parent / "neighbors/geometry.csv").set_index("epic")
    radii = np.hypot((2*geo.left+geo.width-1)/2-550, (2*geo.bottom+geo.height-1)/2-231)
    expected = geo.index[(radii <= 400) & geo.kp.between(11, 14.5) & (geo.channel == 42)]
    stars = pd.read_csv(HERE / "stars.csv")
    assert set(stars.epic) == set(expected) and len(stars) == len(expected) == 63
    g = catalog("dr3")
    fits_table = pd.read_csv(HERE / "matches.csv.gz").set_index(["epic", "prf"]).sort_index()
    offsets = pd.read_csv(HERE / "offsets.csv").set_index(["epic", "prf"])
    nfit = 0
    for s in stars.itertuples():
        close([s.kp, s.radius], [geo.kp[s.epic], radii[s.epic]])
        assert hashlib.sha256(path(s.epic).read_bytes()).hexdigest() == s.sha256
        with fits.open(path(s.epic)) as hd:
            main = hd[0].header
            assert main["KEPLERID"] == s.epic and main["CHANNEL"] == 42
            dist = separation(g, main["RA_OBJ"], main["DEC_OBJ"])
            sid = dist.idxmin()
            assert sid == s.source_id
            star = g.loc[sid]
            nearby = separation(g, star.lon, star.lat).drop(sid)
            contrast = g.phot_g_mean_mag[nearby[nearby < 12].index].min() - star.phot_g_mean_mag
            close([dist[sid], contrast], [s.sep, s.nearest_dmag], atol=1.e-5, equal_nan=True)
            excluded = dist[sid] > 2.5 or not np.isfinite(star.pmra + star.pmdec) or contrast < 4
            assert excluded == (s.reason == "catalog")
            if excluded:
                continue
            center = pixel(star, hd[1].header)
            close(center, [s.x0, s.y0], atol=1.e-8, rtol=0)
            raw = hd[1].data
            pointing = np.c_[raw["POS_CORR1"], raw["POS_CORR2"]].astype(float)
            ok = np.flatnonzero((raw["QUALITY"] == 0) & np.isfinite(pointing).all(axis=1))
            sample = ok[np.rint(np.arange(64)*(len(ok)-1)/63).astype(int)]
            mask = (hd[2].data & 1) != 0
            coords = np.column_stack(np.nonzero(mask)[::-1])
            flux = raw["FLUX"][sample][:, mask].astype(float)
            good = np.isfinite(flux).all(axis=1) & (flux.sum(axis=1) > 0)
            flux, sample = flux[good], sample[good]
            close([len(sample), flux.max(initial=0)], [s.n, s.peak])
            if len(sample) < 32 or flux.max() > 175000:
                assert s.reason == "flux"
                continue
            assert s.reason == "fit"
            for key, interp in prf.items():
                values = fit(interp, coords, center+pointing[sample], flux)
                rows = fits_table.loc[(s.epic, key)]
                np.testing.assert_array_equal(raw["CADENCENO"][sample], rows.cadence)
                close(values, rows[["dx", "dy", "misfit"]], atol=1.e-7)
                med = np.median(values, axis=0)
                o = offsets.loc[(s.epic, key)]
                close(med, [o.dx, o.dy, o.misfit], atol=1.e-8)
                assert o.accepted == (med[2] < .25)
                nfit += len(values)
    assert nfit == len(fits_table) and len(offsets) == 4*sum(stars.reason == "fit")
    print(f"{len(stars)} candidates, {nfit} profile fits and all median offsets verified")
    return offsets.reset_index().query("accepted"), stars.set_index("epic")


def contrast(data, mask):
    ix, X, quiet, boxes, coords, col, image, _, B = data
    fold = ix*8//len(boxes)
    total = image.sum(axis=1)

    def wings(z):
        return np.c_[z[:, mask & ~np.isin(col, [550, 551])], z[:, mask & (col == 551)].sum(axis=1)]

    def norm(z):
        return z/z.sum(axis=1, keepdims=True)

    flux = wings(image)
    W = norm(flux)
    d = (norm(flux-1.e-6*wings(B))-norm(flux+1.e-6*wings(B))) / 2.e-6
    weights = np.zeros_like(W)
    signal = np.zeros(len(W))
    shifts = pd.read_csv(HERE.parent / "host/moved_replays.csv")["shift"]
    H = np.column_stack([np.roll(boxes.sum(axis=1), k)[ix] for k in shifts])
    H[~quiet, 1:] = 0
    G = np.zeros_like(H)
    for k in range(8):
        hold = fold == k
        train = quiet & ((ix < ix[hold].min()-49) | (ix > ix[hold].max()+49))
        z = (coords-coords[train].mean(axis=0))/coords[train].std(axis=0)
        z = np.c_[np.ones(len(ix)), z]
        centered = W-W[train].mean(axis=0)
        Y = np.hstack([centered[train]*x[:, None] for x in z[train].T])
        direction = np.hstack([(d[train]*x[:, None]).mean(axis=0) for x in z[train].T])
        noise = residual(X[train], Y)
        cov = noise.T @ noise / len(noise)
        var = np.diag(cov)
        w = np.linalg.solve(cov + np.diag(.01*np.maximum(var, .01*np.median(var))), direction)
        weights[hold] = z[hold] @ (w/(w @ direction)).reshape(4, -1)
        signal[hold] = (centered[hold]*weights[hold]).sum(axis=1)
        G[hold, 0] = residual(X[hold], H[hold, 0])
        m = hold & quiet
        G[m, 1:] = residual(X[m], H[m, 1:])
    E = (G**2).sum(axis=0)
    scores = signal @ G / E
    i, j = np.nonzero(H)
    null = scores[1:]
    cutoff = np.quantile(null, .99)
    halves = [fold < 4, fold >= 4]
    measured = [signal[m] @ G[m, 0]/(G[m, 0] @ G[m, 0]) for m in halves]

    def check(profile, row):
        # Subtract each predicted loss in the retained pixels before normalizing.
        b = wings(profile)*total[:, None]
        f = 1/(1+10**(.4*(12.684-9.562)))
        added = []
        for source in [(flux-f*b)/(1-f), b]:
            delta = np.empty(len(i))
            for start in range(0, len(i), 4096):
                sl = slice(start, start+4096)
                a, c = i[sl], j[sl]
                trial = norm(flux[a]-.88*H[a, c, None]*source[a])
                delta[sl] = ((trial-W[a])*weights[a]).sum(axis=1)
            added.append(np.bincount(j, weights=delta*G[i, j])/E)
        expected = []
        for m in halves:
            use = m[i] & (j == 0)
            expected.append(delta[use] @ G[i[use], 0] / (G[m, 0] @ G[m, 0]))
        a, b = [null + inc[1:] for inc in added]
        lo, hi = np.quantile(b, [.01, .99])
        close([scores[0], *measured, added[0][0], added[1][0], *expected, cutoff, lo, hi],
              [row.actual, row["first"], row["last"], row.expect_A, row.expect_B,
               row.expect_first, row.expect_last, row.q99, row.q01_B, row.q99_B], atol=5.e-7)
        assert len(b) == row.n == 509 and (b > cutoff).sum() == row.hits_B
        zero, false, power = (null > cutoff).mean(), (a > cutoff).mean(), (b > cutoff).mean()
        close([zero, false, power], [row.zero, row.false_A, row.power])
        sensitive = zero <= .05 and false <= .05 and power >= .8
        if "sensitive" in row:
            assert sensitive == row.sensitive
        assert row.mismatch == (sensitive and scores[0] < lo and np.all(np.less(measured, expected)))
        assert row.supports == (sensitive and scores[0] > cutoff and lo <= scores[0] <= hi and min(measured) > 0)

    return check


def transfer(data, prf, b, xy, pos, offsets):
    compare = pd.read_csv(HERE / "comparison.csv", dtype={"prf": str}).set_index(["prf", "site"])
    summary = pd.read_csv(HERE / "summary.csv", dtype={"prf": str}).set_index("prf")
    check = contrast(data, np.ones(len(xy), bool))
    for key, group in offsets.groupby("prf"):
        centers = group.set_index("epic")[["dx", "dy"]]
        median = centers.median().to_numpy()
        shifts = {"median": median, "uncorrected": np.zeros(2),
                  "near": centers.loc[group.epic[group.radius <= 250]].median().to_numpy()}
        loo = []
        for i, v in centers.iterrows():
            shifts[str(i)] = v.to_numpy()
            error = np.linalg.norm(v-centers.drop(i).median())
            close(error, compare.loc[(key, str(i))].loo, atol=1.e-9)
            loo.append(error)
        for site, corr in shifts.items():
            r = compare.loc[(key, site)]
            close([r.bx, r.by], b+np.median(pos, axis=0)+corr, atol=1.e-8)
        check(model(prf[key], xy, b+pos+median), compare.loc[(key, "median")])
        r = summary.loc[key]
        trials = compare.loc[key].drop(index=["near", "uncorrected", "median"])
        close([np.median(loo), max(loo), len(group), sum(group.radius <= 250), trials.power.min(),
               trials.expect_B.min(), trials.expect_B.max(), trials.q01_B.min(), trials.mismatch.sum()],
              [r.median_loo, r.max_loo, r.stars, r.near, r.power_min, r.low, r.high, r.min_q01, r.mismatches])
        assert r.passed == (len(trials) >= 20 and trials.mismatch.mean() >= .9)
    print("All field positions, leave-one-out offsets and four median injections verified")


def illumination(epic, move, xy, pos):
    with fits.open(path(epic)) as hd:
        raw = hd[1].data
        mask = (hd[2].data & 1) != 0
        pixels = np.column_stack(np.where(mask)[::-1]) + move
        obs = np.c_[raw["POS_CORR1"], raw["POS_CORR2"]].astype(float)
        light = raw["FLUX"][:, mask].astype(float)
        use = (raw["QUALITY"] == 0) & np.isfinite(obs).all(axis=1)
        use &= np.isfinite(light).all(axis=1) & (light.sum(axis=1) > 0)
        light = np.maximum(0, light[use])
        light /= light.sum(axis=1, keepdims=True)
    # Brute-force Euclidean search in chunks, independent of the tree query.
    indices = []
    distances = []
    for chunk in np.array_split(pos, 20):
        d = cdist(chunk, obs[use])
        nearest = np.argpartition(d, 14, axis=1)[:, :15]
        indices.append(nearest)
        distances.append(np.take_along_axis(d, nearest, axis=1))
    dist = np.vstack(distances)
    profile = np.median(light[np.vstack(indices)], axis=1)
    profile /= profile.sum(axis=1, keepdims=True)
    mapping = (pixels[:, None, :] == xy[None, :, :]).all(axis=2)
    assert mapping.sum(axis=0).max() == mapping.sum(axis=1).max() == 1
    return mapping.any(axis=0), profile @ mapping, dist


def donors(data, b, xy, pos, offsets, stars):
    result = pd.read_csv(HERE / "donors.csv").set_index(["epic", "scenario"])
    col, image, B = data[5], data[6], data[-1]
    ref = B/image.sum(axis=1, keepdims=True)
    selected = []
    scene = image/image.sum(axis=1, keepdims=True)
    f = 1/(1+10**(.4*(12.684-9.562)))
    peak = .88*data[3].sum(axis=1).max()
    print("Donor scene checks at the full B fraction and the largest injected loss")
    print("EPIC      scale   negative frames   negative A mass p99   negative B injection frames")
    for epic in offsets.epic[offsets.prf == "linear"]:
        diff = stars.loc[epic, ["x0", "y0"]].to_numpy(float)-b
        move = np.floor(.5-diff).astype(int)
        if np.linalg.norm(diff+move) > .25:
            continue
        selected.append(epic)
        mask, light, dist = illumination(epic, move, xy, pos)
        check = contrast(data, mask)
        for name, profile in [("nominal", ref), ("donor", light), ("reduced", .9*light)]:
            row = result.loc[(epic, name)]
            close([*(diff+move), sum(mask & (col != 550)), np.median(light.sum(axis=1)),
                   np.median(dist.min(axis=1)), np.quantile(dist.max(axis=1), .95)],
                  [row.dx, row.dy, row.pixels, row.retained, row.nearest, row.last95], atol=1.e-8)
            check(profile, row)
            if name != "nominal":
                # A physically meaningful decomposition requires nonnegative
                # residuals even at the full B fraction. A differential shape
                # check removes only the much smaller listed loss.
                neg = -np.minimum((scene-f*profile)/(1-f), 0).sum(axis=1)
                impossible = np.any(scene-peak*profile < 0, axis=1)
                print(epic, f"{1 if name == 'donor' else .9:4.1f}",
                      f"{sum(neg > 0):13} {np.quantile(neg, .99):22.9g} {sum(impossible):27}")
    assert set(selected) == set(result.index.get_level_values("epic")) and len(selected) == 8
    for name in ["nominal", "donor", "reduced"]:
        rows = result.xs(name, level="scenario")
        print(name, "sensitive", rows.sensitive.sum(), "mismatch", rows.mismatch.sum(), "of", len(rows))


if __name__ == "__main__":
    data = audit["scene"]()
    b, xy, pos = binary(data[0])
    prf = profiles()
    offsets, stars = calibrators(prf)
    transfer(data, prf, b, xy, pos, offsets)
    donors(data, b, xy, pos, offsets, stars)
