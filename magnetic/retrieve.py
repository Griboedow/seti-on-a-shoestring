"""Retrieve only small WISE cones and make one measurement per scan and band."""
import argparse
import hashlib
import csv
import io
import time
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from astropy.constants import c
import astropy.units as u
from sample import ROOT, CACHE, SESSION, download

iers.conf.auto_download = False
IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"
SURVEYS = {
    "four": ("allsky_4band_p1bs_psd", 4, 2010.35),
    "three": ("allsky_3band_p1bs_psd", 3, 2010.70),
    "neo": ("neowiser_p1bs_psd", 2, 2019.30),
}
F0 = np.array([0, 309540., 171787., 31674., 8363.])
DTYPE = {"scan_id": str, "cc_flags": str, "moon_masked": str, "ph_qual": str}


def cone(run, star):
    table, n, year = SURVEYS[run]
    ra = star.ra + star.pmra * (year - 2016) / 3.6e6 / np.cos(np.radians(star.dec))
    dec = star.dec + star.pmdec * (year - 2016) / 3.6e6
    # Position changes by up to 5 arcsec over half of the reactivated mission.
    rad = 12 / 3600
    cols = ["ra", "dec", "mjd", "scan_id", "frame_num", "cc_flags", "ph_qual",
            "qual_frame", "moon_masked", "sso_flg"]
    attrs = ["mpro", "sigmpro", "snr", "flux", "sigflux", "rchi2", "sat"]
    if run != "neo":
        attrs.extend(["x", "y", "mag_1", "sigm_1", "flg_1", "mag_2", "sigm_2", "flg_2"])
    cols.extend(f"w{j}{k}" for j in range(1, n + 1) for k in attrs)
    query = (f"SELECT {','.join(cols)} FROM {table} WHERE "
             f"CONTAINS(POINT(ra,dec),CIRCLE({ra:.8f},{dec:.8f},{rad:.10f}))=1")
    key = hashlib.sha256(query.encode()).hexdigest()[:10]
    return f"{run}_{star.source_id}_{key}.csv", query, ra, dec


def preload(run, sample):
    # IRSA TAP accepts a small input CSV of public sky coordinates. This
    # batches indexed cones into a few queries rather than one per target.
    to_get = [cone(run, s) for s in sample.itertuples()]
    to_get = [row for row in to_get if not (CACHE / row[0]).exists()]
    for j in range(0, len(to_get), 25):
        batch = to_get[j:j+25]
        pos = pd.DataFrame([(i+1, r[2], r[3]) for i,r in enumerate(batch)],
                           columns=["idx_in", "ra_in", "dec_in"])
        data = pos.to_csv(index=False, float_format="%.8f").encode("ascii")
        pre, _, _ = batch[0][1].partition(" WHERE ")
        query = (pre.replace(" FROM ", ",TAP_UPLOAD.pos.idx_in FROM ") +
                 " WHERE CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,"
                 "TAP_UPLOAD.pos.dec_in,0.0033333333))=1")
        print("Request", run, j+1, "through", j+len(batch), flush=True)
        for attempt in range(3):
            try:
                reply = SESSION.post(IRSA, data=dict(QUERY=query, FORMAT="csv", LANG="ADQL",
                    REQUEST="doQuery", UPLOAD="pos,param:table", MAXREC="100000"),
                    files={"table": ("positions.csv", data, "text/csv")}, timeout=240)
                reply.raise_for_status()
                if not reply.content.startswith(b"ra,"):
                    raise ValueError(f"TAP response {reply.text[:400]}")
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(5 * (attempt + 1))
        rows = list(csv.reader(reply.text.splitlines()))
        if len(rows) >= 100001 or rows[0][-1] != "idx_in":
            raise ValueError(f"Check TAP result size or columns {len(rows)} {rows[0][-1]}")
        targets = [[] for _ in batch]
        for row in rows[1:]:
            targets[int(row[-1])-1].append(row[:-1])
        for (name, *_), records in zip(batch, targets):
            with (CACHE / name).open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(rows[0][:-1])
                writer.writerows(sorted(records))
        time.sleep(2.0)


def wise(run, star):
    filename, query, _, _ = cone(run, star)
    f = download(filename, IRSA, query, b"ra,")
    d = pd.read_csv(f, dtype=DTYPE)
    # Hash a canonical row ordering, since TAP delivery order can change.
    records = list(csv.reader(f.read_text(encoding="utf-8").splitlines()))
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(records[0])
    writer.writerows(sorted(records[1:]))
    normalized = buf.getvalue().encode("utf-8")
    out = dict(name=star.name, run=run, rows=len(d), bytes=len(normalized),
               sha256=hashlib.sha256(normalized).hexdigest())
    if not len(d):
        return d, out
    d["name"] = star.name
    d["run"] = run
    d["period"] = star.period_d
    d["plx"] = star.parallax / 1000
    d["ra0"] = star.ra
    d["dec0"] = star.dec
    dt = (d.mjd - 57388.5) / 365.25 / 1000
    d["dx"] = (d.ra - star.ra) * 3600 * np.cos(np.radians(star.dec)) - star.pmra * dt
    d["dy"] = (d.dec - star.dec) * 3600 - star.pmdec * dt
    return d, out


def timing(d):
    # For WISE's low-Earth orbit the geocenter approximation costs <0.025 s.
    t = Time(d.mjd.values, format="mjd", scale="utc")
    earth = get_body_barycentric("earth", t).xyz.to_value(u.au)
    a, b = np.radians(d.ra0.to_numpy()), np.radians(d.dec0.to_numpy())
    radial = [np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)]
    alpha = [-np.sin(a), np.cos(a), np.zeros_like(a)]
    delta = [-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)]
    d["bjd"] = t.tdb.jd + np.sum(radial * earth, axis=0) * (u.au / c).to(u.day).value
    # Apparent position of the source is displaced opposite the transverse
    # Earth vector. Account for the annual parallax as well as proper motion.
    d["offset"] = np.hypot(d.dx + d.plx * np.sum(alpha * earth, axis=0),
                           d.dy + d.plx * np.sum(delta * earth, axis=0))
    return d


def reduce_frames(d, run):
    if run == "neo":
        # The reactivation pilot starts in December 2013.
        d = d[d.mjd >= 56658.0]
    d = timing(d.sort_values(["name", "mjd"]).reset_index(drop=True))
    d["near"] = d.offset <= 1.5
    periods = []
    frames = []
    for band in range(1, SURVEYS[run][1] + 1):
        p = f"w{band}"
        used = ((d[p+"flux"] > 0) & (d[p+"snr"] > 3) & d[p+"mpro"].notna()
                & (d[p+"sigmpro"] > 0))
        zp = d.loc[used, p+"mpro"] + 2.5 * np.log10(d.loc[used, p+"flux"])
        zero = zp.median()
        periods.append(dict(run=run, band=band, n=len(zp), zero=zero,
                            p05=zp.quantile(.05), p95=zp.quantile(.95)))
        keep = ["name", "run", "mjd", "bjd", "scan_id", "frame_num", "period", "offset",
                "qual_frame", "cc_flags", "ph_qual", "moon_masked", "sso_flg", "near"]
        w = d[keep].copy()
        w["band"] = band
        for k in d.columns:
            if k.startswith(p):
                w[k[len(p):]] = d[k]
        w["zero"] = zero
        # W3 zero points changed by several magnitudes as the cryogen ran
        # out. Infer the exposure-specific zero from the reported magnitude.
        # For an upper limit, mpro refers to max(flux,0) + 2 sigma. We use
        # that convention only to recover the zero, never as the measurement.
        if run != "four":
            dn = np.where(w.sigmpro.notna(), w.flux, np.maximum(0, w.flux)+2*w.sigflux)
            ok = (dn > 0) & w.mpro.notna()
            w.loc[ok, "zero"] = w.loc[ok, "mpro"] + 2.5*np.log10(dn[ok])
            if run == "three":
                w.loc[~ok, "zero"] = np.nan
        scale = F0[band] * 10 ** (-.4 * w.zero)
        w["y_mJy"] = w.flux * scale
        w["e_mJy"] = w.sigflux * scale
        w["good"] = (w.near & (w.qual_frame > 0) & (w.sso_flg == 0) &
                     (w.cc_flags.str[band - 1] == "0") & (w.moon_masked.str[band - 1] == "0")
                     & (w.rchi2 <= 5) & (w.sigflux > 0) & w.flux.notna() & w.zero.notna())
        frames.append(w)
    data = pd.concat(frames, ignore_index=True)
    data = data.sort_values(["name", "mjd", "band", "offset"])
    return data, pd.DataFrame(periods)


def scans(data):
    q = data[data.good].copy()
    # Keep only the nearest association if two catalog detections coincide.
    q = q.drop_duplicates(["name", "scan_id", "frame_num", "band"], keep="first")
    keys = ["name", "run", "scan_id", "band"]
    q["weight"] = q.e_mJy ** -2
    for k in ["mjd", "bjd", "y_mJy"]:
        q[k] *= q.weight
    q["nframes"] = 1
    v = q.groupby(keys).agg({"mjd":"sum", "bjd":"sum", "y_mJy":"sum", "weight":"sum",
                            "sat":"max", "offset":"max", "period":"first", "nframes":"sum"})
    for k in ["mjd", "bjd", "y_mJy"]:
        v[k] /= v.weight
    v["e_mJy"] = v.weight ** -.5
    v = v.drop(columns="weight").reset_index().sort_values(["name", "mjd", "band"])
    v["season"] = v.groupby("name").mjd.transform(lambda a: a.diff().gt(10).cumsum() + 1)
    return v


def main(run):
    sample = pd.read_csv(ROOT / "sample.csv", dtype={"source_id":str})
    preload(run, sample)
    data, meta = [], []
    for j, star in enumerate(sample.itertuples(), 1):
        rows, info = wise(run, star)
        if len(rows):
            data.append(rows)
        meta.append(info)
        if j % 10 == 0:
            print(run, j, "of", len(sample), flush=True)
    obs, zeros = reduce_frames(pd.concat(data, ignore_index=True), run)
    v = scans(obs)
    pd.DataFrame(meta).to_csv(ROOT / f"downloads_{run}.csv", index=False)
    zeros.to_csv(ROOT / f"calibration_{run}.csv", index=False, float_format="%.10g")
    obs.to_csv(ROOT / "cache" / f"frames_{run}.csv", index=False, float_format="%.15g")
    v.to_csv(ROOT / ("cache" if run == "neo" else ".") / f"scans_{run}.csv",
             index=False, float_format="%.15g")
    print(run, len(v), "accepted scan-band records", v.name.nunique(), "sources")
    print(zeros.to_string(index=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", nargs="*", default=list(SURVEYS))
    for mode in parser.parse_args().run:
        if mode not in SURVEYS:
            raise ValueError(f"Unknown survey {mode}")
        main(mode)
