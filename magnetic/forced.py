"""Alternate AllWISE multiepoch measurement on the same four-band sky images."""
import hashlib
import numpy as np
import pandas as pd
from sample import ROOT, CACHE, SESSION
from retrieve import IRSA, F0, scans, timing
from analyze import pair_screen, write, single


def get(sample):
    x = sample.copy()
    x["idx_in"] = np.arange(1, len(x)+1)
    x["ra_in"] = x.ra + x.pmra * (-5.5) / 3.6e6 / np.cos(np.radians(x.dec))
    x["dec_in"] = x.dec + x.pmdec * (-5.5) / 3.6e6
    cols = ["ra", "dec", "mjd", "frame_id", "source_id_mf", "cc_flags", "moon_masked",
            "qi_fact", "saa_sep", "nb"]
    cols.extend(f"w{j}{k}_ep" for j in range(1, 5)
                for k in ("flux", "sigflux", "mpro", "sigmpro", "rchi2"))
    query = (f"SELECT {','.join(cols)},TAP_UPLOAD.pos.idx_in FROM allwise_p3as_mep "
             "WHERE CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,"
             "TAP_UPLOAD.pos.dec_in,0.0016666667))=1 AND w4flux_ep IS NOT NULL")
    data = x[["idx_in", "ra_in", "dec_in"]].to_csv(index=False, float_format="%.8f").encode("ascii")
    key = hashlib.sha256(query.encode()+data).hexdigest()[:10]
    f = CACHE / f"allwise_{key}.csv"
    if not f.exists():
        r = SESSION.post(IRSA, data=dict(QUERY=query, FORMAT="csv", LANG="ADQL",
                REQUEST="doQuery", UPLOAD="pos,param:table", MAXREC="50000"),
                files={"table": ("positions.csv", data, "text/csv")}, timeout=360)
        r.raise_for_status()
        if not r.content.startswith(b"ra,"):
            raise ValueError(f"TAP response {r.text[:400]}")
        f.write_bytes(r.content)
    d = pd.read_csv(f, dtype={"cc_flags":str, "moon_masked":str, "frame_id":str})
    assert len(d) < 50000
    print(f.name, len(d), d.mjd.min(), d.mjd.max(), d.idx_in.nunique(), flush=True)
    y = x[["idx_in", "name", "ra_in", "dec_in", "ra", "dec", "period_d"]].rename(
        columns={"ra":"ra0", "dec":"dec0", "period_d":"period"})
    d = d.merge(y, on="idx_in")
    d["dx"] = (d.ra - d.ra_in) * np.cos(np.radians(d.dec0)) * 3600
    d["dy"] = (d.dec - d.dec_in) * 3600
    # Match the fixed catalogue coordinates at the approximate mean epoch.
    d["plx"] = 0.
    d = timing(d)
    d = d[d.offset <= 1.5].copy()
    d["scan_id"] = d.frame_id.str[:6]
    d["frame_num"] = d.frame_id.str[-3:].astype(int)
    d["run"] = "four"
    d["sat"] = np.nan
    # Overlapping coadd tiles and reject-list entries can repeat the same
    # images. Pick the closest fixed source position once for the whole run.
    chosen = d.sort_values(["offset", "source_id_mf"]).drop_duplicates("name")
    d = d[d.source_id_mf.isin(chosen.source_id_mf)]
    assert not d.duplicated(["name", "frame_id"]).any()
    return d


def reduce(d, relaxed=False):
    rows = []
    for band in range(1,5):
        p = f"w{band}"
        used = (d[p+"flux_ep"] > 3*d[p+"sigflux_ep"]) & (d[p+"sigmpro_ep"] > 0)
        zp = d.loc[used, p+"mpro_ep"] + 2.5 * np.log10(d.loc[used, p+"flux_ep"])
        print("Zero", band, len(zp), np.round(zp.quantile([.05, .50, .95]).values, 5))
        scale = F0[band] * 10**(-.4*zp.median())
        g = d[["name", "run", "scan_id", "frame_num", "mjd", "bjd", "offset", "period", "sat"]].copy()
        g["band"] = band
        g["y_mJy"] = d[p+"flux_ep"] * scale
        g["e_mJy"] = d[p+"sigflux_ep"] * scale
        g["good"] = ((d.qi_fact == 1) & (d.saa_sep >= 5) & (d.cc_flags.str[band-1]=="0")
                   & (d.moon_masked.str[band-1]=="0") & (d[p+"rchi2_ep"] <= 5)
                   & (g.e_mJy > 0) & g.y_mJy.notna())
        if relaxed:
            # Fitted profiles of bright or variable objects and coadd halo
            # warnings can discard a large part of a scan sequence. This is
            # a stress test only. Keep the Moon and image quality cuts.
            g["good"] = ((d.qi_fact == 1) & (d.saa_sep >= 5)
                         & d.cc_flags.str[band-1].isin(["0", "h"])
                         & (d.moon_masked.str[band-1] == "0")
                         & (g.e_mJy > 0) & g.y_mJy.notna())
        rows.append(g)
    return scans(pd.concat(rows, ignore_index=True))


def main():
    sample = pd.concat([pd.read_csv(ROOT / f, dtype={"source_id":str})
                        for f in ("sample.csv", "nearby.csv")], ignore_index=True)
    d = get(sample)
    overview = d.groupby("name").agg(source=("source_id_mf", "first"),
        offset=("offset", "median"), cc_flags=("cc_flags", "first"), n=("mjd", "size"))
    write(overview.reset_index(), "forced_sources.csv")
    pairs, bands = [], []
    for mode in ("strict", "relaxed"):
        v = reduce(d, relaxed=mode=="relaxed")
        v.to_csv(CACHE / f"forced_{mode}_scans.csv", index=False, float_format="%.15g")
        screen = pair_screen(v, sample.set_index("name").group.to_dict())
        screen["mode"] = mode
        pairs.append(screen)
        for key, block in v.groupby(["name","season","band"]):
            name, season, band = key
            bands.append(dict(name=name, season=season, band=band, mode=mode, **single(block, key)))
        print(mode, screen[screen.precise & ((screen.snr2>=3) | (screen.snr3>=3))][[
            "name","season","n","snr2","snr3","Habs","lag","spectral"]].round(4).to_string(index=False))
    write(pd.concat(pairs, ignore_index=True), "forced_pairs.csv")
    write(pd.DataFrame(bands), "forced_bands.csv")


if __name__ == "__main__":
    main()
