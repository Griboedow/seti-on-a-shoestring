"""Predict the two arrival rates independently of the radio catalogue frequencies."""
import io
import json
from pathlib import Path
from time import sleep

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
from astropy.utils import iers

ROOT = Path(__file__).resolve().parent
NET = ROOT.parent / "network"
CACHE = ROOT / "scratch"
CACHE.mkdir(exist_ok=True)
GBT = EarthLocation.from_geocentric(882589.638, -4924872.319, 3943729.355, unit=u.m)
C = c.value
MAS = np.deg2rad(1 / 3600000.)
FREF = 1.5e9
iers.conf.auto_download = False


def catalog():
    path = CACHE / "hip2.tsv"
    fields = "HIP,RArad,DErad,Plx,pmRA,pmDE,e_RArad,e_DErad,e_Plx,e_pmRA,e_pmDE"
    params = {"-source": "I/311/hip2", "-out": fields, "-out.max": "unlimited", "-out.form": "TSV"}
    if not path.exists():
        for site in ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr"):
            try:
                r = requests.get(f"https://{site}/viz-bin/asu-tsv", params=params, timeout=(15, 120))
                r.raise_for_status()
                if r.content.count(b"\n") > 117955:
                    path.write_bytes(r.content)
                    break
            except requests.RequestException:
                pass
            sleep(10)
    lines = [s for s in path.read_text(encoding="utf-8").splitlines() if s and not s.startswith("#")]
    assert lines[1].split()[:2] == ["deg", "deg"]
    table = pd.read_csv(io.StringIO("\n".join(lines[:1] + lines[3:])), sep="\t")
    assert len(table) == 117955 and table.HIP.is_unique
    return table.set_index("HIP")


def scans():
    m = pd.read_csv(NET / "scans.csv")
    assert np.array_equal(m.index.to_numpy(), np.arange(len(m))) and m.start.eq(m.row).all()
    # Some physical scans play both roles in the release. Use one copy as both
    # a search direction and a possible reference, retaining the ON label.
    m["duplicate"] = m.duplicated(["mjd", "name"], keep=False)
    m["use"] = ~m.duplicate | m.on
    assert m[m.use].mjd.is_unique
    return m


def xyz(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)))


def unit(v):
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def dot(x, y):
    return np.einsum("ij,ij->i", x, y)


def sky(m):
    h = catalog()
    keys = m.name.str.extract(r"^HIP(\d+)$", expand=False)
    fits = m[m.use & keys.notna()].copy()
    fits["hip"] = keys.loc[fits.index].astype(int)
    fits = fits.join(h, on="hip", how="inner", validate="m:1")
    cols = ["RArad", "DErad", "pmRA", "pmDE", "Plx"]
    assert np.isfinite(fits[cols]).all().all()
    t = Time(fits.mjd.to_numpy(), format="mjd", scale="utc", location=GBT)
    v = xyz(fits.RArad, fits.DErad)
    east = xyz(fits.RArad + 90, np.zeros(len(fits)))
    north = np.cross(v, east)
    age = (t.tt.jyear - 1991.25)[:, None]
    mu = fits[["pmRA", "pmDE"]].to_numpy() * MAS
    travel = (mu[:, :1]*east + mu[:, 1:]*north) * age
    plx = np.maximum(0, fits.Plx.to_numpy()[:, None]) * MAS
    position = get_body_barycentric_posvel("earth", t)[0].xyz.to_value(u.au).T
    direction = unit(v + travel - plx*position)
    pointing = xyz(fits.ra_deg, fits.dec_deg)
    fits["offset"] = np.rad2deg(np.arccos(np.clip(dot(direction, pointing), -1, 1))) * 60
    # The radial perspective adjustment is a sensitivity scale only.
    radial = plx * age * (100*u.km/u.s).to_value(u.au/u.yr)
    perspective = unit(v*(1+radial) + travel - plx*position)
    errors = fits[["e_RArad", "e_DErad"]].to_numpy() + age*fits[["e_pmRA", "e_pmDE"]].to_numpy()
    fits["angular_error_mas"] = np.linalg.norm(errors, axis=1) + fits.e_Plx.to_numpy()
    return fits, t, direction, pointing, v, perspective


def factors(t, direction):
    """Rates per TT second. Position derivatives use the ephemeris velocity vectors."""
    dt = 10*u.s
    e = 1 + ((t+dt).tt.delta_tdb_tt - (t-dt).tt.delta_tdb_tt) / 20
    orbital = get_body_barycentric_posvel("earth", t)[1].xyz.to_value(u.m/u.s).T
    site = GBT.get_gcrs_posvel(t)[1].xyz.to_value(u.m/u.s).T
    spin = dot(site, direction)/C
    return e*(1+dot(orbital, direction)/C) + spin, 1+spin


def independent(t, direction):
    """Differentiate the geometric delay and separately check Astropy's site transform."""
    coord = SkyCoord(x=direction[:, 0], y=direction[:, 1], z=direction[:, 2],
                     representation_type="cartesian", frame="icrs")
    def stamps(s):
        spin = dot(GBT.get_gcrs(s).cartesian.xyz.to_value(u.m).T, direction)/C
        orbit = dot(get_body_barycentric_posvel("earth", s)[0].xyz.to_value(u.m).T, direction)/C
        B = s.tdb + (orbit+spin)*u.s
        G = s.tt + spin*u.s
        return B, G, s.tdb + s.light_travel_time(coord)
    p, q = stamps(t-10*u.s), stamps(t+10*u.s)
    return [(b-a).to_value(u.s)/20 for a, b in zip(p, q)]


def references(m, ids, direction):
    recorded = xyz(m.ra_deg, m.dec_deg)
    runs = {run: x.index.to_numpy() for run, x in m[m.use].groupby("run")}
    dates = m.mjd.to_numpy()
    result = {}
    for i, n in zip(ids, direction):
        j = runs[m.at[i, "run"]]
        keep = (np.abs(dates[j]-dates[i])*86400 <= 1900) & (j != i)
        far = recorded[j] @ n <= np.cos(np.deg2rad(.5))
        result[int(i)] = j[keep & far].tolist()
    return result


def spread(x):
    return np.percentile(np.asarray(x), [0, 50, 95, 100]).tolist()


def main():
    m = scans()
    a, t, direction, pointing, catalogued, perspective = sky(m)
    print("Physical scans, bare HIP, joined:", m.use.sum(), (m.use & m.hip.notna()).sum(), len(a))
    refs = references(m, a.index, direction)
    a["nref"] = [len(refs[i]) for i in a.index]
    info = {"physical_scans": int(m.use.sum()), "duplicate_scans": int(m.duplicate.sum()//2),
            "hip_scans": int((m.use & m.hip.notna()).sum()), "hip2_matched": len(a),
            "bad_pointing": int((a.offset > 5).sum()),
            "few_comparisons_among_good": int(((a.offset <= 5) & (a.nref < 2)).sum())}
    keep = (a.offset <= 5).to_numpy() & (a.nref >= 2).to_numpy()
    a = a.loc[keep].copy()
    t, direction, pointing, catalogued, perspective = (
        x[keep] for x in (t, direction, pointing, catalogued, perspective))
    b, g = factors(t, direction)
    b1, g1 = factors(t+300*u.s, direction)
    a["B"], a["G"] = b, g
    a["dB"], a["dG"] = (b1-b)/300, (g1-g)/300
    # Arrival-rate ratio at the nominal midpoint and near two alternate reception phases.
    for lag in (150, 3600, 86400):
        bp, gp = factors(t+lag*u.s, direction)
        a[f"ratio{lag}"] = bp/gp
        if lag != 150:
            bq, gq = factors(t+(lag+300)*u.s, direction)
            a[f"end{lag}"] = bq/gq
    for key, n in [("pointing", pointing), ("old", catalogued), ("perspective", perspective)]:
        bp, gp = factors(t, n)
        a[f"ratio_{key}"] = bp/gp
        info[f"{key}_hz"] = spread(FREF*abs(b/g-bp/gp))
    bn, gn, bt = independent(t, direction)
    info["max_derivative_difference_hz"] = FREF*max(abs(b-bn).max(), abs(g-gn).max())
    info["max_astropy_ltt_difference_hz"] = FREF*abs(b-bt).max()
    assert info["max_derivative_difference_hz"] < .05
    assert info["max_astropy_ltt_difference_hz"] < .25
    info.update(scans=len(a), stars=int(a.hip.nunique()), primary_scans=int(a.on.sum()),
                primary_stars=int(a[a.on].hip.nunique()), reference_stars=int(a[~a.on].hip.nunique()),
                repeat_stars=int((a.groupby("hip").size() >= 2).sum()),
                repeat_day=int((a.groupby("hip").mjd.agg(np.ptp) >= 1).sum()),
                position_bound_hz=spread(a.angular_error_mas*MAS*FREF*31000/C),
                offset_arcmin=spread(a.offset), split_hz=spread(FREF*abs(b-g)),
                slope_difference_hz_s=spread(FREF*abs(a.dB-a.dG)),
                linearized_inverse_error_hz=spread(FREF*abs(g/b - (1-(b-1)+(g-1)))),
                change_at_midpoint_hz=spread(FREF*abs(b/g-a.ratio150)))
    a.to_csv(CACHE / "geometry.csv", index_label="scan", lineterminator="\n", float_format="%.17g")
    (CACHE / "references.json").write_text(json.dumps({int(i): refs[i] for i in a.index}))
    (ROOT / "geometry.json").write_text(json.dumps(info, indent=2)+"\n")
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
