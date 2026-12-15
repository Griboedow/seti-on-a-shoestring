"""Gaia DR4 along-scan epochs, aligned by on-board time and focal-plane location."""
from pathlib import Path
import hashlib
import io
import zipfile
import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
TARGET, FIELD = 1005873614080407296, 1005873579719940736
P, T = .30992678, 2458357.72859
A_SIN, MF = .0035702, .06321
M1 = .27
MAS = np.pi / (180 * 3600000)


def source_file(source):
    assert source in (TARGET, FIELD)
    path = ROOT.parent / "wobble" / "scratch" / f"{source}.fits"
    if path.exists():
        return path
    SCR.mkdir(parents=True,exist_ok=True)
    path = SCR / f"{source}.fits"
    if not path.exists():
        query = dict(VALID_DATA="false",ID=str(source),RELEASE="Gaia DR4",DATA_STRUCTURE="DATAMODEL_GAIA",
                     FORMAT="fits",RETRIEVAL_TYPE="EPOCH_ASTROMETRY",USE_ZIP_ALWAYS="true")
        r = requests.get("https://gea.esac.esa.int/data-server/data",params=query,timeout=(20,180))
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
            names = [name for name in archive.namelist() if name.lower().endswith(".fits")]
            assert len(names) == 1
            data = archive.read(names[0])
        assert set(fits.getdata(io.BytesIO(data),1)["source_id"]) == {source}
        path.write_bytes(data)
    return path


def canonical_hash(source):
    # DataLink writes a fresh DATE-HDU. Bind the numerical input independently of that header.
    h = hashlib.sha256()
    with fits.open(source_file(source)) as hdul:
        z = hdul[1].data
        order = np.argsort(z["transit_id"])
        for key in ("source_id","transit_id","obs_time_tcb","obs_time_bary_corr","centroid_pos_al",
                    "centroid_pos_error_al","used_by_agis_al","scan_pos_angle","parallax_factor_al",
                    "ipd_error_al","colour_factor_al","gates","ra0","dec0","g_mag","zeta","ac_rate"):
            arr = np.stack(z[key])[order]
            array = np.asarray(arr,dtype="<i8" if arr.dtype.kind in "biu" else "<f8")
            if array.dtype.kind == "f":
                array[np.isnan(array)] = np.nan
            h.update(key.encode("ascii"))
            h.update(array.tobytes())
    return h.hexdigest()


def read(source):
    path = source_file(source)
    with fits.open(path) as hdul:
        z = hdul[1].data
        assert np.all(z["source_id"] == source)
        out = {k: np.stack(z[k])[:, 1:].astype(float) for k in (
            "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al",
            "obs_time_tcb", "scan_pos_angle", "colour_factor_al", "gates", "ccd_proc_flags")}
        out.update({k: np.array(z[k]) for k in ("transit_id", "obs_time_bary_corr", "parallax_factor_al",
                                                "ra0", "dec0", "g_mag", "zeta", "ac_rate")})
    out["y"] = out.pop("centroid_pos_al")
    out["err"] = out.pop("centroid_pos_error_al")
    out["psi"] = np.deg2rad(out.pop("scan_pos_angle"))
    out["time"] = out.pop("obs_time_tcb")
    out["pf"] = out.pop("parallax_factor_al")[:, None] * np.ones((1, 9))
    out["valid"] = ((abs(out["y"]) < 20000) & (out["err"] > 0) & (out["err"] < 5)
                    & np.isfinite(out["psi"] + out["pf"]) & (out["time"] > 0)
                    & np.isfinite(out["obs_time_bary_corr"])[:, None])
    # Decode the onboard reference time directly, independent of the TCB correction or gate.
    tid = out["transit_id"]
    out["clock"] = ((tid >> 17) & 0x000003FFFFFFFFFF) * .0002048
    out["fov"] = ((tid >> 15) & 3) + 1
    out["row"] = (tid >> 12) & 7
    out["pixel"] = tid & 4095
    use = np.where(out["valid"].sum(axis=1) >= 5)[0]
    ii = use[np.argsort(out["clock"][use])]
    out = {k: v[ii] for k, v in out.items()}
    sec = (out["time"] + out["obs_time_bary_corr"][:, None]) * 1.e-9
    sec[~out["valid"]] = np.nanmedian(np.where(out["valid"], sec, np.nan), axis=1).repeat(9).reshape(sec.shape)[~out["valid"]]
    out["year"] = sec / 31557600. - 7.5
    out["t"] = Time(2455197.5, sec / 86400., format="jd", scale="tcb").tdb.jd
    out["groups"] = np.cumsum(np.r_[False, np.diff(np.mean(out["t"], axis=1)) > 1])
    out["psi"][~out["valid"]] = 0.
    out["y"][~out["valid"]] = 0.
    return out


def match(a, b):
    dt = a["clock"][:, None]-b["clock"][None, :]
    valid = (np.abs(dt) < 1.0) & (a["fov"][:, None] == b["fov"]) & (a["row"][:, None] == b["row"])
    unique = (valid.sum(axis=0) == 1)[None, :] & (valid.sum(axis=1) == 1)[:, None]
    return np.where(valid & unique)


def design(a, period=P, epoch=T):
    u = np.sin(a["psi"])
    v = np.cos(a["psi"])
    arg = 2*np.pi*((a["t"]-epoch)/period % 1.)
    s, c = np.sin(arg), np.cos(arg)
    return np.stack((u,v,u*a["year"],v*a["year"],a["pf"],u*s,v*s,u*c,v*c), axis=-1)


def collapse(a, weights, period=P, epoch=T):
    total = weights.sum(axis=1)
    w = weights / np.maximum(total, 1.e-10)[:, None]
    return np.einsum("ij,ijk->ik", w, design(a, period, epoch)), (w*a["y"]).sum(axis=1)


def plain(x, y):
    coef = np.linalg.lstsq(x, y, rcond=None)[0]
    return coef, y - x@coef
