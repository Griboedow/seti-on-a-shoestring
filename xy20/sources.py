"""Regenerate the short exposure manifest and associated topocentric ephemerides."""

import pandas as pd
import requests
from astropy.time import Time

from vectors import ROOT, SCRATCH, load_raw

URL = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"
# A fixed list makes the study reproducible if the archive adds new products.
KEEP = {
    "695": [
        "k4m_140103_111144_ooi_wh_v3.fits.fz",
        "k4m_140103_111436_ooi_wh_v3.fits.fz",
        "k4m_140103_111825_ooi_wh_v3.fits.fz",
        "k4m_140103_132725_ori.fits.fz",
    ],
    "W84": ["c4d_190916_082613_ooi_r_v1.fits.fz"],
}


def manifest():
    p = {
        "search": "bynameCADC",
        "object": "2013 XY20",
        "epoch1": "2013 09 01",
        "epoch2": "2026 12 14",
        "format": "tsv",
        "eellipse": "5",
        "eunits": "arcminutes",
    }
    path = SCRATCH / "ssos.tsv"
    if not path.exists():
        r = requests.get(URL, params=p, timeout=140)
        r.raise_for_status()
        if not r.content.startswith(b"Image\t"):
            raise ValueError("SSOIS returned no TSV. Retry later or use images.csv.")
        path.write_bytes(r.content)
    all_images = pd.read_csv(path, sep="\t")
    print(len(all_images), "SSOIS products (including duplicates)")
    all_images["filename"] = all_images.Image.str.split().str[0]
    entries = []
    for site, keep in KEEP.items():
        tab = all_images[all_images.filename.isin(keep)].sort_values("MJD")
        assert len(tab) == len(keep)
        jd = tab.MJD.to_numpy() + 2400000.5
        tl = " ".join(f"{v:.9f}" for v in jd)
        # Site code 695 is used to label the Kitt Peak group only.
        # Specify the published Mayall position instead of the generic site centre.
        center = (
            {
                "CENTER": "'coord@399'",
                "COORD_TYPE": "'GEODETIC'",
                "SITE_COORD": "'248.400111111,31.964027778,2.1232'",
            }
            if site == "695"
            else {"CENTER": "'W84@399'"}
        )
        data = load_raw(
            "exposures_" + site,
            COMMAND="'2013 XY20;'",
            EPHEM_TYPE="OBSERVER",
            TLIST="'" + tl + "'",
            QUANTITIES="'1,3,9,20,37'",
            ANG_FORMAT="DEG",
            TIME_DIGITS="FRACSEC",
            EXTRA_PREC="YES",
            CAL_FORMAT="JD",
            **center,
        )
        for row, d in zip(tab.itertuples(), data, strict=True):
            f, md5 = row.Image.split()
            assert abs(float(d[0]) - row.MJD - 2400000.5) < 1e-8
            item = {
                "filename": f,
                "station": site,
                "ext": (10 if "_ori." in f else 7) if site == "695" else 40,
                "url": row.Datalink,
                "md5": md5,
                "utc": Time(float(d[0]), format="jd").iso,
                "jd": float(d[0]),
                "exptime": row.Exptime,
                "filter": row.Filter,
            }
            item.update(
                {
                    k: float(d[j])
                    for j, k in enumerate(
                        [
                            "",
                            "",
                            "",
                            "ra_obs",
                            "dec_obs",
                            "dra",
                            "ddec",
                            "vmag",
                            "",
                            "r_au",
                            "",
                            "smax",
                            "smin",
                            "theta",
                        ]
                    )
                    if k
                }
            )
            entries.append(item)
    return pd.DataFrame(entries)


if __name__ == "__main__":
    manifest().to_csv(ROOT / "images.csv", index=False)
