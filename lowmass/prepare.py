"""Prepare the published comparison without regenerating the frozen sample."""

import hashlib

import requests

from forecast import DEC, RA, ROOT, SCR, calibration, get


def main():
    s = ROOT.parent / "ring" / "cache" / "Ks.xml"
    if not s.exists():
        s = SCR / "Ks.xml"
        if not s.exists():
            r = requests.get(
                "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks",
                timeout=(15, 90),
            )
            r.raise_for_status()
            value = r.content
            assert (
                hashlib.sha256(value).hexdigest()
                == "ac4009af55a5dabbebfc04a40440075d41c36aceb78da3f240a314b8998ec7ac"
            )
            s.write_bytes(value)
    assert (
        hashlib.sha256(s.read_bytes()).hexdigest()
        == "ac4009af55a5dabbebfc04a40440075d41c36aceb78da3f240a314b8998ec7ac"
    )
    calibration()
    query = f"select source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,phot_variable_flag,radial_velocity,teff_gspphot from gaiadr3.gaia_source where contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DEC},0.25))=1 and phot_g_mean_mag<19"
    get(
        "field_gaia.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
    )
    get(
        "field_allwise_p3as_psd.tbl",
        "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",
        {
            "catalog": "allwise_p3as_psd",
            "spatial": "cone",
            "objstr": f"{RA} {DEC}",
            "radius": 875,
            "radunits": "arcsec",
            "outfmt": 1,
        },
    )


if __name__ == "__main__":
    main()
