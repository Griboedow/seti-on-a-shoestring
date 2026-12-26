"""Record observations contributing to the LoTSS reductions and local confusion."""
import io
import time
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u

from measure import projected
from retrieve import ROOT

API = "https://vo.astron.nl/tap/sync"
POINTINGS = """SELECT pointing_id,lofar_obsids,dateallobs,record_id FROM lotss_dr3.pointings
 WHERE 1=CONTAINS(POINT('ICRS',centeralpha,centerdelta),CIRCLE('ICRS',91.3763,60.81787,2.5))"""
SOURCES = """SELECT source_name,ra,dec,e_ra,e_dec,total_flux,e_total_flux,peak_flux,e_peak_flux,majax,minax,isl_rms
 FROM lotss_dr3.main_sources
 WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',91.3763,60.81787,0.5))"""
DR2 = """SELECT TOP 1 mosaic_id,centeralpha,centerdelta,
 DISTANCE(POINT('ICRS',centeralpha,centerdelta),POINT('ICRS',91.3763,60.81787)) AS sep
 FROM lotss_dr2.mosaics ORDER BY sep"""


def tap(query):
    for attempt in range(3):
        data = requests.get(API, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                                             MAXREC=5000, QUERY=query), timeout=80)
        if data.ok:
            return pd.read_csv(io.BytesIO(data.content))
        time.sleep(2**attempt)
    data.raise_for_status()


def run():
    print("Nearest DR2 center", tap(DR2))
    observations = []
    for row in tap(POINTINGS).sort_values("pointing_id").itertuples():
        obs = row.lofar_obsids[1:-1].split()
        dates = row.dateallobs[1:-1].split()
        for code, mjd in zip(obs, dates, strict=True):
            utc = Time(float(mjd), format="mjd", scale="utc")
            ra, dec = projected(utc)
            observations.append(dict(field=row.pointing_id, record=row.record_id, obs=int(code),
                                     mjd=float(mjd), utc=utc.isot, ra=ra, dec=dec))
    pointings = pd.DataFrame(observations)
    assert pointings.obs.is_unique
    sources = tap(SOURCES)
    assert 0 < len(sources) < 5000
    positions = SkyCoord(sources.ra.to_numpy()*u.deg, sources.dec.to_numpy()*u.deg)
    sources["sep"] = positions.separation(SkyCoord(91.3763*u.deg, 60.81787*u.deg)).arcsec
    near = sources[sources.sep <= 60].sort_values("sep").copy()
    for row in pointings.itertuples():
        near[f"L{row.obs}"] = positions[near.index].separation(SkyCoord(row.ra*u.deg, row.dec*u.deg)).arcsec
    density = []
    for radius in (.1, .25, .50):
        ring = sources[(sources.sep > 60) & (sources.sep <= 3600*radius)]
        density.append(dict(radius_deg=radius, count=len(ring),
                            expected_in_2arcsec=len(ring)*4/((3600*radius)**2-60**2)))
    for name, result in [("pointings", pointings), ("sources", near), ("density", pd.DataFrame(density))]:
        print(result.to_string(index=False))
        result.to_csv(ROOT / f"{name}.csv", index=False, float_format="%.13g")


if __name__ == "__main__":
    run()
