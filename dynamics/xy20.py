"""Audit the post-arc observations and a second object from the same night."""

import numpy as np
import pandas as pd

from mpc import get_mpc
from retrieve import Time, cache, fetch, get_lines, horizon, root
from rh120 import rows


def run():
    output = []
    for name, key in [("2013 XY20", "xy20"), ("2020 CF2", "cf2")]:
        obs = [
            o
            for o in get_lines(name.replace(" ", "") + ".rwo")
            if o["station"] == "T12" and 2458932.5 < o["jd"] < 2458933.5
        ]
        tl = " ".join(f"{o['jd']:.9f}" for o in obs)
        t = horizon(
            key + "_T12",
            COMMAND="'" + name + ";'",
            CENTER="'T12@399'",
            EPHEM_TYPE="OBSERVER",
            TLIST="'" + tl + "'",
            QUANTITIES="'1,20,36,37'",
            ANG_FORMAT="DEG",
            TIME_DIGITS="FRACSEC",
            EXTRA_PREC="YES",
            CAL_FORMAT="JD",
        )
        assert ("JPL#25" if key == "xy20" else "JPL#20") in t
        recs = rows(t)
        mpc = get_mpc(name)
        if key == "cf2":
            import json

            control = json.loads(
                fetch(
                    cache / "2020CF2_sbdb.json",
                    "https://ssd-api.jpl.nasa.gov/sbdb.api",
                    {"sstr": name},
                    lambda t: '"orbit"' in t,
                )
            )
            assert control["orbit"]["last_obs"] == "2020-03-24"

        dt = (obs[1]["jd"] - obs[0]["jd"]) * 86400
        ref = np.array([[float(r[3]), float(r[4])] for r in recs])
        scale = np.array([np.cos(np.deg2rad(ref[:, 1].mean())), 1.0]) * 3600
        velocity = (ref[1] - ref[0]) * scale / dt
        for o, r, m in zip(obs, recs, mpc, strict=True):
            assert abs(float(r[0]) - o["jd"]) < 1e-8
            observed = np.array([o["ra"], o["dec"]])
            delta = (observed - np.array([float(r[3]), float(r[4])])) * scale
            dt_mpc = (
                Time(m["obstime"], format="isot", scale="utc").jd - o["jd"]
            ) * 86400
            delta_mpc = (
                np.array([float(m["ra"]), float(m["dec"])])
                - np.array([float(r[3]), float(r[4])])
            ) * scale - velocity * dt_mpc
            assert np.linalg.norm(delta_mpc - delta) < 0.012
            timing = delta @ velocity / (velocity @ velocity)
            resid = delta - velocity * timing
            output.append(
                dict(
                    name=name,
                    mpc_utc=m["obstime"],
                    mpc_exposure_sec=m["exp"],
                    mpc_mag=m["mag"],
                    mpc_offset_arcsec=np.linalg.norm(delta_mpc),
                    jd_utc=o["jd"],
                    station="T12",
                    gap_seconds=dt,
                    ra_resid_arcsec=delta[0],
                    dec_resid_arcsec=delta[1],
                    jpl_offset_arcsec=np.linalg.norm(delta),
                    jpl_3sig_major_arcsec=float(r[9]),
                    jpl_3sig_minor_arcsec=float(r[10]),
                    time_equivalent_sec=timing,
                    cross_track_arcsec=np.linalg.norm(resid),
                    esa_in_fit_arcsec=np.hypot(o["esa_ra"], o["esa_dec"]),
                    esa_obs_sigma_arcsec=o["sig_ra"],
                )
            )
    frame = pd.DataFrame(output)
    frame.to_csv(root / "xy20_control.csv", index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    run()
