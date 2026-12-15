import numpy as np
import pandas as pd

from retrieve import get_lines, horizon, root
from rh120 import rows


def run():
    obs = get_lines("2013XY20.rwo")
    results = []
    for site in sorted({o["station"] for o in obs}):
        sub = [o for o in obs if o["station"] == site]
        tl = " ".join(f"{o['jd']:.9f}" for o in sub)
        t = horizon(
            "xy20_" + site,
            COMMAND="'2013 XY20;'",
            CENTER="'" + site + "@399'",
            EPHEM_TYPE="OBSERVER",
            TLIST="'" + tl + "'",
            QUANTITIES="'1,20,36,37'",
            ANG_FORMAT="DEG",
            TIME_DIGITS="FRACSEC",
            EXTRA_PREC="YES",
            CAL_FORMAT="JD",
        )
        assert "JPL#25" in t
        for o, r in zip(sub, rows(t), strict=True):
            assert abs(float(r[0]) - o["jd"]) < 1e-8
            x = (o["ra"] - float(r[3])) * np.cos(np.deg2rad(o["dec"])) * 3600 - o[
                "bias_ra"
            ]
            y = (o["dec"] - float(r[4])) * 3600 - o["bias_dec"]
            ang = np.deg2rad(float(r[11]))
            rot = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
            cov = rot @ np.diag(
                [(float(r[9]) / 3.0) ** 2, (float(r[10]) / 3.0) ** 2]
            ) @ rot.T + np.diag([o["sig_ra"] ** 2, o["sig_dec"] ** 2])
            delta = np.array([x, y])
            results.append(
                dict(
                    **o,
                    jpl_ra=x,
                    jpl_dec=y,
                    offset_arcsec=np.hypot(x, y),
                    nominal_radius=np.sqrt(delta @ np.linalg.solve(cov, delta)),
                )
            )
    f = pd.DataFrame(results).sort_values("jd")
    print(
        f.sort_values("nominal_radius", ascending=False).head(8).to_string(index=False)
    )
    f.to_csv(root / "xy20_astrometry.csv", index=False)


if __name__ == "__main__":
    run()
