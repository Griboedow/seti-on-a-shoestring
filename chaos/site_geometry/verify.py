"""Run from any directory with Python, NumPy, SciPy and pyerfa. No network."""

import json
from math import asin, atan, atan2, cos, log1p, pi, radians, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import j0

import geometry as geo


def compare(x, saved):
    if isinstance(saved, dict):
        assert x.keys() == saved.keys()
        for key in saved:
            compare(x[key], saved[key])
    elif isinstance(saved, list):
        assert len(x) == len(saved)
        for a, b in zip(x, saved):
            compare(a, b)
    else:
        np.testing.assert_allclose(x, saved, atol=0, rtol=2e-8)


def approximate_projection(event, geometry):
    """Independent mean-of-date precession and GMST, omitting nutation."""
    days = event["mjd"] - 51544.5
    t = days / 36525
    a = 15 * geo.angle(event["ra"])
    d = geo.angle(event["dec"])
    zeta = radians((2306.2181*t + .30188*t*t + .017998*t**3) / 3600)
    z = radians((2306.2181*t + 1.09468*t*t + .018203*t**3) / 3600)
    theta = radians((2004.3109*t - .42665*t*t - .041833*t**3) / 3600)
    ra = z + atan2(cos(d)*sin(a+zeta), cos(theta)*cos(d)*cos(a+zeta) - sin(theta)*sin(d))
    dec = asin(sin(theta)*cos(d)*cos(a+zeta) + cos(theta)*sin(d))
    h = radians(280.46061837 + 360.98564736629*days + .000387933*t*t - t**3/38710000) - ra
    b = np.subtract(event["second"], event["first"])
    line = b[0]*cos(dec)*cos(h) - b[1]*cos(dec)*sin(h) + b[2]*sin(dec)
    chord = sqrt(sum(i*i for i in b))
    assert abs(abs(line) - geometry["plane_wave_abs_delay_ms"]*geo.C/1000) < .00015*chord
    assert abs(sqrt(chord**2 - line**2) - geometry["projected_m"]) < .00015*chord
    lo, hi = geometry["envelope_m"]
    assert 0 < lo <= geometry["projected_m"] <= hi <= geometry["chord_limit_m"]
    # The recorded direction must be above each local geocentric horizon.
    for site in (event["first"], event["second"]):
        assert np.dot(site, [cos(dec)*cos(h), -cos(dec)*sin(h), sin(dec)]) > 0


def optics(audit):
    assert geo.loss(0) == 0 and geo.loss(geo.FIRST) == 1
    for ratio in (1e-8, .001, .5, 1., 1.5):
        amplitude = quad(lambda r: 2*r*j0(pi*r*ratio), 0, 1)[0]
        np.testing.assert_allclose(1-geo.loss(ratio), amplitude**2, atol=1e-14)
    for k in ("pulsar_steering_au", "burst_steering_pc"):
        item = audit[k]
        assert item["departure_rad"] < item["chord_max_rad"]
        assert item["loss"]["km"] < item["loss"]["earth"] < item["loss"]["au"]
        assert 0 < item["max_earth_loss_in_grid"] < 1e-8
        lo, hi = item["first_null_range_in_unit"]
        assert lo < item["first_null_in_unit"] < hi
    # In a flat universe lambda_emit*D_M = lambda_obs*D_A.
    check = geo.C / 1.271e9 * 362.4e6 * geo.PC / 1.0771**2 / audit["nrt_wb"]["projected_m"]
    np.testing.assert_allclose(check, audit["burst_steering_pc"]["scale_m"], rtol=1e-13)


def screens(audit):
    for w in (4/.3, 92/.3):
        q = geo.band(0., w)
        var = 2*atan(w)/w - log1p(w*w)/(w*w)
        np.testing.assert_allclose(q["fractional_site_rms"]**2, var, rtol=1e-12)
        assert q["intensity_corr"] == 1 and q["fractional_difference_rms"] == 0
    for d, row in audit["burst_screen_pc"].items():
        a = row["ray_phase_rms_rad"]**2
        # Integrate the circular image independently in delay / mean delay.
        for u in (0., .5, 2.):
            def radial(t):
                return np.exp(-t)*j0(sqrt(2*a*t))
            re = quad(lambda t: radial(t)*cos(u*t), 0, 55, epsabs=1e-12)[0]
            im = quad(lambda t: radial(t)*sin(u*t), 0, 55, epsabs=1e-12)[0]
            np.testing.assert_allclose(re**2+im**2, np.exp(-a/(1+u*u))/(1+u*u), rtol=1e-10)
        channels = row["band_mhz"]
        np.testing.assert_allclose(channels["0"]["intensity_corr"], row["field_coherence"]**2)
        assert all(channels[i]["fractional_difference_rms"] > channels[j]["fractional_difference_rms"]
                   for i, j in [("0", "4"), ("4", "92")])
        assert (min(row["intensity_corr_grid"]) > .99) == (d != "10")
    assert min(audit["burst_screen_pc"]["300"]["intensity_corr_axial_ratio_3"]) < .99
    for pc, item in audit["pulsar_screen_pc"].items():
        ratio = (geo.fresnel(float(pc), 324.) / geo.fresnel(float(pc), 1369.))**2
        np.testing.assert_allclose(ratio, 1369/324)
        assert item["fresnel_km_1369"]*1000 > audit["parkes_fast"]["chord_limit_m"]


def observations(obs):
    with np.load(geo.HERE.parent / "paired_pulses" / "counts.npz") as counts:
        for section in ("B", "C"):
            table = counts[section+"_maximum_table"]
            assert obs["parkes_fast"][section]["brightest"] == [table.trace(), table.sum()]
    assert [obs["parkes_fast"][i]["median"] for i in ("B", "C")] == [[1288,1300], [1286,1300]]
    for r in geo.burst("corrected_scores"):
        if r["band"] == "low" and r["statistic"] == "curvature" and r["mode"] in ("nrt", "all"):
            mask = "same" if r["mode"] == "all" else "nrt_strong"
            assert obs["nrt_wb"][r["shift_us"]][mask] == [int(r["same"]), int(r["n"])]
    # Independently reconstruct copy signs and angle residuals by differencing pairs.
    rows = [r for r in geo.burst("corrected_slots") if r["band"] == "low"
            and r["statistic"] == "curvature" and r["shift_us"] == "0" and r["eligible"] == "True"]
    use = [int(r["slot"]) for r in rows]
    root = geo.HERE.parent / "two_sites"
    with np.load(root / "nrt.npz") as n, np.load(root / "profiles.npz") as w:
        x = n["low"][1312:2312].reshape(-1,4)[use]
        u = (x[:,3]-x[:,2]) - (x[:,1]-x[:,0])
        strong = np.array([abs(float(r["nrt"])) >= 5 for r in rows])
        replay = [r for r in geo.burst("replays") if r["gain"] == "1"]
        assert len(replay) == len(obs["copy_residuals"]) == 10
        for r, residual in zip(replay, obs["copy_residuals"]):
            i = int(r["start"])
            y = float(r["slope"])*x + w["wb"][i:i+16000].reshape(-1,4,16)[use].mean(axis=2)
            v = (y[:,3]-y[:,2]) - (y[:,1]-y[:,0])
            assert int(r["same"]) == ((u[strong] < 0) == (v[strong] < 0)).sum()
            np.testing.assert_allclose(residual, sqrt(1 - max(0, u@v)**2 / ((u@u)*(v@v))))
    assert obs["gain_replay"] == [495, 670]


if __name__ == "__main__":
    result = geo.calculate()
    compare(result, json.loads((geo.HERE / "audit.json").read_text()))
    approximate_projection(geo.PSR, result["parkes_fast"])
    approximate_projection(geo.B2, result["nrt_wb"])
    optics(result)
    screens(result)
    observations(result["intensity_diagnostics"])
    print("Both projections, aperture and screen calculations, and intensity comparisons verified.")
