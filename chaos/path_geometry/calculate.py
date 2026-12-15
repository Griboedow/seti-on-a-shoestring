"""Conditional B1937+21 ray geometry and a two-epoch kinematic check. All inputs are local."""
import json
from itertools import product
from math import pi, sqrt
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time
from astropy.utils import iers

HERE = Path(__file__).resolve().parent
C = 299792458.0
AU = 149597870700.0
KPC = 1000 * AU * 648000 / pi
MAS = 648000000 / pi  # mas per radian
NU = 327e6
WAVE = C / NU
DISTANCES = (2.6, 2.9, 3.2)
D = 2.9 * KPC
SCREENS = (0.055, 0.5, 0.945)
# Mahajan & van Kerkwijk, Table 1. MJD, delay (ms), error, rate (us/day), error.
FEATURE = ((58245.38, 2.422, 0.004, 4.15, 0.01),
           (58298.24, 2.650, 0.016, 4.75, 0.02))
# Ding et al. Table 5, MJD 57850. Proper motion is immaterial over this interval.
DIRECTION = "19h39m38.56134s +21d34m59.1233s"


def ray(x, delay_us, fraction=1.0, distance_m=D):
    """Direct reference, one geometric image. No inversion for unknown plasma delay."""
    effective = distance_m * x * (1 - x)
    q = sqrt(2 * C * delay_us * 1e-6 * fraction * effective)
    observer = q / (x * distance_m)
    source = q / ((1 - x) * distance_m)
    fresnel = sqrt(WAVE * effective / (2 * pi))
    out = dict(q_au=q / AU, fresnel_km=fresnel / 1e3, q_over_fresnel=q / fresnel)
    for label, angle in (("observer", observer), ("source", source)):
        out[label + "_mas"] = angle * MAS
        out[label + "_one_rad_km"] = WAVE / (2 * pi * angle) / 1e3
        out[label + "_split_at_1au_km"] = AU * angle / 1e3
        out[label + "_fresnel_crossing_au"] = WAVE / (2 * pi * angle**2) / AU
    return out


def observer_change():
    """Maximal change of radial projection along an unknown fixed transverse axis."""
    iers.conf.auto_download = False
    times = Time([row[0] for row in FEATURE], format="mjd", scale="utc")
    n = SkyCoord(DIRECTION, frame="icrs").cartesian.xyz.value
    with solar_system_ephemeris.set("builtin"):
        velocity = get_body_barycentric_posvel("earth", times)[1].xyz.to_value("km/s").T
    dv = velocity[1] - velocity[0]
    return velocity, float(np.linalg.norm(dv - (dv @ n) * n))


def speeds(d_kpc=2.9, shifts=(0, 0, 0, 0)):
    """Screen-plane radial speeds divided by sqrt(x*(1-x)), in km/s."""
    values = []
    for (_, tau, et, rate, er), a, b in zip(FEATURE, shifts[::2], shifts[1::2]):
        delay_s = (tau + a * et) * 1e-3
        slope = (rate + b * er) * 1e-6 / 86400
        values.append(abs(slope) * sqrt(C * d_kpc * KPC / (2 * delay_s)) / 1e3)
    return values


def limit(v_bound, d_kpc=2.9, shifts=(0, 0, 0, 0)):
    v1, v2 = speeds(d_kpc, shifts)
    return 1 / (1 + ((v2 - v1) / v_bound)**2)


def tests():
    velocity, change = observer_change()
    allowed = change + 1.0  # topocentric rotation, rounding and finite duration
    v1, v2 = speeds()
    checks = []
    for x in SCREENS:
        k = sqrt(x * (1 - x))
        checks.append(dict(x=x, speed1_kms=k * v1, speed2_kms=k * v2,
                           change_required_kms=k * abs(v2 - v1),
                           ceiling_kms=(1 - x) * allowed))
    stress = {}
    for scale in (1, 2):
        corners = [limit(allowed, d, delta) for d in DISTANCES
                   for delta in product((-scale, scale), repeat=4)]
        stress[str(scale)] = [min(corners), max(corners)]
    return dict(earth_barycentric_kms=velocity.tolist(), sky_change_kms=change,
                margin_kms=1.0, x_max=limit(allowed), x_max_corner_ranges=stress,
                comparisons=checks,
                one_rad_time_s_327=[86400 / (2 * pi * NU * r[3] * 1e-6) for r in FEATURE])


def results():
    cases = []
    for x in SCREENS:
        prompt = ray(x, 160)["q_au"]
        lo = ray(x, 448)["q_au"] - prompt
        hi = ray(x, 608)["q_au"] + prompt
        delays = {str(t): ray(x, t) for t in (448, 528, 608)}
        cases.append(dict(x=x, screen_pc=x * D / KPC * 1000, pure_geometric_us=delays,
                          two_gate_pair_extrema_au=[lo, hi]))
    # All delay- and distance-dependent geometric cases in the protocol.
    sensitivity = []
    for d, g in product(DISTANCES, (1.0, 0.5, 0.1)):
        rows = [ray(x, t, g, d * KPC) for x in SCREENS for t in (448, 528, 608)]
        sensitivity.append(dict(distance_kpc=d, geometric_fraction=g,
                                 q_min_au=min(r["q_au"] for r in rows),
                                 q_max_au=max(r["q_au"] for r in rows),
                                 q_scale=sqrt(g*d/2.9), angle_scale=sqrt(g*2.9/d)))
    return dict(scenarios=cases, sensitivity=sensitivity, distinct_ms_feature=tests(),
                scales=dict(light_cylinder_km=C * 1.56e-3 / (2 * pi) / 1e3,
                            one_rad_path_m=WAVE / (2*pi),
                            one_rad_hz_528us=1/(2*pi*528e-6),
                            first_null_hz_528us=1/528e-6,
                            # Angular leverage at the longest quoted projected baseline.
                            radioastron_phase_span_rad=2*pi*27e6*0.32/MAS*1.660e9/C))


def rounded(a):
    if isinstance(a, dict):
        return {k: rounded(v) for k, v in a.items()}
    if isinstance(a, list):
        return [rounded(v) for v in a]
    return round(a, 7) if isinstance(a, float) else a


if __name__ == "__main__":
    (HERE / "bounds.json").write_text(json.dumps(rounded(results()), indent=2) + "\n",
                                     encoding="utf-8")
